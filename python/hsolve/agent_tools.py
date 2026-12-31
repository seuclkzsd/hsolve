# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""The four tools that hsolve offers to AI agents (docs/guide/agents.md); hsolve.mcp_server speaks the protocol.

    inspect_matrix     what a matrix file holds, and what that means for a solve
    solve              runs the hsolve program in a process of its own; the results go to a new folder
    explain_report     what a finished folder proves and what not
    check_certificate  checks an exported certificate with check_claim.py or hscheck

Matrices never pass through the tools, only file names, and every file read or written lies in one of the
``--root`` folders, symbolic links resolved. The sentences come from hsolve.agent_report. Standard library
only; inspect_matrix and check_certificate start a Python process that needs NumPy and SciPy.
"""
from __future__ import annotations

import ast
import datetime
import difflib
import hashlib
import json
import math
import os
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unicodedata
import zipfile
from pathlib import Path
from typing import Any, Callable

if __package__:
    from .agent_report import ADVICE, MAX_FAILURE, assess, full, num, rounded_up
else:  # started as a file, for a Python that cannot load the extension module
    from agent_report import ADVICE, MAX_FAILURE, assess, full, num, rounded_up

HERE = Path(__file__).resolve().parent
RUN_FILE = "run.json"      # written by solve: the request, how the run ended, and which files belong to it
RESULT_FILES = ("report.json", "eigenvalues.npy", "config.json")  # what explain_report reads; run.json has their SHA-256
SOLVER_OUTPUT = "solver.txt"
MATRIX_SUFFIXES = (".npz", ".npy", ".mtx")
MAX_REPORT_BYTES = 256 << 20
MAX_VALUES = 1000          # eigenvalues in one answer
MAX_K = 2 ** 31 - 1        # above every order of a matrix
FIRST_K = 16               # an interval with an open end: so many eigenvalues are tried first
SPEED_OF_LIGHT = 299_792_458.0  # m/s
_DELIVERED = ("exit status 0", "exit status 1")  # how a run with results ended
# What explain_report takes from the run.json of such a run, and the types.
_RECORD: dict[str, Any] = {"arguments": dict, "target": dict, "solver_target": dict, "A": str, "B": (str, type(None)),
                           "remarks": list, "finished": str, "files": dict, "matrices": dict}
LENGTH_UNITS = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}
# Keys of config.json that the config argument may set. Not: file names, the fault injection for tests, and
# hermitian_tol, which would silently replace a matrix by another one.
CONFIG_KEYS = ("problem", "ordering", "deterministic", "seed", "max_restarts", "ncv", "max_shift_retries",
               "certificate_delta", "out_of_core", "subspace_bound", "value_tol")


class ToolError(Exception):
    """A tool call that gives no result: a code of agent_report.ADVICE or "refused", and what to do."""

    def __init__(self, code: str, message: str, advice: list[str] | None = None, **more: Any):
        super().__init__(message)
        self.code, self.message, self.more = code, message, more
        self.advice = ADVICE[code][1] if advice is None and code in ADVICE else advice or []

    def document(self) -> dict:
        meaning = ADVICE[self.code][0] + " " if self.code in ADVICE else ""
        return {"answer": f"No result. {meaning}Message: {self.message}", "error": self.code,
                "message": self.message, "next": self.advice, **self.more}


class Cancelled(Exception):
    """The client cancelled the call, or the server is closing."""


def refused(message: str, *advice: str) -> ToolError:
    return ToolError("refused", message, list(advice))


# ------------------------------------------------------------------------------------- arguments


def check_arguments(schema: dict, arguments: dict) -> dict:
    """Checks the arguments against the (simple) JSON schema of a tool; messages name the argument."""
    properties = schema["properties"]
    for name in arguments:
        if name not in properties:
            near = difflib.get_close_matches(name, properties, 1, 0.5)
            raise refused(f"unknown argument '{name}'" + (f"; did you mean '{near[0]}'?" if near else ""),
                          "Allowed: " + ", ".join(properties) + ".")
    given = {name: value for name, value in arguments.items() if value is not None}
    for name in schema.get("required", ()):
        if name not in given:
            raise refused(f"the argument '{name}' is missing", properties[name]["description"])
    for name, value in given.items():
        _check_value(name, properties[name], value)
    return given


def _check_value(name: str, rule: dict, value: Any) -> None:
    kinds = rule["type"] if isinstance(rule["type"], list) else [rule["type"]]
    number = isinstance(value, (int, float)) and not isinstance(value, bool)
    try:
        if number and not math.isfinite(value):
            raise OverflowError
    except OverflowError:  # also a whole number that no double can hold
        raise refused(f"'{name}' must be a finite number") from None
    fits = {"string": isinstance(value, str), "boolean": isinstance(value, bool), "object": isinstance(value, dict),
            "array": isinstance(value, list), "number": number, "integer": number and value == int(value),
            "null": value is None}
    kind = next((k for k in kinds if fits[k]), None)
    if kind is None:
        raise refused(f"'{name}' must be of type {' or '.join(kinds)}, got {json.dumps(value, default=str)[:80]}")
    if kind in ("number", "integer"):
        for bound, bad, text in (("minimum", lambda b: value < b, "at least"),
                                 ("exclusiveMinimum", lambda b: value <= b, "greater than"),
                                 ("maximum", lambda b: value > b, "at most")):
            if bound in rule and bad(rule[bound]):
                raise refused(f"'{name}' must be {text} {rule[bound]}, got {num(value)}")
    if kind == "string" and not value.strip():
        raise refused(f"'{name}' must not be empty")
    if "enum" in rule and value not in rule["enum"]:
        raise refused(f"'{name}' must be one of {', '.join(map(str, rule['enum']))}, got '{str(value)[:80]}'")
    if kind == "array":
        if len(value) != rule["minItems"]:
            raise refused(f"'{name}' must have {rule['minItems']} entries, got {len(value)}")
        for x in value:
            _check_value(f"each entry of {name}", rule["items"], x)


# --------------------------------------------------------------------------------------- folders


def control_character(name: str) -> str | None:
    """A line break or another character that would let a file name forge a line of a message."""
    return next((c for c in name if unicodedata.category(c) in ("Cc", "Zl", "Zp")), None)


class Workspace:
    """The folders the tools may touch. Every path is resolved first, so neither '..' nor a symbolic link
    leads out of them."""

    def __init__(self, roots: list[str | os.PathLike]):
        self.roots: list[Path] = []
        for r in roots:
            p = Path(os.path.realpath(r))
            if not p.is_dir():
                raise ValueError(f"--root {r}: not a folder")
            if control_character(str(p)):
                raise ValueError(f"--root {r!r}: control characters in the name are not accepted")
            if p == Path(p.anchor):
                raise ValueError(f"--root {r}: the whole file system is not accepted as a root")
            if p not in self.roots:
                self.roots.append(p)
        if not self.roots:
            raise ValueError("at least one --root is needed")

    def _inside(self, path: Path) -> bool:
        return any(path == r or r in path.parents for r in self.roots)

    def resolve(self, name: str) -> Path:
        """The real path of ``name``; a relative name is looked up in the roots, in their order."""
        if control_character(name):
            raise refused(f"{json.dumps(name)[:200]} contains a control character (a line break, a tab, a null byte)",
                          "Rename the file.")
        candidates = [Path(name)] if os.path.isabs(name) else [r / name for r in self.roots]
        try:
            real = [Path(os.path.realpath(c)) for c in candidates]
            inside = [p for p in real if self._inside(p)]
            if not inside:
                raise refused(f"'{name}' is outside the folders of this server",
                              "Allowed folders: " + ", ".join(map(str, self.roots)) + ".",
                              "Do not copy files around this limit; ask the user to start the server with another --root.")
            found = next((p for p in inside if p.exists()), inside[0])
            if control_character(str(found)):
                raise refused(f"'{name}' is a link to a name with control characters", "Rename the file.")
            return found
        except (OSError, ValueError) as e:
            raise refused(f"'{name}' is not a usable path: {e}") from None

    def file(self, name: str, what: str) -> Path:
        p = self.resolve(name)
        if not p.exists():
            near = []
            if p.parent.is_dir() and self._inside(p.parent):
                near = difflib.get_close_matches(p.name, [q.name for q in list(p.parent.iterdir())[:2000]
                                                          if q.name.isprintable()], 3, 0.5)
            raise ToolError("io", f"{what}: the file '{p}' does not exist"
                                  + (f"; similar names there: {', '.join(near)}" if near else ""))
        if not p.is_file():
            raise ToolError("io", f"{what}: '{p}' is not a regular file")
        return p

    def matrix(self, name: str, what: str) -> Path:
        p = self.file(name, what)
        if p.suffix.lower() not in MATRIX_SUFFIXES:
            raise refused(f"{what}: '{p.name}' is not one of the formats {', '.join(MATRIX_SUFFIXES)}",
                          "Write the matrix with scipy.sparse.save_npz.")
        return p

    def folder(self, name: str) -> Path:
        p = self.resolve(name)
        if not p.is_dir():
            raise ToolError("io", f"the folder '{p}' does not exist")
        return p

    def member(self, folder: Path, name: str) -> Path | None:
        """A file of a folder, unless it is absent or a link out of the roots."""
        p = Path(os.path.realpath(folder / name))
        return p if p.is_file() and self._inside(p) else None

    def new_folder(self, name: str | None) -> Path:
        """Creates a folder for one run and claims it with its run.json, which only one of several parallel calls can
        create. An existing folder is used only when it is empty: nothing is overwritten."""
        if name is None:
            stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            root = next((r for r in self.roots if os.access(r, os.W_OK)), None)
            if root is None:
                raise refused("none of the folders of this server is writable")
            base = self.resolve(str(root / "hsolve-runs"))
            base.mkdir(exist_ok=True)
            for i in range(1000):
                p = base / (f"{stamp}-{i}" if i else stamp)
                try:
                    p.mkdir()
                    if self._claim(p):
                        return p
                except FileExistsError:
                    continue
            raise refused(f"no free folder name in '{base}'")
        p = self.resolve(name)
        try:
            self._refuse_inside_a_run(p)
            p.mkdir(parents=True, exist_ok=True)
            if not self._claim(p):
                raise refused(f"out: '{p}' exists and is not empty, or another call uses it; results are never written over "
                              "other files", "Give a new folder name, or leave 'out' away.")
            try:  # again: each of two calls claims its own folder first, so at least one of them sees the other
                self._refuse_inside_a_run(p)
            except ToolError:
                (p / RUN_FILE).unlink()
                raise
        except OSError as e:
            raise ToolError("io", f"out: cannot create '{p}': {e.strerror}") from None
        return p

    def _refuse_inside_a_run(self, folder: Path) -> None:
        """A run deletes old files of its folder: a result in there could vanish."""
        for p in folder.parents:
            run = p / RUN_FILE
            if self._inside(p) and run.is_file() and (not run.stat().st_size or b'"hsolve solve"' in run.read_bytes()):
                raise refused(f"out: '{folder}' lies inside of '{p}', the folder of another run",
                              "Give a folder outside of it, or leave 'out' away.")

    @staticmethod
    def _claim(folder: Path) -> bool:
        """Creates run.json in one step that fails if it exists; False if the folder is another's or not empty."""
        run = folder / RUN_FILE
        try:
            with open(run, "x") as f:
                json.dump({"tool": "hsolve solve", "ended": None}, f)
        except FileExistsError:
            return False
        if any(p.name != RUN_FILE for p in folder.iterdir()):
            run.unlink()
            return False
        return True


# ------------------------------------------------------------------------------------- processes

# Asks Linux to kill the solver when the server dies in whatever way, then becomes the solver.
_LAUNCH = ("import ctypes, os, signal, sys\n"
           "ctypes.CDLL(None).prctl(1, signal.SIGKILL)\n"
           "os.getppid() == int(sys.argv[1]) or os._exit(1)\n"
           "os.execv(sys.argv[2], sys.argv[2:])\n")


class Call:
    """One tool call: its cancellation and its progress messages. Progress is the time since the call began, whatever it
    waits for: the protocol demands that it grows."""

    def __init__(self, progress: Callable[[float, str], None] | None = None):
        self.cancelled = threading.Event()
        self._progress = progress
        self._start = time.monotonic()

    def progress(self, message: str) -> None:
        if self._progress and not self.cancelled.is_set():
            self._progress(time.monotonic() - self._start, message)


class Processes:
    """Child processes with a time limit; none outlives the server."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._running: set[subprocess.Popen] = set()
        self._closed = False

    def run(self, command: list[str], call: Call, limit: float, output: Path | None = None, cwd: Path | None = None,
            env: dict[str, str] | None = None, status: Callable[[], str] = lambda: "running",
            stdin: bytes = b"") -> tuple[int, bytes, bytes, float, str | None]:
        """(exit status, stdout, stderr, seconds, None | "time_limit"). ``output``: a file for both streams."""
        if sys.platform.startswith("linux"):
            command = [sys.executable, "-I", "-S", "-c", _LAUNCH, str(os.getpid()), *command]
        start = time.monotonic()
        sink = open(output, "wb") if output else subprocess.PIPE
        try:
            with self._lock:
                if self._closed or call.cancelled.is_set():
                    raise Cancelled
                process = subprocess.Popen(command, stdin=subprocess.PIPE if stdin else subprocess.DEVNULL, stdout=sink,
                                           stderr=subprocess.STDOUT if output else subprocess.PIPE, cwd=cwd, env=env,
                                           start_new_session=True)
                self._running.add(process)
        finally:
            if output:
                sink.close()
        streams: list[bytes] = [b"", b""]
        stopped = None

        def talk() -> None:
            try:
                out, err = process.communicate(stdin or None)
                streams[:] = [out or b"", err or b""]
            except (OSError, ValueError):
                pass

        reader = threading.Thread(target=talk, daemon=True)
        reader.start()
        try:
            wait, told = 0.01, start
            while reader.is_alive():
                reader.join(wait)
                wait = min(2 * wait, 0.2)
                now = time.monotonic()
                if call.cancelled.is_set():
                    raise Cancelled
                if now - start > limit:
                    stopped = "time_limit"
                    break
                if now - told > 5:
                    told = now
                    call.progress(f"{now - start:.0f} s: {status()}")
        finally:
            self._stop(process)
            reader.join(5)
            with self._lock:
                self._running.discard(process)
        if self._closed:
            raise Cancelled
        return process.returncode, *streams, time.monotonic() - start, stopped

    @staticmethod
    def _stop(process: subprocess.Popen) -> None:
        if process.returncode is None:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except (ProcessLookupError, PermissionError):
                pass

    def close(self) -> None:
        """Kills everything that runs; later calls do not start."""
        with self._lock:
            self._closed = True
            for process in self._running:
                self._stop(process)


# ----------------------------------------------------------------------------------------- tools

_A = {"type": "string", "description": "File with the matrix A: .npz (scipy.sparse.save_npz), .npy (dense) or .mtx. "
                                       "A relative name is looked up in the server's folders."}
_B = {"type": "string", "description": "File with the matrix B of A x = lambda B x. Leave it away for B = identity."}
_FOLDER = {"type": "string", "description": "A folder written by the solve tool or by hsolve --out."}
_INTERVAL = {"type": "array", "items": {"type": ["number", "null"]}, "minItems": 2, "maxItems": 2,
             "description": "[LO, HI]: all eigenvalues in this interval, however many (needs a positive definite B). One "
                            "end may be null (open): [null, 0] gives all eigenvalues up to 0."}
_TARGET = {
    "sigma": {"type": "number", "description": "With k: the k eigenvalues nearest to sigma. In the units of the "
                                               "eigenvalue of the matrices, not a frequency."},
    "k": {"type": "integer", "minimum": 1, "maximum": MAX_K, "description": "Number of eigenvalues, counted with multiplicity; only with "
                                                          "sigma or frequency_ghz."},
    "interval": _INTERVAL,
    "smallest": {"type": "integer", "minimum": 1, "maximum": MAX_K,
                 "description": "The so many algebraically smallest eigenvalues (needs a positive definite B)."},
    "largest": {"type": "integer", "minimum": 1, "maximum": MAX_K,
                "description": "The so many algebraically largest eigenvalues (needs a positive definite B)."},
}

TOOLS: list[dict] = [
    {
        "name": "inspect_matrix",
        "title": "Inspect a matrix file",
        "description":
            "Reads a sparse matrix A (and optionally B) from files and reports order, nonzeros, real or complex, whether "
            "it is Hermitian and by how much not, whether only one triangle is stored, diagonal signs, spread of the "
            "magnitudes (penalty terms), bounds of the eigenvalues, signs of a large null space, whether B looks positive "
            "definite, and hints for the target. Use it before solve. Estimates are marked as such.",
        "inputSchema": {
            "type": "object", "additionalProperties": False, "required": ["A"],
            "properties": {
                "A": _A, "B": _B,
                "sigma": {"type": "number", "description": "A target you think of: the answer says whether it lies in "
                                                           "the range of the eigenvalues."},
                "time_limit_s": {"type": "number", "exclusiveMinimum": 0, "description": "Default 120."},
            },
        },
        "annotations": {"title": "Inspect a matrix file", "readOnlyHint": True, "openWorldHint": False},
    },
    {
        "name": "solve",
        "title": "Solve a Hermitian eigenproblem",
        "description":
            "Computes eigenvalues of A x = lambda x or A x = lambda B x for large sparse Hermitian (real symmetric or "
            "complex Hermitian) matrices from files, and says whether it is proved that none is missing. Give exactly one "
            "target: sigma + k, interval, smallest, largest, or frequency_ghz + length_unit. Results (eigenvalues.npy, "
            "eigenvectors.npy, report.json) go to a new folder; the answer lists eigenvalues and one sentence 'answer'. "
            "Only completeness = 'proved' allows the claim that the list is complete. Not for matrices that are not "
            "Hermitian. Runs take seconds to minutes; only one runs at a time.",
        "inputSchema": {
            "type": "object", "additionalProperties": False, "required": ["A"],
            "properties": {
                "A": _A, "B": _B, **_TARGET,
                "frequency_ghz": {
                    "type": ["number", "array"], "items": {"type": "number"}, "minItems": 2, "maxItems": 2,
                    "description": "Instead of sigma (one number) or interval ([LO, HI]), only where the eigenvalue is "
                                   "k0^2 = (2 pi f / c)^2 (cavities, not waveguides with lambda = -beta^2). Needs "
                                   "length_unit."},
                "length_unit": {"type": "string", "enum": list(LENGTH_UNITS),
                                "description": "The unit of length of the mesh, for frequency_ghz."},
                "zero_filter_tol": {
                    "type": "number",
                    "description": "Leave out eigenvalues with |lambda| <= this * scale as non-physical zeros (curl-curl "
                                   "null space), for example 1e-8. They are then not part of the answer. Default: off."},
                "tol": {"type": "number", "exclusiveMinimum": 0, "maximum": 1e-2,
                        "description": "Largest accepted backward error of a pair. Default 1e-10."},
                "certificate": {"type": "string", "enum": ["exact", "randomized", "auto", "off"],
                                "description": "How completeness is checked for sigma + k. Default exact (a count). "
                                               "randomized gives a probability, off proves nothing."},
                "export_certificate": {"type": "boolean",
                                       "description": "Also write the certificate to the folder's 'claim', for "
                                                      "check_certificate (positive definite B only)."},
                "precision": {"type": "string", "enum": ["double", "single", "auto"],
                              "description": "Precision of the factorization; auto saves memory when needed."},
                "threads": {"type": "integer", "minimum": 0, "description": "0 (default): chosen by hsolve."},
                "memory_budget_gb": {"type": "number", "exclusiveMinimum": 0,
                                     "description": "Memory to plan with, in GiB. Default: most of what is available."},
                "time_limit_s": {"type": "number", "exclusiveMinimum": 0,
                                 "description": "The run is stopped after so many seconds, without a result. Default 600."},
                "slice_size": {"type": "integer", "minimum": 0, "description": "Tuning; default 0 = automatic."},
                "block_size": {"type": "integer", "minimum": 0, "description": "Tuning; default 0 = automatic."},
                "config": {"type": "object",
                           "description": "Rarely needed keys of config.json: " + ", ".join(CONFIG_KEYS) + "."},
                "out": {"type": "string", "description": "New folder for the results. Default: hsolve-runs/<date> in the "
                                                         "first of the server's folders."},
                "max_values": {"type": "integer", "minimum": 0, "maximum": MAX_VALUES,
                               "description": "At most so many eigenvalues in the answer (default 50); the folder has all."},
            },
        },
        "annotations": {"title": "Solve a Hermitian eigenproblem", "readOnlyHint": False, "destructiveHint": False,
                        "idempotentHint": False, "openWorldHint": False},
    },
    {
        "name": "explain_report",
        "title": "Explain a finished run",
        "description":
            "Reads a result folder of hsolve and says in plain sentences for which matrix files what was proved, what was "
            "not, and what to try next. It reads hsolve's report; it does not check the numbers again.",
        "inputSchema": {
            "type": "object", "additionalProperties": False, "required": ["folder"],
            "properties": {
                "folder": _FOLDER, **_TARGET,
                "max_values": {"type": "integer", "minimum": 0, "maximum": MAX_VALUES,
                               "description": "At most so many eigenvalues in the answer (default 50)."},
            },
        },
        "annotations": {"title": "Explain a finished run", "readOnlyHint": True, "openWorldHint": False},
    },
    {
        "name": "check_certificate",
        "title": "Check an exported certificate",
        "description":
            "Checks a certificate exported by solve (export_certificate: true) against the matrix files, with a program "
            "that shares no code with hsolve. The answer names the program and what its result means: check_claim only "
            "finds damaged or mismatched files and proves nothing; hscheck, if installed, gives a proof.",
        "inputSchema": {
            "type": "object", "additionalProperties": False, "required": ["claim", "A"],
            "properties": {
                "claim": {"type": "string", "description": "The exported folder: 'claim' in the folder of the run, or "
                                                           "the folder of the run itself."},
                "A": _A, "B": _B,
                "checker": {"type": "string", "enum": ["auto", "check_claim", "hscheck"],
                            "description": "Default auto: hscheck if the environment variable HSOLVE_HSCHECK names it, "
                                           "else check_claim."},
                "tol": {"type": "number", "exclusiveMinimum": 0, "maximum": 1e-2,
                        "description": "check_claim: the tolerance of the solve (default: that of the run, else 1e-10). "
                                       "hscheck: the largest accepted relative error of a value (default 1e-8)."},
                "time_limit_s": {"type": "number", "exclusiveMinimum": 0, "description": "Default 600."},
            },
        },
        "annotations": {"title": "Check an exported certificate", "readOnlyHint": True, "openWorldHint": False},
    },
]


def find_program(name: str = "hsolve") -> Path | None:
    """The hsolve program: $HSOLVE, that of this package or build tree, else that of the PATH."""
    named = os.environ.get("HSOLVE")
    if named:
        return Path(named).resolve() if os.access(named, os.X_OK) and Path(named).is_file() else None
    base = HERE.parents[1]  # <package>/python/hsolve, build/<preset>/python/hsolve
    for p in (base / "bin" / name, base / name):
        if p.is_file() and os.access(p, os.X_OK):
            return p
    found = shutil.which(name)
    return Path(found).resolve() if found else None


def find_checker() -> Path | None:
    """The folder that holds tools/eval/check_claim.py: the binary package or the repository."""
    return next((p for p in HERE.parents[:5] if (p / "tools" / "eval" / "check_claim.py").is_file()), None)


def target_of(args: dict) -> tuple[dict | None, list[str]]:
    """The one target among the arguments, and what a conversion of units did."""
    given = [n for n in ("sigma", "interval", "smallest", "largest", "frequency_ghz") if n in args]
    if not given:
        if "k" in args:
            raise refused("k is given without sigma", "Give sigma together with k.")
        return None, []
    if len(given) > 1:
        raise refused(f"more than one target: {', '.join(given)}", "Give exactly one of them.")
    mode, remarks = given[0], []
    if mode in ("smallest", "largest"):
        if "k" in args:
            raise refused(f"k does not go with {mode}: '{mode}' itself is the number")
        return {"mode": mode, "k": int(args[mode])}, []
    if mode == "frequency_ghz":
        if "length_unit" not in args:
            raise refused("frequency_ghz needs length_unit, the unit of length of the mesh",
                          "If you do not know it, find it out; a wrong unit gives eigenvalues of another frequency.")
        f = args["frequency_ghz"]
        fs = f if isinstance(f, list) else [f]
        if any(x < 0 for x in fs):
            raise refused("frequency_ghz must not be negative")
        values = [frequency_to_lambda(x, args["length_unit"]) for x in fs]
        remarks = [f"{num(x)} GHz was converted to lambda = (2 pi f / c)^2 = {v!r} per {args['length_unit']}^2. This is "
                   "right only if the eigenvalue of these matrices is k0^2 and their unit of length is "
                   f"{args['length_unit']}." for x, v in zip(fs, values)]
        args = {**args, "sigma": values[0], "interval": values}
        mode = "interval" if isinstance(f, list) else "sigma"
    elif "length_unit" in args:
        raise refused("length_unit goes with frequency_ghz only; sigma and interval are used as they are")
    if mode == "interval":
        lo, hi = (None if x is None else float(x) for x in args["interval"])
        if lo is None and hi is None:
            raise refused("interval: only one end may be null", "For all eigenvalues ask for smallest = the order of A.")
        if lo is not None and hi is not None and not lo < hi:
            raise refused(f"interval: LO must be below HI, got [{full(lo)}, {full(hi)}]")
        if "k" in args:
            raise refused("k does not go with an interval: all eigenvalues in it are computed")
        return {"mode": "interval", "lower": lo, "upper": hi}, remarks
    if "k" not in args:
        raise refused("k is missing: how many eigenvalues nearest to sigma?")
    return {"mode": "nearest", "sigma": float(args["sigma"]), "k": int(args["k"])}, remarks


def frequency_to_lambda(ghz: float, unit: str) -> float:
    return (2 * math.pi * ghz * 1e9 / SPEED_OF_LIGHT * LENGTH_UNITS[unit]) ** 2


def lambda_to_frequency(value: float, unit: str) -> float:
    return math.sqrt(value) / LENGTH_UNITS[unit] * SPEED_OF_LIGHT / (2 * math.pi) / 1e9


def read_npy_vector(path: Path) -> list[float]:
    """A one-dimensional little-endian float64 or complex128 array (as hsolve writes them), without NumPy."""
    with open(path, "rb") as f:
        if f.read(6) != b"\x93NUMPY":
            raise ValueError("not an npy file")
        major = f.read(2)[0]
        size, = struct.unpack("<H", f.read(2)) if major == 1 else struct.unpack("<I", f.read(4))
        head = ast.literal_eval(f.read(min(size, 65536)).decode("latin-1"))
        shape, kind = head["shape"], head["descr"]
        if len(shape) != 1 or kind not in ("<f8", "<c16"):
            raise ValueError(f"unexpected array {kind} {shape}")
        n = shape[0] * (2 if kind == "<c16" else 1)
        data = f.read(8 * n)
        if len(data) != 8 * n:
            raise ValueError("truncated npy file")
    values = list(struct.unpack(f"<{n}d", data))
    return [complex(a, b) for a, b in zip(values[::2], values[1::2])] if kind == "<c16" else values


def file_digest(path: Path | None) -> str | None:
    """SHA-256 of a file; None if it is not there or cannot be read."""
    digest = hashlib.sha256()
    try:
        with open(path or "", "rb") as f:
            while block := f.read(1 << 20):
                digest.update(block)
    except OSError:
        return None
    return digest.hexdigest()


def file_state(path: str) -> dict | None:
    """What tells that a matrix file was written anew, without reading it all."""
    try:
        s = os.stat(path)
    except OSError:
        return None
    return {"bytes": s.st_size, "modified_ns": s.st_mtime_ns}


def matrix_order(path: Path) -> int | None:
    """The number of rows that the head of a matrix file states, without NumPy; None if it cannot be read (hsolve then
    says what is wrong with the file)."""
    def npy_head(f: Any) -> tuple[dict, int]:
        if f.read(6) != b"\x93NUMPY":
            raise ValueError("not an npy file")
        major = f.read(2)[0]
        size, = struct.unpack("<H", f.read(2)) if major == 1 else struct.unpack("<I", f.read(4))
        return ast.literal_eval(f.read(min(size, 65536)).decode("latin-1")), size

    try:
        kind = path.suffix.lower()
        if kind == ".npz":
            with zipfile.ZipFile(path) as z, z.open("shape.npy") as f:
                descr = npy_head(f)[0]["descr"]
                rows, = struct.unpack({"<i8": "<q", "<i4": "<i"}[descr], f.read(int(descr[2:])))
        elif kind == ".npy":
            with open(path, "rb") as f:
                rows = npy_head(f)[0]["shape"][0]
        else:
            with open(path, "rb") as f:
                rows = int(next(line for line in f if line.strip() and not line.startswith(b"%")).split()[0])
        return rows if rows > 0 else None
    except (OSError, ValueError, SyntaxError, KeyError, IndexError, TypeError, StopIteration, RuntimeError, EOFError,
            struct.error, zipfile.BadZipFile, NotImplementedError):
        return None


def is_open(target: dict | None) -> bool:
    return bool(target) and target.get("mode") == "interval" and None in (target.get("lower"), target.get("upper"))


class Toolbox:
    """The tools with their settings. ``call`` returns the answer of a tool, or raises ToolError / Cancelled."""

    def __init__(self, roots: list[str | os.PathLike], jobs: int = 1, threads: int = 0, memory_gb: float | None = None,
                 max_seconds: float = 86400.0):
        self.space = Workspace(roots)
        self.processes = Processes()
        self.threads, self.memory_gb, self.max_seconds = threads, memory_gb, max_seconds
        self._heavy = threading.BoundedSemaphore(jobs)   # solves and checks
        self._light = threading.BoundedSemaphore(4)      # looking at a matrix must not wait for a solve

    def call(self, name: str, arguments: dict, call: Call | None = None) -> dict:
        tool = next(t for t in TOOLS if t["name"] == name)
        args = check_arguments(tool["inputSchema"], arguments)
        return getattr(self, name)(args, call or Call())

    # ---- helpers

    def _limit(self, args: dict, default: float) -> float:
        limit = float(args.get("time_limit_s", min(default, self.max_seconds)))
        if limit > self.max_seconds:
            raise refused(f"time_limit_s = {num(limit)} is above this server's maximum of {num(self.max_seconds)}")
        return limit

    @staticmethod
    def _wait(slot: threading.BoundedSemaphore, call: Call) -> float:
        start = time.monotonic()
        told = start
        while not slot.acquire(timeout=0.1):
            if call.cancelled.is_set():
                raise Cancelled
            if time.monotonic() - told > 5:
                told = time.monotonic()
                call.progress("waiting for another run to end")
        return time.monotonic() - start

    def _environment(self) -> dict[str, str]:
        env = dict(os.environ)
        if self.memory_gb:
            inherited = env.get("HSOLVE_MEMORY_LIMIT_GB", "")
            try:
                env["HSOLVE_MEMORY_LIMIT_GB"] = repr(min(self.memory_gb, float(inherited or "inf")))
            except ValueError:
                env["HSOLVE_MEMORY_LIMIT_GB"] = repr(self.memory_gb)
        return env

    # ---- inspect_matrix

    def inspect_matrix(self, args: dict, call: Call) -> dict:
        a = self.space.matrix(args["A"], "A")
        b = self.space.matrix(args["B"], "B") if "B" in args else None
        limit = self._limit(args, 120.0)
        request = {"A": str(a), "B": str(b) if b else None, "sigma": args.get("sigma")}
        self._wait(self._light, call)
        try:
            rc, out, err, seconds, stopped = self.processes.run(
                [sys.executable, str(HERE / "agent_inspect.py")], call, limit, stdin=json.dumps(request).encode(),
                env={**self._environment(), "OPENBLAS_NUM_THREADS": str(self.threads or 4)})
        finally:
            self._light.release()
        if stopped:
            raise ToolError("time_limit", f"inspect_matrix was stopped after {num(limit)} s", ["Raise time_limit_s."])
        try:
            answer = json.loads(out)
        except ValueError:
            tail = err.decode("utf-8", "replace").strip()[-600:]
            raise ToolError("killed" if rc < 0 else "crashed", f"inspect_matrix ended with status {rc}: {tail}",
                            None if rc < 0 else ["The file may be damaged; try to load it with SciPy."]) from None
        if "error" in answer:
            raise ToolError(answer["error"], answer["message"], answer.get("next"))
        answer["seconds"] = round(seconds, 2)
        return answer

    # ---- solve

    def solve(self, args: dict, call: Call) -> dict:
        target, remarks = target_of(args)
        if target is None:
            raise refused("no target is given",
                          "Give sigma and k, or interval, smallest, largest, or frequency_ghz with length_unit.",
                          "inspect_matrix shows the range of the eigenvalues.")
        a = self.space.matrix(args["A"], "A")
        b = self.space.matrix(args["B"], "B") if "B" in args else None
        limit = self._limit(args, 600.0)
        budget = args.get("memory_budget_gb")
        if budget and self.memory_gb and budget > self.memory_gb:
            raise refused(f"memory_budget_gb = {num(budget)} is above this server's limit of {num(self.memory_gb)} GiB")
        # hsolve has no interval with an open end: the smallest (largest) k are asked, with more of them until one lies
        # beyond the other end or there are no more.
        order = matrix_order(a) if is_open(target) else None
        ask = target
        if is_open(target):
            if args.get("certificate") == "off":
                raise refused("an interval with an open end needs the certificate: only the count tells when all "
                              "eigenvalues are found", "Leave certificate away, or give both ends.")
            ask = {"mode": "smallest" if target["lower"] is None else "largest", "k": min(FIRST_K, order or 1)}
        config = self._config(args, ask)
        if "out" in args:
            self.space.resolve(args["out"])
        program = find_program()
        if program is None:
            raise ToolError("no_program", "no hsolve program in the package, in $HSOLVE or in the PATH")
        out = self.space.new_folder(args.get("out"))
        if args.get("export_certificate"):
            config["export_certificate"] = str(out / "claim")
        command = [str(program), "--A", str(a), *(["--B", str(b)] if b else []), "--config", str(out / "config.json"),
                   "--out", str(out), "--log", str(out / "events.jsonl"), "-q"]
        record = {"tool": "hsolve solve", "arguments": args, "target": target, "solver_target": ask, "A": str(a),
                  "B": str(b) if b else None, "command": command, "remarks": remarks,
                  "started": datetime.datetime.now().isoformat(timespec="seconds"), "ended": None}
        env = self._environment()
        scratch = None
        ended, spent = "server closed", 0.0
        try:
            self._write_config(out, config)
            self._write_record(out, record)
            waited = self._wait(self._heavy, call)
            try:
                if "MUMPS_OOC_TMPDIR" not in env:  # factors that do not fit in memory: inside the folder, not in /tmp
                    scratch = env["MUMPS_OOC_TMPDIR"] = tempfile.mkdtemp(prefix="scratch-", dir=out)
                record["matrices"] = {name: file_state(record[name]) for name in ("A", "B") if record[name]}
                self._write_record(out, record)
                while True:
                    note = f"k = {ask['k']}: " if ask is not target else ""
                    rc, _, _, seconds, stopped = self.processes.run(
                        command, call, limit - spent, output=out / SOLVER_OUTPUT, env=env,
                        status=lambda: note + _last_event(out / "events.jsonl"))
                    spent += seconds
                    more = None if ask is target or stopped or rc not in (0, 1) else self._more(out, target, config, order)
                    if more is None:
                        break
                    more, at_least = more
                    record.setdefault("attempts", []).append({"k": ask["k"], "seconds": round(seconds, 3), "at_least": at_least})
                    ask = {**ask, "k": more}
                    config["target"] = record["solver_target"] = ask
                    for name in ("report.json", "eigenvalues.npy", "eigenvectors.npy", "events.jsonl", SOLVER_OUTPUT):
                        (out / name).unlink(missing_ok=True)  # of the attempt before
                    shutil.rmtree(out / "claim", ignore_errors=True)
                    self._write_config(out, config)
                    self._write_record(out, record)
            finally:
                self._heavy.release()
            ended = stopped or f"exit status {rc}"
            record.update(exit_status=rc, seconds=round(spent, 3), waited_s=round(waited, 3), files=self._digests(out))
        except Cancelled:
            ended = "cancelled"
            raise
        finally:
            if scratch:
                shutil.rmtree(scratch, ignore_errors=True)
            record["ended"] = ended
            record["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
            self._write_record(out, record)
        if stopped or rc not in (0, 1):
            raise self._failure(out, record)
        return self._explain(out, record, args.get("max_values", 50))

    def _digests(self, folder: Path) -> dict[str, str | None]:
        return {name: file_digest(self.space.member(folder, name)) for name in RESULT_FILES}

    def _more(self, folder: Path, target: dict, config: dict, order: int | None) -> tuple[int, int] | None:
        """For an interval with an open end: the k of the next attempt, or None if there is nothing to gain; and how many
        eigenvalues the interval holds at least, as far as this attempt proves it (0: it does not)."""
        try:
            report = self._read_json(folder, "report.json")
            said = assess(report, target, config)
            values = [p["lambda_re"] for p in report["pairs"]]
        except (ToolError, TypeError, ValueError, KeyError, AttributeError, IndexError, OverflowError):
            return None  # _explain says what is wrong
        k, total = config["target"]["k"], said["count_in_window"]
        if total is None or not values:
            return None
        end = target["upper"] if target["lower"] is None else target["lower"]
        proved = said["basis"] and "problem" not in config  # there is a count, and no assertion that it rests on
        inside = sum(1 for i in said["listed"] if abs(values[i] - end) > (said["errors"][i] or 0.0)) if proved else 0
        if said["covers"] or k >= (order or report["n"]):
            # hsolve reports failure when fewer than k exist (outside of the zero band): ask for those that do.
            return (total, inside) if not said["success"] and 0 < total < k else None
        # The number of eigenvalues below x grows like x^1.5 in a volume; rather too many than another attempt.
        first, last = values[0], values[-1]
        part = (last - first) / (end - first) if end != first else 0.0
        guess = 1.2 * k / part ** 1.5 if part > 1e-6 else math.inf
        return min(int(min(max(2.0 * k, guess), 16.0 * k)) + 1, order or report["n"]), inside

    def _config(self, args: dict, target: dict) -> dict:
        extra = args.get("config") or {}
        for key in extra:
            if key not in CONFIG_KEYS:
                raise refused(f"config: the key '{key}' cannot be set here",
                              "Allowed: " + ", ".join(CONFIG_KEYS) + ". Other options are arguments of the tool.")
        delta = extra.get("certificate_delta")
        if delta is not None and not (isinstance(delta, (int, float)) and 0 < delta <= MAX_FAILURE):
            raise refused(f"config: certificate_delta must be above 0 and at most {MAX_FAILURE:g}: it is the probability "
                          "of missing an eigenvalue")
        config = {"target": target, **extra}
        for name, key in (("tol", "tol"), ("precision", "factor_precision"), ("certificate", "certificate"),
                          ("memory_budget_gb", "memory_budget_gb"), ("zero_filter_tol", "zero_filter_tol"),
                          ("slice_size", "slice_size"), ("block_size", "block_size")):
            if name in args:
                config[key] = args[name]
        threads = int(args.get("threads", 0))
        config["threads"] = min(threads or self.threads, self.threads) if self.threads else threads
        return config

    @staticmethod
    def _write_config(out: Path, config: dict) -> None:
        (out / "config.json").write_text(json.dumps(config, indent=1) + "\n")

    @staticmethod
    def _write_record(out: Path, record: dict) -> None:
        """Replaces run.json in one step: explain_report may read it at any time."""
        part = out / (RUN_FILE + ".part")
        try:
            part.write_text(json.dumps(record, indent=1, default=str) + "\n")
            os.replace(part, out / RUN_FILE)
        except OSError:  # a full disk must not hide the result
            pass

    def _failure(self, folder: Path, record: dict) -> ToolError:
        """The error of a run without results: from hsolve's own message, or from the way it ended."""
        text = ""
        p = self.space.member(folder, SOLVER_OUTPUT)
        if p:
            with open(p, "rb") as f:
                f.seek(max(0, p.stat().st_size - 8192))
                text = f.read().decode("utf-8", "replace")
        rc, ended = record.get("exit_status"), record.get("ended")
        more = {"folder": str(folder), "exit_status": rc}
        if ended == "time_limit":
            known = max((a["at_least"] for a in record.get("attempts") or []), default=0)
            return ToolError("time_limit", f"stopped after {num(record.get('seconds'))} s; last step: "
                                           f"{_last_event(folder / 'events.jsonl')}"
                             + (f"; the interval holds at least {known} eigenvalues" if known else ""), **more)
        if ended is None:
            return ToolError("refused", "the run has not ended: it is still running, or its server was killed",
                             ["Wait and ask again; if nothing changes, solve again."], **more)
        if ended in ("cancelled", "server closed"):
            return ToolError("refused", "the run was cancelled" if ended == "cancelled" else
                             "the run was stopped because its server ended", ["Solve again."], **more)
        code, message = "crashed", text.strip()[-1500:] or f"exit status {rc}"
        for line in text.splitlines():
            if line.startswith("hsolve: error"):
                message = line[len("hsolve: "):]
                name = line.split("[", 1)[1].split("]", 1)[0] if "error [" in line else "crashed"
                code = name if name in ADVICE else "crashed"
                break  # the program writes one; a later one would be part of its text
        if isinstance(rc, int) and rc < 0:
            code, message = "killed", f"killed by signal {-rc}"
        return ToolError(code, message, **more)

    # ---- explain_report

    def explain_report(self, args: dict, call: Call) -> dict:
        folder = self.space.folder(args["folder"])
        target, _ = target_of(args)
        record = self._record(folder)
        if target:
            if record.get("target") and record["target"] != target:
                raise refused(f"the run had the target {json.dumps(record['target'])}, not {json.dumps(target)}",
                              "Leave the target away, or solve again with the other one.")
            record["target"] = target
        return self._explain(folder, record, args.get("max_values", 50))

    def _record(self, folder: Path) -> dict:
        """run.json, or {} for a folder of the command line."""
        record = self._read_json(folder, RUN_FILE, empty={"tool": "hsolve solve", "ended": None})  # just being claimed
        if not isinstance(record, dict) or not record.get("tool"):
            return {}
        bad = [k for k, kind in _RECORD.items() if not isinstance(record.get(k, ()), kind)]
        if bad and record.get("ended") in _DELIVERED:
            raise ToolError("io", f"'{folder / RUN_FILE}' is damaged: {', '.join(bad)}",
                            ["Nothing can be said about this result; solve again."])
        return record

    def _read_json(self, folder: Path, name: str, empty: Any = None) -> Any:
        p = self.space.member(folder, name)
        if p is None:
            return None
        if p.stat().st_size > MAX_REPORT_BYTES:
            raise refused(f"'{p}' is too large for a report")
        try:
            text = p.read_bytes()
            return json.loads(text) if text or empty is None else empty
        except (ValueError, RecursionError) as e:
            raise ToolError("io", f"'{p}' is not valid JSON: {e}", ["The folder is damaged; solve again."]) from None

    def _explain(self, folder: Path, record: dict, most: int) -> dict:
        report = self._read_json(folder, "report.json")
        delivered = record.get("ended") in _DELIVERED
        other = [n for n, digest in self._digests(folder).items() if digest != record["files"].get(n)] if delivered else []
        if other:
            raise ToolError("io", f"'{folder}' holds files of two runs, or files that were changed: {', '.join(other)} "
                                  f"{'is' if len(other) == 1 else 'are'} not what the solve with A = {record['A']} left there "
                                  f"at {record['finished']}",
                            ["Do not take the numbers of this folder for eigenvalues of that matrix; solve again.",
                             "Give a run of the command line a folder of its own (--out): explain_report then explains it."])
        if record.get("tool") and (not delivered or report is None):
            try:
                raise self._failure(folder, record)
            except (TypeError, ValueError, AttributeError, KeyError) as e:
                raise ToolError("io", f"'{folder / RUN_FILE}' is damaged ({type(e).__name__}: {e})",
                                ["Nothing can be said about this result; solve again."]) from None
        if report is None:
            raise ToolError("io", f"'{folder}' holds no report.json: not a result folder of hsolve, or the run failed",
                            ["Give the folder that was the --out of hsolve or that solve returned."])
        if not isinstance(report, dict) or report.get("solver") != "hsolve" or report.get("schema_version") != 1:
            raise ToolError("io", f"'{folder}/report.json' is not a report of hsolve in a known version",
                            ["Nothing can be said about this result."])
        config = self._read_json(folder, "config.json") if record.get("tool") else None
        target = record.get("target")
        ran = record.get("solver_target", target)
        if isinstance(config, dict) and config.get("target") != ran:
            raise ToolError("io", f"'{folder}' holds files of two runs: config.json has the target "
                                  f"{json.dumps(config.get('target'))[:200]}, run.json {json.dumps(ran)[:200]}",
                            ["Do not use the numbers of this folder; solve again."])
        try:
            values, others, problem = self._values(folder, report)
            said = assess(report, target, config if isinstance(config, dict) else None)  # None: hsolve's own folder
        except (TypeError, ValueError, KeyError, AttributeError, IndexError, OverflowError) as e:
            raise ToolError("io", f"'{folder}/report.json' is damaged ({type(e).__name__}: {e})",
                            ["Nothing can be said about this result; solve again."]) from None
        if problem:
            raise ToolError("io", problem, ["The files of this folder do not belong together; solve again."])
        mode = (target or {}).get("mode")
        mine = said["listed"]
        if target and not record.get("tool"):  # the order of the run may be that of another target
            mine = sorted(mine, key=lambda i: abs(values[i] - target["sigma"]) if mode == "nearest" else
                          -values[i] if mode == "largest" else values[i])
        shown = [values[i] for i in mine[:most]]
        answer = {k: said[k] for k in ("answer", "success", "completeness")}
        about = self._matrices(folder, record, report, answer)
        answer["eigenvalues"] = shown
        if any(e is not None for e in said["errors"]):
            answer["eigenvalue_errors" + ("" if said["largest_value_error_estimate"] is None else "_estimate")] = \
                [rounded_up(said["errors"][i]) for i in mine[:most]]
        answer["eigenvalues_total"] = len(mine)
        notes = [f"Only the first {most} of {len(mine)} are listed here."] if len(mine) > most else []
        if len(mine) < len(values):
            notes.append(f"The run computed {len(values)}: eigenvalues.npy also has {len(values) - len(mine)} outside of the "
                         "interval that was asked.")
        elif notes:
            notes.append("eigenvalues.npy has all.")
        if notes:
            answer["eigenvalues_note"] = " ".join(notes)
        if others:
            answer["complex_eigenvalues"] = [[z.real, z.imag] for z in others[:most]]
            answer["complex_eigenvalues_total"] = len(others)
        unit = (record.get("arguments") or {}).get("length_unit") if record.get("tool") else None
        if unit in LENGTH_UNITS:
            answer["frequencies_ghz"] = [lambda_to_frequency(x, unit) if x > 0 else None for x in shown]
        for k in ("ties_within", "proved", "not_proved", "remarks", "next", "basis", "window", "count_in_window",
                  "failure_probability", "largest_value_error", "largest_value_error_estimate", "largest_backward_error"):
            if said[k] not in (None, []):
                answer[k] = said[k]
        answer["remarks"] = [*about, *record.get("remarks", []), *said["remarks"]]
        warnings = [str(w) for w in report.get("warnings") or []]
        answer["warnings"] = [w[:400] for w in warnings[:15]]
        if len(warnings) > 15:
            answer["warnings"].append(f"... and {len(warnings) - 15} more in report.json")
        if target:
            answer["target"] = target
        answer["problem"] = {k: report.get(k) for k in ("problem", "n", "complex_scalars", "scale")}
        answer["order"] = "as written by hsolve" if not target else "by distance from sigma" if mode == "nearest" else \
            "descending" if mode == "largest" or record.get("tool") and ran["mode"] == "largest" else "ascending"
        export = report.get("certificate_export")
        if export:
            answer["certificate_export"] = str(folder / "claim") if export.get("written") and record.get("tool") else \
                "written" if export.get("written") else f"NOT written: {str(export.get('note'))[:400]}"
            if not export.get("written"):
                answer["remarks"].append(f"The certificate was not exported: {str(export.get('note'))[:400]}")
        if record.get("tool"):
            answer["exit_status"] = record.get("exit_status")
        answer["seconds"] = report.get("time_total_s")
        answer["peak_memory_gib"] = round((report.get("peak_rss_bytes") or 0) / 2 ** 30, 3)
        answer["folder"] = str(folder)
        answer["source"] = f"report.json of hsolve {report.get('version')}; the numbers were not checked again."
        return answer

    def _matrices(self, folder: Path, record: dict, report: dict, answer: dict) -> list[str]:
        """Puts into the answer which matrices it is about and when the run ended; returns remarks about them."""
        if not record.get("tool"):
            written = datetime.datetime.fromtimestamp(os.stat(folder / "report.json").st_mtime).isoformat(timespec="seconds")
            standard = report.get("problem") == "standard"
            answer.update(A="not recorded", B=None if standard else "not recorded", finished=written)
            return ["A folder of the command line does not say which matrix files were solved: the answer is about those of the "
                    f"run that wrote this report.json at {written}."]
        answer.update({k: record[k] for k in ("A", "B", "finished")})
        remarks, news = [], []
        for name in ("A", "B"):
            path = record[name]
            if path is None:
                continue
            if not self.space._inside(Path(os.path.realpath(path))):
                remarks.append(f"Whether the file of {name} has changed since the run is not known: '{path}' lies outside of the "
                               "folders of this server.")
                continue
            now = file_state(path)
            if now is None or now != record["matrices"].get(name):
                news.append(f"the file of {name} {'is gone' if now is None else 'has changed since the run began'}")
        if news:
            what = " and ".join(news)
            answer["answer"] += f" But {what}: this is about the matrices of the run."
            remarks.append(f"{what[0].upper()}{what[1:]}: the answer does not hold for what is there now.")
        return remarks

    def _values(self, folder: Path, report: dict) -> tuple[list[float], list[complex], str | None]:
        """The eigenvalues of the folder, and a message if they are not those of the report."""
        pairs = report.get("pairs") or []
        said = [p.get("lambda_re") for p in pairs if not p.get("lambda_im")]
        said_complex = [complex(p["lambda_re"], p["lambda_im"]) for p in pairs if p.get("lambda_im")]
        path = self.space.member(folder, "eigenvalues.npy")
        if path is None:
            return [], [], f"'{folder}' has a report.json but no eigenvalues.npy"
        try:
            values = read_npy_vector(path)
        except (ValueError, SyntaxError, KeyError, TypeError, struct.error) as e:
            return [], [], f"'{path}' cannot be read: {e}"
        if len(values) != len(said) or any(x != y for x, y in zip(values, said)):
            return [], [], f"'{path}' and report.json hold different eigenvalues"
        return values, said_complex, None

    # ---- check_certificate

    def check_certificate(self, args: dict, call: Call) -> dict:
        folder = self.space.folder(args["claim"])
        run = folder
        if not self._claims(folder) and self._claims(folder / "claim"):
            folder = self.space.folder(str(folder / "claim"))
        elif folder.name == "claim":
            run = folder.parent
        claims = self._claims(folder)
        if not claims:
            raise ToolError("io", f"'{folder}' holds no complete certificate (claim.json)",
                            ["Solve again with export_certificate: true (positive definite B only)."])
        for c in claims:
            self._confine(c)
        a = self.space.matrix(args["A"], "A")
        b = self.space.matrix(args["B"], "B") if "B" in args else None
        limit = self._limit(args, 600.0)
        config = self._read_json(run, "config.json") if self._inside_run(run) else None
        config = config if isinstance(config, dict) else {}

        which, stronger = args.get("checker", "auto"), os.environ.get("HSOLVE_HSCHECK")
        if which == "auto":
            which = "hscheck" if stronger else "check_claim"
        if which == "hscheck":
            if not stronger or not Path(stronger).is_file() or not os.access(stronger, os.X_OK):
                raise refused("hscheck cannot be used: the environment variable HSOLVE_HSCHECK "
                              + ("is not set" if not stronger else f"names '{stronger}', which is not a program"),
                              "checker \"check_claim\" is available, but it proves nothing.")
            return self._hscheck(stronger, claims, a, b, config, run, args, limit, call)
        return self._check_claim(folder, claims, a, b, config, args, limit, call)

    def _inside_run(self, folder: Path) -> bool:
        return self.space.member(folder, RUN_FILE) is not None

    @staticmethod
    def _claims(folder: Path) -> list[Path]:
        if (folder / "claim.json").is_file():
            return [folder]
        return sorted(p.parent for p in folder.glob("window*/claim.json"))

    def _confine(self, claim: Path) -> None:
        """The files that a claim.json names must lie in the server's folders, like every other file."""
        doc = self._read_json(claim, "claim.json")
        if doc is None:
            raise refused(f"'{claim}/claim.json' is a link out of the folders of this server")
        doc = doc if isinstance(doc, dict) else {}
        ends = [doc.get(k) if isinstance(doc.get(k), dict) else {} for k in ("lower", "upper")]
        for name in (doc.get("eigenvalues"), doc.get("eigenvectors"), *(e.get("file") for e in ends)):
            if isinstance(name, str):
                self.space.resolve(str(claim / name))

    def _run_checker(self, command: list[str], call: Call, limit: float, **more: Any) -> tuple[int, str, str, float]:
        self._wait(self._heavy, call)
        try:
            rc, out, err, seconds, stopped = self.processes.run(command, call, limit, **more)
        finally:
            self._heavy.release()
        if stopped:
            raise ToolError("time_limit", f"the check was stopped after {num(limit)} s; nothing was checked",
                            ["Raise time_limit_s."])
        return rc, out.decode("utf-8", "replace"), err.decode("utf-8", "replace"), seconds

    def _check_claim(self, folder: Path, claims: list[Path], a: Path, b: Path | None, config: dict, args: dict,
                     limit: float, call: Call) -> dict:
        root = find_checker()
        if root is None:
            raise ToolError("no_program", "tools/eval/check_claim.py is not part of this installation",
                            ["Use the binary package or the repository of hsolve."])
        if any(p and p.suffix.lower() != ".npz" for p in (a, b)):
            raise refused("check_claim reads .npz files only", "Convert the matrix with scipy.sparse.save_npz.")
        tol = float(args.get("tol", config.get("tol", 1e-10)))
        rc, out, err, seconds = self._run_checker(
            [sys.executable, "-m", "tools.eval.check_claim", str(folder), str(a), *([str(b)] if b else []), "--tol",
             repr(tol), "--json"], call, limit, cwd=root, env={**self._environment(), "PYTHONPATH": str(root)})
        if rc not in (0, 1, 2) or "Traceback (most recent call last)" in err:  # it did not judge the files, it broke
            raise ToolError("killed" if rc < 0 else "no_scipy" if "No module named" in err else "crashed",
                            f"check_claim ended with status {rc} and checked nothing: {err.strip()[-400:]}",
                            None if rc < 0 or "No module named" in err else ["Check that the matrix files can be read."])
        good = rc == 0
        answer = {
            "answer": ("The exported files are consistent with the matrices (check_claim found no contradiction). This is "
                       "NOT a proof that no eigenvalue is missing." if good else
                       "The check FAILED: " + (err.strip()[-600:] or f"status {rc}") + " Do not use this certificate."),
            "checker": "check_claim", "result": "consistent" if good else "contradiction" if rc == 1 else "no result",
            "passed": good,
            "proves": "Nothing. It finds damaged, incomplete or mismatched files with floating-point tests (random "
                      "vectors), without bounds of the rounding errors." if good else "Nothing.",
        }
        if good:
            answer["windows"] = [{"window": r["window"], "count": r["count"],
                                  "largest_backward_error": r["max_backward_error"]} for r in json.loads(out).values()]
            answer["next"] = ["For a proof independent of hsolve the stronger checker hscheck is needed (environment "
                              "variable HSOLVE_HSCHECK). It is not published; docs/FORMATS.md section 6 describes the "
                              "files for whoever writes such a checker."]
        else:
            answer["next"] = ["Check that A and B are the files of that run. If they are, solve again and export anew."]
        return {**answer, "tolerance": tol, "claim": str(folder), "seconds": round(seconds, 2)}

    def _hscheck(self, program: str, claims: list[Path], a: Path, b: Path | None, config: dict, run: Path, args: dict,
                 limit: float, call: Call) -> dict:
        if any(p and p.suffix.lower() == ".mtx" for p in (a, b)):
            raise refused("hscheck reads .npz and .npy files only", "Convert the matrix with scipy.sparse.save_npz.")
        # hscheck knows no zero band: with one it can check the windows, not the target.
        band = isinstance(config.get("zero_filter_tol"), (int, float)) and config["zero_filter_tol"] >= 0
        target = config.get("target") if len(claims) == 1 and not band and isinstance(config.get("target"), dict) else None
        results, total = [], 0.0
        for claim in claims:
            command = [program, "--A", str(a), *(["--B", str(b)] if b else []), "--claim", str(claim)]
            if target:
                command += ["--config", str(self.space.member(run, "config.json"))]
            if "tol" in args:
                command += ["--tol", repr(float(args["tol"]))]
            if self.threads:
                command += ["--threads", str(self.threads)]
            rc, out, err, seconds = self._run_checker(command, call, limit - total)
            total += seconds
            lines = [line.strip() for line in out.splitlines() if line.strip()]
            pick = lambda key: [line[len(key):].strip(" :") for line in lines if line.startswith(key)]  # noqa: E731
            # The exit status decides; "not verified" contains the word "verified" too.
            good = rc == 0 and bool(lines) and lines[0].startswith("verified")
            results.append({"claim": str(claim), "verified": good, "status": rc,
                            "first_line": lines[0][:400] if lines else err.strip()[-400:],
                            "proved": [p[:600].rstrip(".") + "." for p in pick("proved")] if good else [],
                            "reason": [r[:600] for r in pick("reason")][:3], "notes": [n[:400] for n in pick("note")][:5]})
        good = all(r["verified"] for r in results)
        reason = next(((r["reason"] or [r["first_line"]])[0] for r in results if not r["verified"]), "")
        return {
            "answer": ("Verified by hscheck, a program independent of hsolve: "
                       + " ".join(p[:1].upper() + p[1:] for r in results for p in r["proved"])
                       + ("" if target else " The target of the run was NOT part of this check, only the window"
                                            + (" on each side of the zero band." if band else "."))
                       if good else f"NOT verified by hscheck: {reason.rstrip('.')}. Do not claim a proof."),
            "checker": "hscheck", "result": "verified" if good else "not verified", "passed": good,
            "proves": ("Exactly the sentences under 'proved', with error bounds that include rounding. It relies on "
                       "hscheck itself, its compiler and IEEE arithmetic, not on hsolve. It says nothing about "
                       "eigenvectors, nor whether the matrices describe the physical problem." if good else "Nothing."),
            "target_checked": target if good else None, "results": results, "seconds": round(total, 2),
            **({} if good else {"next": ["If the reason is the size of an error, repeat with the larger tol it names; the "
                                         "proof is then as good as that error.",
                                         "hscheck proves nothing for a B that is not positive definite."]}),
        }


_EVENT_WORDS = {"ordering": "ordering", "analysis": "analysis", "factorization": "factorizing", "count": "counting",
                "certificate": "checking completeness", "krylov_schur": "iterating", "lanczos": "iterating",
                "slice": "solving a slice", "rescue": "correcting residuals", "start": "reading the matrices",
                "loaded": "reading the matrices"}


def _last_event(path: Path) -> str:
    """The solver's last logged step, for progress messages."""
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - 4096))
            lines = f.read().split(b"\n")
        for line in reversed(lines):
            try:
                name = json.loads(line).get("event")
            except (ValueError, AttributeError):
                continue
            if isinstance(name, str):
                return _EVENT_WORDS.get(name, name)
    except OSError:
        pass
    return "running"
