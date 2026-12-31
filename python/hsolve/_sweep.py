# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Parameter sweeps (docs/SWEEP.md): hsolve.Sweep solves one point after another with the analysis
and the vectors of the last one, hsolve.sweep spreads a whole sweep over processes, and
hsolve.follow_modes says which eigenvector of a point continues which one of the point before.

Whether a result is right and complete is decided by hsolve.solve's checks alone, point by point
(report["success"]); nothing here changes or adds to that.
"""
from __future__ import annotations

import inspect
import io
import json
import os
import pickle
import queue
import signal
import subprocess
import sys
import threading
import traceback
import warnings
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from multiprocessing import Pipe
from typing import Any

import numpy as np

from . import (_STORAGES, HsolveError, HsolveWarning, InvalidInputError, OutOfMemoryBudgetError, SolveResult,
               _hsolve, _integer, _matrix_arg, _merge_config, _read_config, _result, _solve, solve)

_OPTIONS = tuple(name for name, p in inspect.signature(solve).parameters.items()
                 if p.kind is inspect.Parameter.KEYWORD_ONLY)

# ------------------------------------------------------------------------------ one after another


def _check_options(options: dict, extra: str = "") -> None:
    for name in options:
        if name not in _OPTIONS:
            raise TypeError(f"unknown option {name!r}; the options are {extra}those of hsolve.solve: "
                            f"{', '.join(_OPTIONS)}")


class Sweep:
    """Solves a sequence of problems whose matrices have the same pattern.

        s = hsolve.Sweep(sigma=36.0, k=10, threads=4)
        for p in parameters:
            result = s.solve(*matrices(p))          # as hsolve.solve(A, B, sigma=36.0, k=10, threads=4)

    Every point is a complete solve with its own certificate; only the symbolic analysis and the
    start vectors come from the points before. result.report["sweep"] says what was reused, and why
    not: another pattern, size, type of problem or thread count needs a new analysis, and a point
    that failed with what it reused is solved again in full. An object uses its analysis from one
    thread at a time.
    """

    def __init__(self, **options: Any):
        _check_options(options)
        self._options = options
        self._state = _hsolve.Sweep()

    def solve(self, A: Any, B: Any = None, **options: Any) -> SolveResult:
        """hsolve.solve(A, B, ...) for the next point; options override those of the object."""
        _check_options(options)
        return _solve(self._state.solve, A, B, **{**self._options, **options})

    def reset(self) -> None:
        """Forgets the points before and frees their memory."""
        self._state.reset()


# --------------------------------------------------------------------------------- following modes

NEW, SAME, EXCHANGED = 0, 1, 2
_SAME_SHARE = 0.8       # one group of the new point holds this much of the old one: linked
_EXCHANGED_SHARE = 0.9  # a few groups together hold this much: they exchange
_EXCHANGED_GROUPS = 4
_EQUAL = 1e-7           # eigenvalues this close (relative) form a group: their vectors are not unique


@dataclass(eq=False)
class Link:
    """How the modes of a point continue those of the point before (hsolve.follow_modes).

    previous  for every eigenvector of the point the index of the one it continues, or -1.
    status    for every eigenvector:
                hsolve.SAME (1)       at least 0.8 of the old field lies in this mode (or in the group
                                      of equal eigenvalues it belongs to): the same field pattern;
                hsolve.EXCHANGED (2)  the old field is spread over a few modes that together hold 0.9
                                      of it. Which of them continues which cannot be decided;
                                      `previous` pairs them by their order;
                hsolve.NEW (0)        no mode of the point before: it entered the window, or the step
                                      is too large to tell.
    share     the part of the old field that the mode (its group, the modes that exchange) holds.
    left      indices of modes of the point before that have no successor: they left the window, or
              the step is too large to tell.
    """

    previous: np.ndarray
    status: np.ndarray
    share: np.ndarray
    left: np.ndarray


def _groups(values: np.ndarray) -> list[np.ndarray]:
    """Index sets of equal eigenvalues, ascending."""
    order = np.argsort(values, kind="stable")
    groups: list[list[int]] = []
    for i in order:
        last = values[groups[-1][-1]] if groups else None
        if last is not None and values[i] - last <= _EQUAL * max(abs(values[i]), abs(last)):
            groups[-1].append(int(i))
        else:
            groups.append([int(i)])
    return [np.array(g) for g in groups]


def _link(old_values: np.ndarray, new_values: np.ndarray, shares: np.ndarray) -> Link:
    """shares[i, j]: part of old vector i in new vector j."""
    n_new = new_values.size
    link = Link(np.full(n_new, -1), np.full(n_new, NEW, dtype=np.int8), np.zeros(n_new), np.array([], dtype=int))
    old_groups, new_groups = _groups(old_values), _groups(new_values)
    # Each old group goes to the new groups that hold it; old groups with a common one belong together.
    sets: list[tuple[set, set, int, float]] = []  # old groups, new groups, status, share
    for g, old in enumerate(old_groups):
        held = np.array([shares[np.ix_(old, new)].sum() / old.size for new in new_groups])
        order = np.argsort(-held)
        if held.size and held[order[0]] >= _SAME_SHARE:
            goes, status, share = {int(order[0])}, SAME, float(held[order[0]])
        else:
            total = np.cumsum(held[order])
            m = int(np.searchsorted(total, _EXCHANGED_SHARE)) + 1
            if m > min(total.size, _EXCHANGED_GROUPS):
                continue
            goes, status, share = {int(h) for h in order[:m]}, EXCHANGED, float(total[m - 1])
        together = {g}
        for other in [s for s in sets if s[1] & goes]:
            sets.remove(other)
            together |= other[0]
            goes |= other[1]
            status, share = max(status, other[2]), min(share, other[3])
        sets.append((together, goes, status, share))
    followed = np.zeros(old_values.size, dtype=bool)
    for olds, news, status, share in sets:
        old = np.concatenate([old_groups[g] for g in sorted(olds)])
        new = np.concatenate([new_groups[h] for h in sorted(news)])
        for i, j in zip(old, new):  # both ascending
            link.previous[j], link.status[j], link.share[j] = i, status, share
            followed[i] = True
    link.left = np.flatnonzero(~followed)
    return link


def _shares(old: np.ndarray, new: np.ndarray, b_arg: tuple | None, storage: str) -> np.ndarray:
    """|x_i^H B y_j|^2 for the old vectors x_i, normalised in the B of the new point, and the
    B-orthonormal new vectors y_j."""
    product = old if b_arg is None else _hsolve.multiply(b_arg, old, storage)
    norms = np.einsum("ij,ij->j", old.conj(), product).real
    return np.abs(product.conj().T @ new) ** 2 / norms[:, None]


def follow_modes(old: SolveResult, new: SolveResult, B: Any = None, *, storage: str = "auto") -> Link:
    """Which mode of `new` continues which one of `old`, by the overlaps of their eigenvectors in the
    inner product of B, the matrix of `new` (None: standard problem). Positive definite B only.

    A link says that the field pattern is the same, not that both lie on one branch of the curve
    lambda(p): where two branches come close without touching, their fields exchange, and a step
    across that place links the other branch. Only a finer step shows it.
    """
    for r in (old, new):
        if r.report.get("problem") not in ("standard", "generalized_definite"):
            raise InvalidInputError("follow_modes needs a standard problem or a positive definite B")
        if r.eigenvectors.shape[1] != r.eigenvalues.size:
            raise InvalidInputError("follow_modes needs the eigenvectors of both results (vectors=False?)")
    if old.eigenvectors.shape[0] != new.eigenvectors.shape[0]:
        raise InvalidInputError("follow_modes: the two results have vectors of different length")
    b_arg = None if B is None else _matrix_arg(B, "B")
    return _link(old.eigenvalues, new.eigenvalues, _shares(old.eigenvectors, new.eigenvectors, b_arg, storage))


# ----------------------------------------------------------------------------------------- results


@dataclass(repr=False, eq=False)
class SweepPoint:
    """One point of hsolve.sweep: its parameter and either the result of the solve (which may still
    have success False, as from hsolve.solve) or the error that ended it."""

    parameter: Any
    result: SolveResult | None = None
    error: Exception | None = None
    link: Link | None = None  #: with track=True: to the point before, if both have a result
    _values: np.ndarray | None = field(default=None, repr=False)  # as solved: `link` counts in this order

    @property
    def success(self) -> bool:
        return self.result is not None and self.result.success

    @property
    def eigenvalues(self) -> np.ndarray:
        """Ascending; empty if the point failed."""
        return np.sort(self.result.eigenvalues) if self.result is not None else np.empty(0)

    def __repr__(self) -> str:
        what = f"error={self.error!r}" if self.result is None else f"success={self.success}"
        return f"SweepPoint(parameter={self.parameter!r}, {what})"


@dataclass(eq=False)
class Bands:
    """The bands of a sweep with track=True as arrays (points x bands); a band is a mode followed
    from point to point.

    parameters  list of the points' parameters
    values      eigenvalues, NaN where the band is not in the window
    status      how the band came from the point before: hsolve.SAME, EXCHANGED, NEW (it starts
                here); -1 where it is not in the window
    index       position in the point's result.eigenvalues (and eigenvectors) as hsolve returned
                them, also if you have sorted them since; -1 outside
    """

    parameters: list
    values: np.ndarray
    status: np.ndarray
    index: np.ndarray


class SweepResult(Sequence):
    """The points of hsolve.sweep in the order of the parameters.

    points              list of SweepPoint; the object itself can be indexed and iterated as well
    success             True if every point has a result with success True
    failed              indices of the other points
    eigenvalues         (points, m) array, each row ascending, NaN where a point has fewer
    processes, threads  how the sweep was run
    """

    def __init__(self, points: list[SweepPoint], processes: int, threads: int):
        self.points = points
        self.processes = processes
        self.threads = threads

    def __len__(self) -> int:
        return len(self.points)

    def __getitem__(self, i):
        return self.points[i]

    @property
    def parameters(self) -> list:
        return [p.parameter for p in self.points]

    @property
    def success(self) -> bool:
        return all(p.success for p in self.points)

    @property
    def failed(self) -> list[int]:
        return [i for i, p in enumerate(self.points) if not p.success]

    @property
    def eigenvalues(self) -> np.ndarray:
        rows = [p.eigenvalues for p in self.points]
        out = np.full((len(rows), max((r.size for r in rows), default=0)), np.nan)
        for i, r in enumerate(rows):
            out[i, : r.size] = r
        return out

    def bands(self) -> Bands:
        """The followed modes as arrays; needs track=True."""
        if len(self.points) > 1 and all(p.link is None for p in self.points):
            raise InvalidInputError("bands() needs hsolve.sweep(..., track=True) and two neighbouring results "
                                    "of the same order")
        count, columns, current = 0, [], np.empty(0, dtype=int)  # current: band of each mode of the last point
        for p in self.points:
            if p.result is None:
                current = np.empty(0, dtype=int)
                columns.append((current, np.empty(0), np.empty(0, dtype=np.int8)))
                continue
            values = p._values
            previous = p.link.previous if p.link is not None else np.full(values.size, -1)
            status = p.link.status if p.link is not None else np.full(values.size, NEW, dtype=np.int8)
            bands = np.empty(values.size, dtype=int)
            for j in np.argsort(values, kind="stable"):
                if previous[j] >= 0:
                    bands[j] = current[previous[j]]
                else:
                    bands[j], count = count, count + 1
            current = bands
            columns.append((bands, values, status))
        shape = (len(self.points), count)
        out = Bands(self.parameters, np.full(shape, np.nan), np.full(shape, -1, dtype=np.int8),
                    np.full(shape, -1))
        for i, (bands, values, status) in enumerate(columns):
            out.values[i, bands] = values
            out.status[i, bands] = status
            out.index[i, bands] = np.arange(bands.size)
        return out

    def __repr__(self) -> str:
        return (f"SweepResult({len(self.points)} points, {len(self.failed)} of them without success, "
                f"processes={self.processes}, threads={self.threads})")


# ------------------------------------------------------------------------------- where points come from


def _problem(item: Any) -> tuple:
    """(A, B) from what a matrix function returned."""
    if isinstance(item, tuple):
        if len(item) != 2:
            raise InvalidInputError(f"the matrices of a point must be A or (A, B), got a tuple of {len(item)}")
        return item
    return item, None


class _Known:
    """Points that can be asked for in any order: every process gets a contiguous piece; one that is
    done takes the later half of the largest rest."""

    def __init__(self, count: int, get: Callable[[int], tuple]):
        self.count = count
        self.get = get  # index -> (parameter, function returning (A, B))
        self.rest: list[list[int]] = []

    def divide(self, parties: int) -> None:
        count = self.count
        self.rest = [list(range(count * p // parties, count * (p + 1) // parties)) for p in range(parties)]

    def next(self, who: int) -> int | None:
        if not self.rest[who]:
            longest = max(self.rest, key=len)
            half = len(longest) // 2 or len(longest)
            self.rest[who] = longest[len(longest) - half:]
            del longest[len(longest) - half:]
        return self.rest[who].pop(0) if self.rest[who] else None

    def put_back(self, who: int, index: int) -> None:
        self.rest[who].insert(0, index)

    def done(self, index: int) -> None:
        pass


class _Stream:
    """Points of a generator, which runs in the calling process: every process gets _CHUNK
    neighbouring points at a time, so that at most _CHUNK x processes points wait in memory. keep:
    makes a point safe before the generator goes on, which may write the next one into the same
    arrays; None: every point is solved before that."""

    _CHUNK = 4
    count = None

    def __init__(self, items: Iterable, keep: Callable | None):
        self.items = iter(items)
        self.keep = keep
        self.waiting: dict[int, tuple] = {}  # read and not yet solved
        self.read = 0          # points taken from the generator
        self.end = False
        self.given = 0         # points handed out in chunks
        self.rest: dict[int, list[int]] = {}

    def divide(self, parties: int) -> None:
        pass

    def get(self, index: int) -> tuple:
        if not self._read_to(index):
            raise IndexError(index)
        return self.waiting[index]

    def _read_to(self, index: int) -> bool:
        while self.read <= index and not self.end:
            try:
                item = next(self.items)
            except StopIteration:
                self.end = True
                break
            parameter, problem = _triple(item)
            point = _own(parameter), problem
            self.waiting[self.read] = self.keep(self.read, *point) if self.keep else point
            self.read += 1
        return index in self.waiting

    def next(self, who: int) -> int | None:
        if not self.rest.get(who):
            self.rest[who] = list(range(self.given, self.given + self._CHUNK))
            self.given += self._CHUNK
        index = self.rest[who][0]
        if not self._read_to(index):
            self.rest[who] = []
            return None
        return self.rest[who].pop(0)

    def put_back(self, who: int, index: int) -> None:
        self.rest.setdefault(who, []).insert(0, index)

    def done(self, index: int) -> None:
        self.waiting.pop(index, None)


def _own(parameter: Any) -> Any:
    """The parameter as it is now: the generator may write the next one into the same array or list."""
    if isinstance(parameter, np.ndarray):
        return parameter.copy()
    if type(parameter) in (list, tuple):
        return type(parameter)(map(_own, parameter))
    if type(parameter) is dict:
        return {key: _own(value) for key, value in parameter.items()}
    return parameter


def _triple(item: Any) -> tuple:
    """(parameter, function returning (A, B)) of a point given with its matrices."""
    if not isinstance(item, (tuple, list)) or len(item) not in (2, 3):
        raise InvalidInputError("a point must be (parameter, A) or (parameter, A, B); "
                                "or give the function of the matrices: hsolve.sweep(parameters, function)")
    problem = (item[1], item[2] if len(item) == 3 else None)
    return item[0], lambda: problem


# ------------------------------------------------------------------------------- one point, anywhere


class _Sent(tuple):
    """A matrix argument that _matrix_arg has made already, in the caller's process."""


def _argument(m: Any, name: str) -> tuple:
    return tuple(m) if isinstance(m, _Sent) else _matrix_arg(m, name)


def _sent(problem: tuple) -> tuple:
    """(A, B) as plain arrays: another process need not know the matrix class."""
    A, B = problem
    return _Sent(_argument(A, "A")), None if B is None else _Sent(_argument(B, "B"))


def _now(function: Callable[[], Any]) -> Callable[[], Any]:
    """Calls the function now; what is returned gives its value, or raises its error, at any time."""
    try:
        value = function()
    except Exception as e:  # noqa: BLE001 - belongs to the point
        error = e

        def fail() -> None:
            raise error

        return fail
    return lambda: value


class _Solver:
    """The points of one process, one after another."""

    def __init__(self, storage: str, verbose: int, track: bool):
        self.storage, self.verbose, self.track = storage, verbose, track
        self.state = _hsolve.Sweep()
        self.last: tuple | None = None  # index and vectors of the last point, for the overlaps

    def solve(self, index: int, problem: Callable[[], tuple], config_json: str) -> tuple:
        """("ok", arrays and reports, shares or None, B or None) or ("error", exception). The shares
        with the point before are there if this process solved it; otherwise B is, for the caller."""
        last, self.last = self.last, None
        try:
            A, B = problem()
            a_arg = _argument(A, "A")
            b_arg = None if B is None else _argument(B, "B")
            out = self.state.solve(a_arg, b_arg, config_json, self.verbose, self.storage)
        except HsolveError as e:
            return "error", e.with_traceback(None)  # whose frames would keep the matrices
        except Exception as e:  # noqa: BLE001 - whatever ends a point belongs to the point
            if hasattr(e, "add_note"):
                e.add_note(traceback.format_exc())  # not lost on the way to another process
            return "error", e.with_traceback(None)
        shares = None
        if self.track:
            self.last = (index, out[1])
            if last is not None and last[0] == index - 1 and last[1].shape[0] == out[1].shape[0]:
                shares = _shares(last[1], out[1], b_arg, self.storage)
        return "ok", out, shares, b_arg if self.track and shares is None and index > 0 else None


# -------------------------------------------------------------------------------- worker processes

# The worker looks for modules where the caller does, in the same order (another module of the same
# name would give other matrices); hsolve itself is the caller's, wherever that came from.
_START = ("import sys; sys.path[:] = [p for p in sys.path if p]; import importlib.util, json, os, signal; "
          "signal.signal(signal.SIGINT, signal.SIG_IGN); a = json.loads(sys.argv[1]); "
          "a['cpus'] and os.sched_setaffinity(0, a['cpus']); sys.path[:] = a['path']; "
          "s = importlib.util.spec_from_file_location('hsolve', a['file'], submodule_search_locations=a['parts']); "
          "m = sys.modules['hsolve'] = importlib.util.module_from_spec(s); s.loader.exec_module(m); "
          "from hsolve._sweep import _worker; _worker(a['fd'])")


def _file_of(module: str) -> str | None:
    path = getattr(sys.modules.get(module), "__file__", None)
    return None if path is None else os.path.realpath(path)


class _Reader(pickle.Unpickler):
    """Reads in a worker what the caller has pickled; modules: the files of the modules it needed."""

    def __init__(self, data: bytes):
        super().__init__(io.BytesIO(data))
        self.modules: dict[str, str | None] = {}

    def find_class(self, module: str, name: str) -> Any:
        if module == "__main__":  # the caller's script or notebook, not that of this process
            raise pickle.UnpicklingError(f"{name} is defined in the script itself")
        found = super().find_class(module, name)
        self.modules[module] = _file_of(module)
        return found


def _seen(problem: Callable[[], tuple]) -> tuple | str:
    """What a process gets for a point, for _same: the matrices, or the class of the error."""
    try:
        return _sent(problem())
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__module__}.{type(e).__qualname__}"


def _same(x: tuple | str, y: tuple | str) -> bool:
    """Whether two processes got the same matrices, up to rounding: with another number of threads
    the function may add in another order."""
    if isinstance(x, str) or isinstance(y, str):
        return x == y
    for p, q in zip(x, y):
        if p is None or q is None or len(p) != len(q):
            if p is not q:
                return False
            continue
        for u, v in zip(p, q):
            if not isinstance(u, np.ndarray) or not isinstance(v, np.ndarray):
                if type(u) is not type(v) or u != v:
                    return False
            elif u.shape != v.shape:
                return False
            elif not np.array_equal(u, v, equal_nan=u.dtype.kind in "fc" and v.dtype.kind in "fc"):
                with np.errstate(all="ignore"):
                    size = np.abs(u)
                    if u.dtype.kind not in "fc" or not (np.abs(u - v) <= 1e-12 * size + 1e-15 * size.max()).all():
                        return False
    return True


def _sendable(error: Exception) -> Exception:
    """The error, or one that says the same if pickle cannot write it or not read it again: a class
    whose __init__ takes other arguments than it passes on."""
    try:
        again = pickle.loads(pickle.dumps(error))
        if type(again) is type(error) and str(again) == str(error):
            return error
    except Exception:  # noqa: BLE001 - whatever its class does
        pass
    plain = RuntimeError(f"{type(error).__name__}: {error}")
    for note in getattr(error, "__notes__", ()):
        plain.add_note(note)
    return plain


def _worker(fd: int) -> None:
    """Main program of a worker: solves what the caller sends until it says stop or is gone. Ctrl-C
    is the caller's business (it stops the workers), so SIGINT is ignored."""
    from multiprocessing.connection import Connection

    connection = Connection(fd)
    inbox: queue.SimpleQueue = queue.SimpleQueue()

    def read() -> None:
        try:
            while True:
                inbox.put(connection.recv_bytes())
        except (EOFError, OSError):
            os._exit(1)  # the caller has ended, perhaps in the middle of a solve of ours

    def answer_with(index: int, answer: tuple, seen: tuple | str | None) -> None:
        # The index by itself: an answer that cannot be read is still that of its point.
        data = pickle.dumps((answer, seen), protocol=5)
        connection.send_bytes(pickle.dumps(index))
        connection.send_bytes(data)

    threading.Thread(target=read, daemon=True).start()
    setup = pickle.loads(inbox.get())
    function, modules = None, {}
    if setup["function"]:
        try:
            reader = _Reader(setup["function"])
            function, modules = reader.load(), reader.modules
        except Exception:  # noqa: BLE001 - defined in the caller's script or notebook: evaluated there
            pass
    connection.send_bytes(pickle.dumps(("ready", function is not None, modules)))
    solver = _Solver(setup["storage"], setup["verbose"], setup["track"])
    while (message := inbox.get()) != b"stop":
        index, config_json, own, show, payload = pickle.loads(message)
        del message
        if own:
            try:
                payload = _Reader(payload).load()
            except Exception:  # noqa: BLE001 - of a class that is not known here
                answer_with(index, ("unread",), None)
                continue
        problem = (lambda: _problem(function(payload))) if own else (lambda: payload)
        seen = None
        if show:
            problem = _now(problem)
            seen = _seen(problem)
        answer = solver.solve(index, problem, config_json)
        del payload, problem
        answer_with(index, ("error", _sendable(answer[1])) if answer[0] == "error" else answer, seen)
        del answer, seen
    for stream in (sys.stdout, sys.stderr):  # what the caller's function printed; _exit does not write it
        try:
            stream.flush()
        except (AttributeError, OSError, ValueError):
            pass
    os._exit(0)


def _blas_hook() -> str | None:
    """libhsolve_blashook.so of the same build (docs/BLAS.md section 4.2), which the hsolve program
    has linked in and Python does not."""
    here = os.path.dirname(os.path.abspath(_hsolve.__file__))
    for path in (here, os.path.join(here, "..", "..")):
        hook = os.path.normpath(os.path.join(path, "libhsolve_blashook.so"))
        if os.path.isfile(hook):
            return hook
    return None


class _Process:
    """A worker as the caller sees it."""

    def __init__(self, number: int, cpus: list[int], threads: int, setup: bytes, events: queue.SimpleQueue):
        self.number, self.ready, self.evaluates = number, False, False
        self.pending: list[int] = []  # points sent and not answered; the first one is being solved
        env = dict(os.environ)
        for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            env[name] = str(threads)
        hook = _blas_hook()
        if hook and hook not in env.get("LD_PRELOAD", ""):
            env["LD_PRELOAD"] = ":".join(p for p in (env.get("LD_PRELOAD", ""), hook) if p)
        self.connection, theirs = Pipe()
        package, path = sys.modules[__package__], [p for p in sys.path if isinstance(p, str)]
        arguments = json.dumps({"fd": theirs.fileno(), "cpus": cpus, "path": path,
                                "file": os.path.abspath(package.__file__), "parts": list(package.__path__)})
        self.process = subprocess.Popen([sys.executable, "-c", _START, arguments], env=env,
                                        stdin=subprocess.DEVNULL, pass_fds=[theirs.fileno()])
        theirs.close()
        self.reader = threading.Thread(target=self._read, args=(events,), daemon=True)
        self.reader.start()
        self.send(setup)

    def _read(self, events: queue.SimpleQueue) -> None:
        try:
            while True:
                head = pickle.loads(self.connection.recv_bytes())
                if isinstance(head, int):  # the answer of this point follows
                    data = self.connection.recv_bytes()
                    try:
                        head = head, *pickle.loads(data)
                    except Exception as e:  # noqa: BLE001 - an error of a class that is not known here
                        head = head, ("error", HsolveError("the worker's answer for this point cannot be read: "
                                                           f"{type(e).__name__}: {e}", code="worker")), None
                    del data
                events.put((self, head))
        except (EOFError, OSError):
            events.put((self, None))
        except BaseException as e:  # noqa: BLE001 - whatever ends this thread: the caller must know
            events.put((self, e))

    def send(self, message: bytes) -> None:
        try:
            self.connection.send_bytes(message)
        except OSError:
            pass  # it has ended; its reader tells

    def stop(self, now: bool) -> None:
        if now:
            self.process.kill()
        else:
            self.send(b"stop")
            try:
                self.process.wait(10)
            except subprocess.TimeoutExpired:
                self.process.kill()
        self.process.wait()
        self.reader.join(10)
        self.connection.close()


# ------------------------------------------------------------------------- how many processes, threads


def _cores() -> list[int]:
    """One CPU of every core this process may use, neighbours side by side."""
    cores: dict[tuple, int] = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        where = f"/sys/devices/system/cpu/cpu{cpu}/topology/"
        try:
            with open(where + "physical_package_id") as f, open(where + "thread_siblings_list") as g:
                key = (int(f.read()), g.read().strip())
        except (OSError, ValueError):
            key = (0, str(cpu))
        cores.setdefault(key, cpu)
    return [cpu for _, cpu in sorted(((package, cpu) for (package, _), cpu in cores.items()))]


# "auto": at most this many processes per 16 cores while the factors of one take up to so many MB.
# They share the cache and the memory bandwidth (docs/SWEEP.md section 4 has the measurements).
_PROCESSES_FOR_MB = ((10.0, 16), (60.0, 8), (250.0, 4), (float("inf"), 2))
# Memory of one process besides its factors, per factor MB (matrices, analysis, basis) and fixed.
_PROCESS_MB = (1.6, 250.0)


def _choose(cores: int, points: int | None, estimate: dict | None, budget_mb: float, processes: int | None,
            threads: int | None) -> tuple[int, int]:
    """processes and threads where they are "auto" (None); a number that is given stays."""
    if processes is None:
        factor_mb = estimate["factor_mb"] if estimate else 0.0
        most = next(p for limit, p in _PROCESSES_FOR_MB if factor_mb <= limit) * -(-cores // 16)
        processes = cores // (threads or -(-cores // most))
        if estimate:
            processes = min(processes, int(budget_mb / (_PROCESS_MB[0] * factor_mb + _PROCESS_MB[1])))
        processes = max(1, processes if points is None else min(processes, points))
    return processes, threads or max(1, cores // processes)


# ------------------------------------------------------------------------------------------- sweep


@dataclass
class _Job:
    config: dict
    options: dict
    sigma: Callable | float | None
    export: str | None
    storage: str
    verbose: int
    track: bool
    vectors: bool
    callback: Callable | None
    points: dict = field(default_factory=dict)  # index -> SweepPoint
    vectors_of: dict = field(default_factory=dict)  # index -> vectors, for the overlaps
    b_of: dict = field(default_factory=dict)  # index -> B argument whose link is still to be made
    shift_of: dict = field(default_factory=dict)  # index -> sigma(parameter) as keep() found it

    def shift(self, parameter: Any) -> Any:
        if not callable(self.sigma):
            return self.sigma
        value = self.sigma(parameter)
        if value is None:  # which would mean the default, 0
            raise InvalidInputError("sigma(parameter) returned None")
        return value

    def keep(self, index: int, parameter: Any, problem: Callable) -> tuple:
        """The point as it is now: with copies of its matrices, and its shift."""
        def copies() -> tuple:
            return tuple(m if m is None else _Sent(x.copy(order="K") if isinstance(x, np.ndarray) else x for x in m)
                         for m in _sent(problem()))

        self.shift_of[index] = _now(lambda: self.shift(parameter))
        return parameter, _now(copies)

    def config_json(self, index: int, parameter: Any) -> str:
        sigma = self.shift_of[index]() if index in self.shift_of else self.shift(parameter)
        export = None if self.export is None else os.path.join(self.export, f"{index:04d}")
        return _merge_config(self.config, sigma, *(self.options[n] for n in ("k", "mode", "lower", "upper", "tol",
                                                                             "threads")), export)

    def finish(self, index: int, parameter: Any, answer: tuple) -> None:
        """Takes in the answer of a point and links it to its neighbours that are there."""
        point = self.points[index] = SweepPoint(parameter)
        if answer[0] == "error":
            point.error = answer[1]
        else:
            _, out, shares, b_arg = answer
            point.result = _result(out)
            # The user may sort or change the arrays of a result: the links and bands() use their own.
            point._values = point.result.eigenvalues.copy()
            if self.track and point.result.report.get("problem") != "generalized_indefinite":
                self.vectors_of[index] = point.result.eigenvectors
                if shares is None:
                    self.b_of[index] = b_arg
                elif index - 1 in self.vectors_of:
                    self._link(index, shares)
        for i in (index, index + 1):
            if i in self.b_of and (i == 0 or i - 1 in self.points):
                b_arg = self.b_of.pop(i)
                if i - 1 in self.vectors_of and self.vectors_of[i - 1].shape[0] == self.vectors_of[i].shape[0]:
                    self._link(i, _shares(self.vectors_of[i - 1], self.vectors_of[i], b_arg, self.storage))
        for i in (index - 1, index, index + 1):  # vectors that no link needs any more
            if (i == 0 or i - 1 in self.points) and i + 1 in self.points:
                self.vectors_of.pop(i, None)
        if self.callback is not None:
            if self.track and point.result is not None:  # the next link needs the original
                point.result.eigenvectors = point.result.eigenvectors.copy(order="K")
            self.callback(point)
        if not self.vectors and point.result is not None:
            v = point.result.eigenvectors
            point.result.eigenvectors = np.empty((v.shape[0], 0), dtype=v.dtype)

    def _link(self, index: int, shares: np.ndarray) -> None:
        self.points[index].link = _link(self.points[index - 1]._values, self.points[index]._values, shares)


def _run_here(job: _Job, source: Any) -> None:
    solver = _Solver(job.storage, job.verbose, job.track)
    while (index := source.next(0)) is not None:
        parameter, problem = source.get(index)
        try:
            config_json = job.config_json(index, parameter)
        except Exception as e:  # noqa: BLE001 - sigma(parameter)
            answer = ("error", e.with_traceback(None))
        else:
            answer = solver.solve(index, problem, config_json)
        source.done(index)
        job.finish(index, parameter, answer)


def _run_processes(job: _Job, source: Any, processes: int, threads: int, cpus: list[int], function: Any) -> bool:
    """Two points are with every worker, so that the next one is there when it finishes.

    The workers evaluate `function` themselves if they can. A fresh interpreter may get other matrices
    from it than this process, above all where the caller has set a global of its module. So the first
    point that the first worker answers is evaluated here too, and until its matrices are found to be
    the same no point is finished. False if they are not, or if the workers cannot read a parameter:
    nothing has been done then, and the caller evaluates the function here."""
    sent = None
    try:
        if function is not None:
            pickle.dumps(source.get(0)[0])
            sent = pickle.dumps(function)
    except Exception:  # noqa: BLE001 - a lambda or a closure, or such a parameter: evaluated here
        pass
    setup = pickle.dumps({"function": sent, "storage": job.storage, "verbose": job.verbose, "track": job.track})
    events: queue.SimpleQueue = queue.SimpleQueue()
    parameters: dict[int, Any] = {}
    compared = sent is None
    waiting: list[tuple[int, tuple]] = []  # answers, until the matrices have been compared
    theirs: set[int] = set()  # points whose matrices a worker makes
    here: set[int] = set()  # points whose parameter the workers cannot read
    complete = False
    where = getattr(function, "__name__", "") or type(function).__name__

    def start(number: int) -> _Process:
        own = cpus[number * threads:(number + 1) * threads] if len(cpus) >= processes * threads else []
        return _Process(number, own, threads, setup, events)

    def take(index: int, answer: tuple) -> None:
        source.done(index)
        waiting.append((index, answer))
        if compared:
            finish()

    def finish() -> None:
        while waiting:
            index, answer = waiting.pop(0)
            job.finish(index, parameters.pop(index), answer)

    def give(w: _Process) -> bool:
        while (index := source.next(w.number)) is not None:
            parameter, problem = source.get(index)
            try:
                config_json = job.config_json(index, parameter)
                message = None
                if w.evaluates and index not in here:
                    try:
                        message = pickle.dumps((index, config_json, True, w.number == 0 and not compared,
                                                pickle.dumps(parameter)))
                        theirs.add(index)
                    except Exception:  # noqa: BLE001 - a parameter that cannot be sent
                        pass
                if message is None:
                    message = pickle.dumps((index, config_json, False, False, _sent(problem())), protocol=5)
                    theirs.discard(index)
            except Exception as e:  # noqa: BLE001 - the point's own: sigma(parameter), its matrices
                parameters[index] = parameter
                take(index, ("error", e.with_traceback(None)))
                continue
            parameters[index] = parameter
            w.pending.append(index)
            w.send(message)
            return True
        return False

    workers: list[_Process] = []
    try:
        for p in range(processes):  # one by one: those that run are ended if a later one cannot start
            workers.append(start(p))
        while True:
            for depth in (1, 2):
                for w in workers:
                    if w.ready and len(w.pending) < depth:
                        give(w)
            if all(w.ready and not w.pending for w in workers):
                unsure = [i for i, answer in waiting if answer[0] == "ok" and i in theirs]
                if compared or not unsure:
                    break
                # Every point of the first worker failed: it solves one of the others again, the last one, for
                # which no later point waits to be compared.
                waiting = [x for x in waiting if x[0] != unsure[-1]]
                source.put_back(0, unsure[-1])
                continue
            w, answer = events.get()
            if isinstance(answer, BaseException):
                raise answer
            if answer is None:  # it has ended
                w.process.wait()
                code = w.process.returncode
                how = f"signal {-code}" if code < 0 else f"exit status {code}"
                if not w.ready:
                    raise HsolveError(f"a worker process could not start ({how}); its message is on stderr")
                w.stop(now=True)
                for index in w.pending[:0:-1]:
                    source.put_back(w.number, index)
                if w.pending:
                    memory = "; out of memory?" if code == -signal.SIGKILL else ""
                    take(w.pending[0], ("error", HsolveError(
                        f"the worker process of this point ended ({how}){memory}", code="worker")))
                workers[w.number] = start(w.number)
            elif answer[0] == "ready":
                w.ready, w.evaluates = True, answer[1]
                others = [(m, f) for m, f in answer[2].items() if m in sys.modules and f != _file_of(m)]
                if others:  # a changed sys.path, or a file that was replaced
                    w.evaluates = False
                    if not compared:
                        warnings.warn(f"hsolve: a worker process finds the module {others[0][0]} of {where} in "
                                      f"{others[0][1]}, this process has it from {_file_of(others[0][0])}: the "
                                      "matrices are made in this process", HsolveWarning, stacklevel=3)
                if not w.evaluates and not compared:
                    if theirs:
                        return False
                    compared = True  # the workers are alike: none evaluates it
                    finish()
            else:
                index, answer, seen = answer
                w.pending.remove(index)
                if answer[0] == "unread":
                    if not compared:
                        return False
                    here.add(index)
                    source.put_back(w.number, index)
                    continue
                if seen is not None and not compared:
                    if not _same(_seen(source.get(index)[1]), seen):
                        warnings.warn(f"hsolve: {where} gives other matrices in a worker process than in this one "
                                      f"(point {index}): a global of its module that was set after the import? The "
                                      "matrices are made in this process (docs/SWEEP.md section 4)", HsolveWarning,
                                      stacklevel=3)
                        return False
                    compared = not isinstance(seen, str)  # both failed alike: the next point tells
                take(index, answer)
        finish()
        complete = True
    finally:
        for w in workers:
            w.stop(now=not complete)
    return True


def _count(value: Any, name: str) -> int | None:
    """A positive number, or None for "auto"."""
    if isinstance(value, str):
        if value == "auto":
            return None
    elif (number := _integer(value, name)) >= 1:
        return number
    raise InvalidInputError(f"{name} = {value!r} must be a number >= 1 or 'auto'")


def sweep(points: Iterable, matrices: Callable | None = None, *, processes: int | str = 1,
          threads: int | str = 0, cores: int | None = None, track: bool = False, vectors: bool = True,
          callback: Callable[[SweepPoint], Any] | None = None, **options: Any) -> SweepResult:
    """Solves one eigenvalue problem per parameter: a band diagram, a scan over a length.

        r = hsolve.sweep(np.linspace(0, np.pi, 41), matrices, sigma=36.0, k=10, processes="auto")
        r.eigenvalues                    # (41, 10), ascending in each row
        r[3].result, r[3].error          # hsolve.SolveResult of a point, or what ended it

    points     with `matrices`: the parameters; matrices(parameter) returns A or (A, B).
               Without: a sequence or generator of (parameter, A) or (parameter, A, B).
               Neighbours should be close: a point starts from the vectors of the one before.
    processes  how many points are solved side by side, each process with `threads` threads and a
               contiguous piece of the sweep, on neighbouring cores. 1 (default): in this process.
               "auto": 2 to 16 per 16 cores, by the size of the first point's factors (docs/SWEEP.md
               section 4).
    threads    per process. 0 (default): as hsolve.solve with one process, else cores / processes;
               "auto" as above.
    cores      use at most this many cores (default: all this process may run on); a number of
               threads that is given stays.
    track      follow the modes from point to point (SweepPoint.link, SweepResult.bands).
    vectors    False: the results keep no eigenvectors (they are there while `callback` runs).
    callback   called with every finished SweepPoint, in the order in which they finish.
    options    those of hsolve.solve. sigma may be a function of the parameter. export_certificate:
               the directory gets one numbered directory per point.

    Returns a SweepResult with one SweepPoint per parameter, in order, also for points that failed;
    one HsolveWarning says how many did. Every point is checked and certified as by hsolve.solve.
    A changed pattern, size or type only costs a new analysis (result.report["sweep"]).

    The worker processes are fresh interpreters: no `if __name__ == "__main__"` is needed. `matrices`
    runs in them if they can import it from its module; a function defined in the script itself, a
    lambda or a generator runs in this process, one point at a time. The memory budget is divided
    among the processes. A worker that dies costs its current point only. Ctrl-C stops them all.

    What this process has changed at run time does NOT exist in the workers: a global of a module that
    you have set, a patched function. Everything the matrices depend on must be in the parameter or in
    the function (functools.partial(matrices, eps=2.0)). The first point is evaluated in both places,
    and if the matrices differ, all are made in this process, with a warning; a global that matters
    only at later points is not noticed.
    """
    _check_options(options, "processes, threads, cores, track, vectors, callback and ")
    given = {name: options.get(name, inspect.signature(solve).parameters[name].default) for name in _OPTIONS}
    if given["storage"] not in _STORAGES:
        raise InvalidInputError(f"storage = {given['storage']!r} is not one of {_STORAGES}")
    config = _read_config(given["config"])
    if threads == 0 and not isinstance(threads, bool):
        threads = config.get("threads", 0)
    n_threads = 0 if threads == 0 else _count(threads, "threads")
    n_processes = _count(processes, "processes")
    export = given["export_certificate"]
    if export is not None:
        export = os.fsdecode(export)
        os.makedirs(export, exist_ok=True)
    job = _Job(config, given, given["sigma"], export, given["storage"], _integer(given["verbose"], "verbose"),
               bool(track), bool(vectors), callback)
    checked = _Job(config, dict(given, threads=n_threads or 0), 0.0 if callable(given["sigma"]) else given["sigma"],
                   None, "auto", 0, False, True, None)
    normal = json.loads(_hsolve.parse_config(checked.config_json(0, None)))  # wrong values end here

    if matrices is not None:
        if not callable(matrices):
            raise TypeError("matrices must be a function of the parameter")
        parameters = list(points)
        source: Any = _Known(len(parameters), lambda i: (parameters[i], lambda: _problem(matrices(parameters[i]))))
    elif isinstance(points, Sequence):
        if isinstance(points, (list, tuple)):
            for item in points:
                _triple(item)
        source = _Known(len(points), lambda i: _triple(points[i]))
    elif isinstance(points, Iterable):
        source = _Stream(points, job.keep if n_processes != 1 else None)
    else:
        raise TypeError(f"points must be a sequence or a generator, got {type(points).__name__}")

    if cores is not None and (cores := _integer(cores, "cores")) < 1:
        raise InvalidInputError(f"cores = {cores} must be a number >= 1")
    if n_processes == 1:
        if cores is not None and not n_threads:
            n_threads = min(cores, len(_cores()), _hsolve.max_threads())
        given["threads"] = n_threads or 0
        source.divide(1)
        _run_here(job, source)
        n_threads = n_threads or 0
    else:
        cpus = _cores()
        if cores is not None:
            cpus = cpus[:cores]
        n_processes, n_threads, budget = _plan(source, given, normal, len(cpus), n_processes, n_threads or None,
                                               job.vectors)
        given["threads"] = n_threads
        config["memory_budget_gb"] = budget
        source.divide(n_processes)
        if n_processes * n_threads > len(cpus):
            warnings.warn(f"hsolve: {n_processes} processes of {n_threads} threads on {len(cpus)} cores: "
                          "not pinned", HsolveWarning, stacklevel=2)
        if not _run_processes(job, source, n_processes, n_threads, cpus, matrices):
            source.divide(n_processes)
            _run_processes(job, source, n_processes, n_threads, cpus, None)
    result = SweepResult([job.points[i] for i in sorted(job.points)], n_processes, n_threads)
    if result.failed:
        errors = [i for i in result.failed if result[i].error is not None]
        first = f"; point {errors[0]}: {result[errors[0]].error}" if errors else ""
        warnings.warn(f"hsolve: {len(result.failed)} of {len(result)} points have no complete result, {len(errors)} "
                      f"of them ended with an error (see SweepResult.failed){first}", HsolveWarning, stacklevel=2)
    return result


def _plan(source: Any, options: dict, config: dict, cores: int, processes: int | None, threads: int | None,
          keep_vectors: bool) -> tuple[int, int, float]:
    """Processes, threads and the memory budget of each process in GiB."""
    configured = config["memory_budget_gb"]
    budget = _hsolve.memory_budget(configured if isinstance(configured, (int, float)) else 0.0)
    budget -= _hsolve.rss_bytes() / 2**30
    if processes is None or threads is None:
        estimate = None
        if processes is None and (source._read_to(0) if source.count is None else source.count > 0):
            problem = source.get(0)[1]  # an error of the generator itself ends the sweep
            try:
                A, B = problem()
                estimate = _hsolve.estimate(_argument(A, "A"), None if B is None else _argument(B, "B"),
                                            json.dumps(config), options["storage"])
                if keep_vectors and source.count:
                    budget -= source.count * config["target"]["k"] * estimate["n"] * 16 / 2**30
            except Exception:  # noqa: BLE001 - what is wrong with the first point will be its own error
                pass
        processes, threads = _choose(cores, source.count, estimate, budget * 1024, processes, threads)
    if source.count is not None:
        processes = max(1, min(processes, source.count))
    if budget <= 0:
        raise OutOfMemoryBudgetError("this process alone exceeds the memory budget of the sweep")
    return processes, threads, budget / processes
