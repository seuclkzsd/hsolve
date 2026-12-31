# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""MCP server of hsolve: lets an AI agent inspect matrices, solve, and read results (docs/guide/agents.md).

    python -m hsolve.mcp_server --root DIR [--root DIR ...]     Model Context Protocol on stdin and stdout
    python -m hsolve.mcp_server call TOOL '{json}'              one tool call, the answer as JSON on stdout
    python -m hsolve.mcp_server tools                           the tools with their arguments

Protocol revisions: 2026-07-28 (every request names its revision) and, with the initialize handshake,
2025-11-25 and 2025-06-18. One JSON message per line; the log goes to stderr. Standard library only, so the
file also runs directly (python3 .../hsolve/mcp_server.py) under a Python that cannot load the extension.

Exit status of ``call``: 0 answer (which may say "not proved"), 1 the solve did not reach its target or a check
did not pass, 2 no result.
"""
from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import sys
import threading
import time
from typing import Any

if __package__:
    from .agent_tools import Call, Cancelled, ToolError, Toolbox, TOOLS, find_program
else:
    from agent_tools import Call, Cancelled, ToolError, Toolbox, TOOLS, find_program

MODERN = ("2026-07-28",)
HANDSHAKE = ("2025-11-25", "2025-06-18")
META = "io.modelcontextprotocol/"
PARSE_ERROR, INVALID_REQUEST, NO_METHOD, INVALID_PARAMS, INTERNAL = -32700, -32600, -32601, -32602, -32603
UNSUPPORTED_VERSION = -32022
MAX_LINE = 4 << 20       # bytes of one message; file names and options need far less
MAX_CALLS = 16           # tool calls at the same time, waiting ones included
CACHE_MS = 3_600_000     # the tools do not change while the server runs

INSTRUCTIONS = (
    "hsolve computes eigenvalues of large sparse Hermitian matrices from files and checks by counting that none is "
    "missing. Order of work: inspect_matrix, solve, then report the sentence in 'answer'. Say that a list of eigenvalues "
    "is complete or proved only when completeness is 'proved'; for 'probable', 'conditional', 'window_only' and "
    "'not_proved' repeat the restriction. Never replace a refused or missing matrix by a guess. hsolve is for Hermitian "
    "problems only.")


def _version() -> str:
    """The version of hsolve: of the loaded package, or, when this file runs directly, of the program."""
    module = sys.modules.get("hsolve")
    if module is not None and hasattr(module, "__version__"):
        return str(module.__version__)
    try:
        out = subprocess.run([str(find_program()), "--version"], capture_output=True, text=True, timeout=5).stdout
        return out.split()[1].rstrip(",")
    except (OSError, IndexError, subprocess.SubprocessError):
        return "unknown"


class ProtocolError(Exception):
    def __init__(self, code: int, message: str, data: Any = None):
        super().__init__(message)
        self.error = {"code": code, "message": message, **({} if data is None else {"data": data})}


class Server:
    def __init__(self, toolbox: Toolbox, out_fd: int, log=sys.stderr):
        self.toolbox, self._fd, self._log = toolbox, out_fd, log
        self._write_lock = threading.Lock()
        self._lock = threading.Lock()
        self._calls: dict[Any, Call] = {}        # running tool calls by request id
        self._workers: set[threading.Thread] = set()
        self._listeners: dict[Any, str] = {}     # open subscriptions/listen requests
        self._session: str | None = None         # revision agreed by initialize
        self._info = {"name": "hsolve", "title": "hsolve", "version": _version()}
        self.closed = threading.Event()

    # ---- output

    def log(self, text: str) -> None:
        try:
            print(f"hsolve-mcp: {text}", file=self._log, flush=True)
        except (OSError, ValueError):
            pass

    def send(self, message: dict) -> None:
        data = json.dumps(message, ensure_ascii=True, allow_nan=False, separators=(",", ":")).encode() + b"\n"
        with self._write_lock:
            try:
                view = memoryview(data)
                while view:
                    view = view[os.write(self._fd, view):]
            except OSError:  # the client has gone
                self.closed.set()
                self.toolbox.processes.close()

    def _reply(self, ident: Any, result: dict | None = None, error: dict | None = None) -> None:
        body = {"error": error} if error else {"result": result}
        self.send({"jsonrpc": "2.0", **({} if ident is None else {"id": ident}), **body})

    # ---- input

    def serve(self, stream) -> None:
        """Reads messages until the end of the input or until the client has gone."""
        while not self.closed.is_set():
            line = stream.readline(MAX_LINE + 1)
            if not line:
                break
            if len(line) > MAX_LINE and not line.endswith(b"\n"):
                while line and not line.endswith(b"\n"):
                    line = stream.readline(MAX_LINE)
                self._reply(None, error={"code": PARSE_ERROR, "message": f"message longer than {MAX_LINE} bytes"})
                continue
            if line.strip():
                self._message(line)

    def _message(self, line: bytes) -> None:
        try:
            message = json.loads(line.decode("utf-8"), parse_constant=_no_constant)
        except (ValueError, RecursionError) as e:
            self._reply(None, error={"code": PARSE_ERROR, "message": f"not a JSON message: {e}"})
            return
        ident = message.get("id") if isinstance(message, dict) else None
        if not isinstance(ident, (str, int)) or isinstance(ident, bool):
            ident = None
        try:
            if not isinstance(message, dict) or message.get("jsonrpc") != "2.0":
                raise ProtocolError(INVALID_REQUEST, "expected one JSON-RPC 2.0 object per line")
            method, params = message.get("method"), message.get("params", {})
            if method is None and ("result" in message or "error" in message):
                return  # an answer: this server asks nothing
            if not isinstance(method, str):
                raise ProtocolError(INVALID_REQUEST, "the method is missing")
            if "id" not in message:
                if isinstance(params, dict):
                    self._notification(method, params)
                return
            if ident is None:
                raise ProtocolError(INVALID_REQUEST, "the id must be a string or an integer")
            if not isinstance(params, dict):
                raise ProtocolError(INVALID_PARAMS, "params must be an object")
            self._request(ident, method, params)
        except ProtocolError as e:
            self._reply(ident, error=e.error)
        except Exception as e:  # a bug here must not end the server
            self.log(f"internal error: {type(e).__name__}: {e}")
            self._reply(ident, error={"code": INTERNAL, "message": "internal error of the server"})

    def _notification(self, method: str, params: dict) -> None:
        if method != "notifications/cancelled":
            return
        ident = params.get("requestId")
        if not isinstance(ident, (str, int)) or isinstance(ident, bool):
            return
        with self._lock:
            call = self._calls.get(ident)
            self._listeners.pop(ident, None)
        if call:
            call.cancelled.set()

    def _revision(self, method: str, params: dict) -> str:
        """The protocol revision of a request; raises when it is missing or unknown."""
        meta = params.get("_meta")
        named = meta.get(META + "protocolVersion") if isinstance(meta, dict) else None
        if named is not None:
            if named not in MODERN:
                raise ProtocolError(UNSUPPORTED_VERSION, "unsupported protocol version",
                                    {"supported": [*MODERN, *HANDSHAKE], "requested": named})
            if not isinstance(meta.get(META + "clientCapabilities"), dict):
                raise ProtocolError(INVALID_PARAMS, f"_meta lacks {META}clientCapabilities")
            return named
        if self._session:
            return self._session
        if method in ("initialize", "ping"):
            return HANDSHAKE[0]
        raise ProtocolError(INVALID_PARAMS, f"no protocol version: send _meta with {META}protocolVersion "
                                            f"({MODERN[0]}), or start with initialize ({', '.join(HANDSHAKE)})")

    def _request(self, ident: Any, method: str, params: dict) -> None:
        with self._lock:
            if ident in self._calls or ident in self._listeners:
                raise ProtocolError(INVALID_REQUEST, "this id is in use by a running request")
        revision = self._revision(method, params)
        modern = revision in MODERN
        if method == "tools/call":
            self._start_call(ident, params, modern)
        elif method == "tools/list":
            if params.get("cursor") is not None:
                raise ProtocolError(INVALID_PARAMS, "unknown cursor: the list has one page")
            self._reply(ident, self._result({"tools": TOOLS}, modern, cached=True))
        elif modern and method == "server/discover":
            self._reply(ident, self._result({"supportedVersions": [*MODERN, *HANDSHAKE], "capabilities": {"tools": {}},
                                             "instructions": INSTRUCTIONS}, True, cached=True))
        elif modern and method == "subscriptions/listen":
            with self._lock:
                self._listeners[ident] = revision
            self.send({"jsonrpc": "2.0", "method": "notifications/subscriptions/acknowledged",
                       "params": {"_meta": {META + "subscriptionId": ident}, "notifications": {}}})
        elif not modern and method == "initialize":
            asked = params.get("protocolVersion")
            if not isinstance(asked, str):
                raise ProtocolError(INVALID_PARAMS, "initialize lacks protocolVersion")
            self._session = asked if asked in HANDSHAKE else HANDSHAKE[0]
            self._reply(ident, {"protocolVersion": self._session, "capabilities": {"tools": {}},
                                "serverInfo": self._info, "instructions": INSTRUCTIONS})
        elif not modern and method == "ping":
            self._reply(ident, {})
        else:
            raise ProtocolError(NO_METHOD, f"method not found: {method[:100]}")

    def _result(self, body: dict, modern: bool, cached: bool = False) -> dict:
        if not modern:
            return body
        return {"resultType": "complete", **body, **({"ttlMs": CACHE_MS, "cacheScope": "private"} if cached else {}),
                "_meta": {META + "serverInfo": self._info}}

    # ---- tool calls

    def _start_call(self, ident: Any, params: dict, modern: bool) -> None:
        name, arguments = params.get("name"), params.get("arguments", {})
        if name not in [t["name"] for t in TOOLS]:
            raise ProtocolError(INVALID_PARAMS, f"unknown tool: {str(name)[:100]}")
        if arguments is None:
            arguments = {}
        if not isinstance(arguments, dict):
            raise ProtocolError(INVALID_PARAMS, "arguments must be an object")
        meta = params.get("_meta")
        token = meta.get("progressToken") if isinstance(meta, dict) else None

        def progress(value: float, text: str) -> None:
            self.send({"jsonrpc": "2.0", "method": "notifications/progress",
                       "params": {"progressToken": token, "progress": round(value, 1), "message": text}})

        tell = isinstance(token, (str, int)) and not isinstance(token, bool)
        call = Call(progress if tell else None)
        with self._lock:
            busy = len(self._calls) >= MAX_CALLS
            if not busy:
                self._calls[ident] = call
        if busy:
            self._reply(ident, self._tool_result(
                {"answer": f"No result: {MAX_CALLS} calls are running already.", "error": "refused",
                 "next": ["Wait until one has ended."]}, modern, True))
            return
        worker = threading.Thread(target=self._run_call, args=(ident, name, arguments, call, modern), daemon=True)
        with self._lock:
            worker.start()
            self._workers = {w for w in self._workers if w.is_alive()} | {worker}

    def _run_call(self, ident: Any, name: str, arguments: dict, call: Call, modern: bool) -> None:
        failed = True
        try:
            answer = self.toolbox.call(name, arguments, call)
            failed = False
        except ToolError as e:
            answer = e.document()
        except Cancelled:
            answer = None
        except Exception as e:
            self.log(f"internal error in {name}: {type(e).__name__}: {e}")
            answer = {"answer": "No result: internal error of the hsolve server.", "error": "internal",
                      "message": f"{type(e).__name__}: {e}"[:500], "next": ["Report this as a bug of hsolve."]}
        with self._lock:
            # Under the lock: a cancellation that arrives later finds no call, so it cannot meet a half-sent answer.
            self._calls.pop(ident, None)
            silent = answer is None or call.cancelled.is_set()
        if not silent:
            self._reply(ident, self._tool_result(answer, modern, failed))

    def _tool_result(self, answer: dict, modern: bool, failed: bool) -> dict:
        answer = _clean(answer)
        text = json.dumps(answer, ensure_ascii=False, indent=1)
        return self._result({"content": [{"type": "text", "text": text}], "structuredContent": answer,
                             "isError": failed}, modern)

    def close(self) -> None:
        """Stops the solvers and ends the open subscriptions."""
        self.closed.set()
        with self._lock:
            for call in self._calls.values():
                call.cancelled.set()
            listeners, self._listeners = list(self._listeners), {}
            workers = list(self._workers)
        self.toolbox.processes.close()
        end = time.monotonic() + 2.0  # they note in run.json that the run did not end, and remove scratch files
        for worker in workers:
            worker.join(max(0.0, end - time.monotonic()))
        for ident in listeners:
            self._reply(ident, {"resultType": "complete", "_meta": {META + "subscriptionId": ident,
                                                                    META + "serverInfo": self._info}})


def _no_constant(name: str) -> None:
    raise ValueError(f"{name} is not JSON")


def _clean(x: Any) -> Any:
    """JSON has no NaN or infinity, and a lone surrogate (from an odd file name) is not UTF-8."""
    if isinstance(x, float):
        return x if x - x == 0 else None
    if isinstance(x, str):
        return x.encode("utf-8", "backslashreplace").decode("utf-8")
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    return x


def _options() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="python -m hsolve.mcp_server", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", action="append", metavar="DIR",
                   help="folder in which the tools may read and write; repeatable. Needed for the server; call takes the "
                        "current folder without it")
    p.add_argument("--jobs", type=int, default=1, metavar="N", help="solves at the same time (default 1; others wait)")
    p.add_argument("--threads", type=int, default=0, metavar="N", help="most threads of one solve (default: no limit)")
    p.add_argument("--memory-gb", type=float, metavar="GIB", help="most memory of one solve, in GiB")
    p.add_argument("--max-seconds", type=float, default=86400.0, metavar="S", help="longest time limit a call may ask for")
    p.add_argument("--version", action="version", version=f"hsolve {_version()}; MCP {', '.join([*MODERN, *HANDSHAKE])}")
    p.add_argument("command", nargs="*", metavar="call TOOL '{json}' | tools", help="without it: serve on stdin/stdout")
    return p


def main(argv: list[str] | None = None) -> int:
    parser = _options()
    args = parser.parse_args(argv)
    if args.jobs < 1 or args.threads < 0 or not args.max_seconds > 0 or (args.memory_gb is not None and
                                                                        not args.memory_gb > 0):
        parser.error("--jobs must be at least 1, --threads at least 0, --memory-gb and --max-seconds positive")
    command = args.command
    if command == ["tools"]:
        print(json.dumps(TOOLS, indent=1))
        return 0
    if command and not (command[0] == "call" and len(command) in (2, 3)):
        parser.error("expected nothing, tools, or call TOOL '{json}'")
    if not command and not args.root:
        parser.error("the server needs --root DIR: the folder in which it may read and write")
    try:  # A crash of the solver must not leave its memory, the matrices, as a core file outside of the roots.
        import resource
        resource.setrlimit(resource.RLIMIT_CORE, (0, resource.getrlimit(resource.RLIMIT_CORE)[1]))
    except (ImportError, OSError, ValueError):
        pass
    try:
        toolbox = Toolbox(args.root or ["."], args.jobs, args.threads, args.memory_gb, args.max_seconds)
    except ValueError as e:
        parser.error(str(e))
    return _call(parser, toolbox, command) if command else _serve(toolbox)


def _call(parser: argparse.ArgumentParser, toolbox: Toolbox, command: list[str]) -> int:
    name = command[1]
    if name not in [t["name"] for t in TOOLS]:
        parser.error(f"unknown tool {name}; there are {', '.join(t['name'] for t in TOOLS)}")
    text = command[2] if len(command) == 3 else "{}"
    call = Call()

    def stop(*_: Any) -> None:
        call.cancelled.set()

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    try:
        arguments = json.loads(sys.stdin.read() if text == "-" else text, parse_constant=_no_constant)
        if not isinstance(arguments, dict):
            raise ValueError("expected an object {...}")
    except (ValueError, RecursionError) as e:
        parser.error(f"the arguments are not valid JSON: {e}")
    status = 2
    try:
        answer = toolbox.call(name, arguments, call)
        status = 0 if answer.get("success", answer.get("passed", True)) else 1
    except ToolError as e:
        answer = e.document()
    except Cancelled:
        answer = {"answer": "No result: the call was stopped.", "error": "cancelled"}
    try:
        print(json.dumps(_clean(answer), ensure_ascii=True, indent=1), flush=True)
    except BrokenPipeError:
        os.dup2(os.open(os.devnull, os.O_WRONLY), 1)
    return status


def _serve(toolbox: Toolbox) -> int:
    # Only messages may reach the client: whatever else is printed in this process goes to stderr.
    out = os.dup(1)
    os.dup2(2, 1)
    server = Server(toolbox, out)

    def stop(*_: Any) -> None:
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    server.log(f"hsolve {server._info['version']}, folders: {', '.join(map(str, toolbox.space.roots))}")
    try:
        server.serve(sys.stdin.buffer)
    except KeyboardInterrupt:
        pass
    finally:
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        server.close()
        sys.stderr.flush()
    # Threads that still wait for a killed solver hold nothing worth waiting for.
    os._exit(0)


if __name__ == "__main__":
    sys.exit(main())
