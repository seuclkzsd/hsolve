# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""The tools for AI agents (docs/guide/agents.md): the protocol of hsolve.mcp_server over a pipe, the four tools
of hsolve.agent_tools and their failures, the limits of the file access, and above all the wording of
hsolve.agent_report: nothing may be called proved that is not.

The server runs from the sources; tests marked needs_exe solve with the program of the build tree
($HSOLVE_BUILD_DIR, default build/release). The others use a stand-in for the program or none.
"""
from __future__ import annotations

import copy
import itertools
import json
import math
import os
import queue
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg
import scipy.sparse as sp
import scipy.sparse.linalg

_ROOT = Path(__file__).resolve().parents[2]
_BUILD = Path(os.environ.get("HSOLVE_BUILD_DIR", _ROOT / "build" / "release"))
_EXE = _BUILD / "hsolve"
_PY_DIR = Path(os.environ.get("HSOLVE_PYTHON_DIR", _BUILD / "python"))
_SOURCES = _ROOT / "python" / "hsolve"
_SERVER = [sys.executable, str(_SOURCES / "mcp_server.py")]

sys.path.insert(0, str(_SOURCES))
import agent_inspect  # noqa: E402
import agent_report  # noqa: E402
import agent_tools  # noqa: E402

sys.path.remove(str(_SOURCES))

needs_exe = pytest.mark.skipif(not _EXE.is_file(), reason=f"hsolve not built in {_BUILD} (tools/dev/build.sh)")
linux = pytest.mark.skipif(not sys.platform.startswith("linux"), reason="needs /proc")

MODERN = "2026-07-28"
META = {"io.modelcontextprotocol/protocolVersion": MODERN, "io.modelcontextprotocol/clientCapabilities": {},
        "io.modelcontextprotocol/clientInfo": {"name": "test", "version": "0"}}


# ------------------------------------------------------------------------------------ matrices


def lap(n: int = 60) -> sp.csr_matrix:
    """tridiag(-1, 2, -1), eigenvalues 2 - 2 cos(j pi / (n + 1))."""
    e = np.ones(n)
    return sp.diags([-e[:-1], 2 * e, -e[:-1]], [-1, 0, 1], format="csr")


def lap_values(n: int = 60) -> np.ndarray:
    return 2 - 2 * np.cos(np.arange(1, n + 1) * math.pi / (n + 1))


def curl_like(m: int = 30) -> sp.csr_matrix:
    """C^T C with a null space of dimension 2 m, like the gradients of a curl-curl operator."""
    rng = np.random.default_rng(5)
    c = sp.random(m, 3 * m, 0.1, random_state=rng, format="csr") + sp.hstack([sp.eye(m), sp.csr_matrix((m, 2 * m))])
    return (c.T @ c).tocsr()


@pytest.fixture(scope="module")
def data(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("data")
    a = lap()
    sp.save_npz(d / "A.npz", a)
    sp.save_npz(d / "B.npz", sp.diags(np.linspace(1.0, 2.0, 60), format="csr"))
    sp.save_npz(d / "Bindef.npz", sp.diags(np.where(np.arange(60) % 7, 1.0, -1.5), format="csr"))
    r = np.random.default_rng(1)
    q = [np.linalg.qr(r.standard_normal((4, 4)))[0] for _ in range(15)]
    b = sp.block_diag([x @ np.diag([1.0, 3.0, 30.0, 1e4]) @ x.T for x in q], format="csr")
    sp.save_npz(d / "Bblocks.npz", ((b + b.T) / 2).tocsr())
    sp.save_npz(d / "small.npz", lap(12))
    sp.save_npz(d / "upper.npz", sp.triu(a, format="csr"))
    n = a.copy().tolil()
    n[3, 40] = 0.5
    sp.save_npz(d / "nonherm.npz", n.tocsr())
    sp.save_npz(d / "lossy.npz", (a + 0.1j * sp.eye(60)).tocsr())
    phase = sp.diags(np.exp(1j * np.arange(60)))
    sp.save_npz(d / "cplx.npz", (phase @ a @ phase.conj()).tocsr())
    sp.save_npz(d / "curl.npz", curl_like())
    penalty = a.copy().tolil()
    for i in range(0, 60, 7):
        penalty[i, i] = 1e16
    sp.save_npz(d / "penalty.npz", penalty.tocsr())
    sp.save_npz(d / "double.npz", sp.block_diag([a, a], format="csr"))
    sp.save_npz(d / "rect.npz", sp.csr_matrix(np.ones((3, 4))))
    sp.save_npz(d / "Bcurl.npz", sp.diags(np.where(np.arange(90) % 7, 1.0, -1.5), format="csr"))
    np.save(d / "dense.npy", a.toarray())
    (d / "broken.npz").write_bytes((d / "A.npz").read_bytes()[:300])
    (d / "notes.txt").write_text("no matrix")
    return d


# -------------------------------------------------------------------------------------- client


class Client:
    """A bare MCP client on pipes: every line of the server must be one JSON-RPC message."""

    def __init__(self, *args: str, env: dict | None = None, cwd: Path | None = None, server: list[str] = _SERVER):
        self.process = subprocess.Popen([*server, *args], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                        stderr=subprocess.PIPE, cwd=cwd,
                                        env={**os.environ, "HSOLVE": str(_EXE), "OMP_NUM_THREADS": "2", **(env or {})})
        self.messages: queue.Queue = queue.Queue()
        self.ids = itertools.count(1)
        self.waiting: list[dict] = []
        threading.Thread(target=self._read, daemon=True).start()

    def _read(self) -> None:
        for line in self.process.stdout:
            message = json.loads(line)
            assert message["jsonrpc"] == "2.0"
            self.messages.put(message)
        self.messages.put(None)

    def raw(self, data: bytes) -> None:
        self.process.stdin.write(data)
        self.process.stdin.flush()

    def send(self, method: str, params: dict | None = None, ident=None, modern: bool = True) -> None:
        params = dict(params or {})
        if modern:
            params["_meta"] = {**META, **params.get("_meta", {})}
        message = {"jsonrpc": "2.0", "method": method, "params": params}
        self.raw(json.dumps(message if ident is None else {**message, "id": ident}).encode() + b"\n")

    def next(self, timeout: float = 60) -> dict | None:
        return self.messages.get(timeout=timeout)

    def request(self, method: str, params: dict | None = None, modern: bool = True, timeout: float = 60) -> dict:
        ident = next(self.ids)
        self.send(method, params, ident, modern)
        return self.answer(ident, timeout)

    def answer(self, ident, timeout: float = 60) -> dict:
        end = time.monotonic() + timeout
        while True:
            for m in self.waiting:
                if m.get("id") == ident and "method" not in m:
                    self.waiting.remove(m)
                    return m
            m = self.next(max(0.01, end - time.monotonic()))
            assert m is not None, "the server closed its output"
            self.waiting.append(m)

    def tool(self, name: str, modern: bool = True, **arguments) -> dict:
        r = self.request("tools/call", {"name": name, "arguments": arguments}, modern)
        assert "error" not in r, r
        result = r["result"]
        assert json.loads(result["content"][0]["text"]) == result["structuredContent"]
        assert result["isError"] == ("error" in result["structuredContent"])
        return result["structuredContent"]

    def close(self) -> int:
        if self.process.poll() is None:
            self.process.stdin.close()
        try:
            return self.process.wait(10)
        finally:
            self.process.kill()
            self.process.stderr.close()


@pytest.fixture()
def client(data):
    c = Client("--root", str(data))
    yield c
    assert c.close() == 0


def call(tool: str, arguments: dict, *options: str, cwd: Path | None = None, env: dict | None = None,
         timeout: float = 120) -> tuple[int, dict]:
    r = subprocess.run([*_SERVER, *options, "call", tool, json.dumps(arguments)], capture_output=True, text=True, cwd=cwd,
                       timeout=timeout, env={**os.environ, "HSOLVE": str(_EXE), "OMP_NUM_THREADS": "2", **(env or {})})
    assert r.stdout, r.stderr
    return r.returncode, json.loads(r.stdout)


def stand_in(folder: Path, script: str) -> dict:
    """A program that takes the place of hsolve: {"HSOLVE": ...} for the environment."""
    p = folder / "hsolve-stand-in"
    p.write_text(f"#!/bin/sh\n[ \"$1\" = --version ] && echo hsolve 9.9 && exit 0\n{script}\n")
    p.chmod(0o755)
    return {"HSOLVE": str(p)}


FAKE = """
import json, sys, time
from pathlib import Path
sys.path.insert(0, {tests!r})
from test_mcp_server import good_report
import numpy as np
if sys.argv[1] == "--version":
    sys.exit(print("hsolve 9.9"))
values, given = np.array({values!r}), dict(zip(sys.argv[1::2], sys.argv[2::2]))
t = json.loads(Path(given["--config"]).read_text())["target"]
time.sleep({delay})
n, r, out = len(values), good_report(), Path(given["--out"])
if t.get("k", 0) > n:
    sys.exit(print("hsolve: error [invalid_input]: k exceeds the order", file=sys.stderr) or 2)
lo, hi, sigma = None, None, 0.0
if t["mode"] == "smallest":
    listed = np.sort(values)[:t["k"]]; hi = float(listed[-1]) + 1e-3
elif t["mode"] == "largest":
    listed = np.sort(values)[::-1][:t["k"]]; lo = float(listed[-1]) - 1e-3
elif t["mode"] == "interval":
    lo, hi = t["lower"], t["upper"]; listed = np.sort(values[(values >= lo) & (values <= hi)])
else:
    sigma = t["sigma"]; listed = values[np.argsort(abs(values - sigma), kind="stable")[:t["k"]]]
    far = float(abs(listed - sigma).max()) + 1e-3; lo, hi = sigma - far, sigma + far
count = int(((values >= (-np.inf if lo is None else lo)) & (values <= (np.inf if hi is None else hi))).sum())
r.update(n=n, sigma_requested=sigma, **{update!r})
r["certificate"].update(lower=lo, upper=hi, count_inertia=count, count_found=count)
r["pairs"] = [{{**r["pairs"][0], "lambda_re": float(x)}} for x in listed]
r["subspace"]["groups"] = []
np.save(out / "eigenvalues.npy", np.array(listed, dtype=float))
(out / "report.json").write_text(json.dumps(r))
with open({log!r}, "a") as f:
    f.write(f"{{time.time()}} {{t['mode']}} {{t.get('k')}}\\n")
"""


def fake_solver(folder: Path, values, delay: float = 0.0, **update) -> dict:
    """A solver without a matrix: it answers any target from a list of eigenvalues, with an honest certificate."""
    p = folder / "fake-hsolve"
    p.write_text(f"#!{sys.executable}\n" + FAKE.format(tests=str(Path(__file__).parent), values=[float(x) for x in values],
                                                       delay=delay, update=update, log=str(folder / "log")))
    p.chmod(0o755)
    return {"HSOLVE": str(p)}


# ------------------------------------------------------------------------------------ protocol


def test_modern_discover_list_and_call(client, data):
    r = client.request("server/discover")["result"]
    assert r["resultType"] == "complete" and r["supportedVersions"][0] == MODERN
    assert r["capabilities"] == {"tools": {}} and r["ttlMs"] >= 0 and r["cacheScope"] in ("public", "private")
    assert r["_meta"]["io.modelcontextprotocol/serverInfo"]["name"] == "hsolve"
    r = client.request("tools/list")["result"]
    assert r["resultType"] == "complete" and isinstance(r["ttlMs"], int)
    tools = {t["name"]: t for t in r["tools"]}
    assert list(tools) == ["inspect_matrix", "solve", "explain_report", "check_certificate"]
    for name, t in tools.items():
        assert t["inputSchema"]["type"] == "object" and t["inputSchema"]["additionalProperties"] is False
        assert t["description"] and t["annotations"]["openWorldHint"] is False
        assert t["annotations"]["readOnlyHint"] is (name != "solve")
        for p in t["inputSchema"]["properties"].values():
            assert p["description"]
    assert tools["solve"]["annotations"]["destructiveHint"] is False
    r = client.request("tools/call", {"name": "inspect_matrix", "arguments": {"A": "A.npz"}})["result"]
    assert r["resultType"] == "complete" and r["isError"] is False and r["structuredContent"]["hermitian"] is True


@pytest.mark.parametrize("asked, given", [("2025-11-25", "2025-11-25"), ("2025-06-18", "2025-06-18"),
                                          ("2024-11-05", "2025-11-25"), ("1.0", "2025-11-25")])
def test_handshake_revisions(client, asked, given):
    r = client.request("initialize", {"protocolVersion": asked, "capabilities": {},
                                      "clientInfo": {"name": "t", "version": "0"}}, modern=False)["result"]
    assert r["protocolVersion"] == given and r["capabilities"] == {"tools": {}} and r["serverInfo"]["name"] == "hsolve"
    assert "proved" in r["instructions"]
    client.send("notifications/initialized", modern=False)
    assert client.request("ping", modern=False)["result"] == {}
    r = client.request("tools/list", modern=False)["result"]
    assert set(r) == {"tools"}  # nothing of the later revision
    assert client.tool("inspect_matrix", modern=False, A="A.npz")["hermitian"] is True


def test_requests_that_are_wrong(client):
    def code(method, params=None, modern=True):
        return client.request(method, params, modern)["error"]["code"]

    r = client.request("tools/list", modern=False)["error"]
    assert r["code"] == -32602 and "initialize" in r["message"]  # no revision at all
    r = client.request("tools/list", {"_meta": {"io.modelcontextprotocol/protocolVersion": "1900-01-01"}})["error"]
    assert r["code"] == -32022 and r["data"]["requested"] == "1900-01-01" and MODERN in r["data"]["supported"]
    r = client.request("tools/list", {"_meta": {"io.modelcontextprotocol/protocolVersion": MODERN}}, modern=False)
    assert r["error"]["code"] == -32602  # no client capabilities
    assert code("no/such") == -32601
    for removed in ("ping", "initialize", "logging/setLevel"):
        assert code(removed) == -32601
    assert code("tools/call", {"name": "no_such"}) == -32602
    assert code("tools/call", {"name": ["solve"]}) == -32602
    assert code("tools/call", {"name": "solve", "arguments": [1]}) == -32602
    assert code("tools/list", {"cursor": "x"}) == -32602
    for bad, want in ((b"{nonsense\n", -32700), (b"[1, 2]\n", -32600), (b"\xff\xfe\n", -32700), (b'{"id": 5}\n', -32600),
                      (b'{"jsonrpc":"2.0","id":null,"method":"tools/list"}\n', -32600),
                      (b'{"jsonrpc":"2.0","id":1.5,"method":"tools/list"}\n', -32600),
                      (b'{"jsonrpc":"2.0","id":7,"method":"tools/list","params":[1]}\n', -32602),
                      (b'{"jsonrpc":"2.0","id":7,"method":"tools/list","params":{"x":NaN}}\n', -32700),
                      (b"[" * 100000 + b"\n", -32700), (b"x" * (5 << 20) + b"\n", -32700)):
        client.raw(bad)
        r = client.next()
        assert r["error"]["code"] == want, bad[:60]
        assert ("id" in r) == (b'"id":7' in bad and want == -32602 or b'"id": 5' in bad)
    client.raw(b"\n \n" + b'{"jsonrpc":"2.0","id":9,"result":{}}\n')              # nothing to answer
    client.raw(b'{"jsonrpc":"2.0","method":"notifications/unknown"}\n')
    client.raw(b'{"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":{"a":1}}}\n')
    assert "tools" in client.request("tools/list")["result"]  # still in order, nothing came in between


def test_subscription_stays_open_and_ends(data):
    c = Client("--root", str(data))
    c.send("subscriptions/listen", {"notifications": {"toolsListChanged": True}}, "s1")
    r = c.next()
    assert r["method"] == "notifications/subscriptions/acknowledged" and r["params"]["notifications"] == {}
    assert r["params"]["_meta"]["io.modelcontextprotocol/subscriptionId"] == "s1"
    c.send("subscriptions/listen", {"notifications": {}}, "s2")
    c.next()
    c.send("notifications/cancelled", {"requestId": "s2"})
    assert "tools" in c.request("tools/list")["result"]
    assert c.close() == 0
    r = c.next()
    assert r["id"] == "s1" and r["result"]["resultType"] == "complete"
    assert c.next() is None


def test_cancel_progress_and_several_calls(data, tmp_path):
    env = stand_in(tmp_path, "echo $$ > \"$(dirname \"$0\")/pid\"; sleep 60 & wait")
    c = Client("--root", str(data), "--root", str(tmp_path), env=env)
    arguments = {"A": "A.npz", "sigma": 1, "k": 2}
    c.send("tools/call", {"name": "solve", "arguments": {**arguments, "out": str(tmp_path / "r1")},
                          "_meta": {"progressToken": "p"}}, "slow")
    c.send("tools/call", {"name": "solve", "arguments": {**arguments, "out": str(tmp_path / "r2")}}, "waits")
    c.send("tools/list", {}, "slow")
    assert c.next()["error"]["code"] == -32600                             # the id is in use
    assert c.tool("inspect_matrix", A="A.npz")["hermitian"] is True        # not held up by the solve
    r = c.next(20)
    assert r["method"] == "notifications/progress" and r["params"]["progressToken"] == "p"
    pid = int((tmp_path / "pid").read_text())
    c.send("notifications/cancelled", {"requestId": "waits"})
    c.send("notifications/cancelled", {"requestId": "slow", "reason": "test"})
    end = time.monotonic() + 10
    for run in ("r1", "r2"):
        while time.monotonic() < end and json.loads((tmp_path / run / "run.json").read_text())["ended"] is None:
            time.sleep(0.05)
        assert json.loads((tmp_path / run / "run.json").read_text())["ended"] == "cancelled"
    with pytest.raises(ProcessLookupError):
        os.kill(pid, 0)
    # No answer to a cancelled request: the next message is that of the next request.
    c.send("tools/list", {}, "after")
    assert c.next()["id"] == "after"
    assert "cancelled" in c.tool("explain_report", folder=str(tmp_path / "r1"))["message"]
    assert c.close() == 0


@pytest.mark.parametrize("how", ["eof", "term", "kill"])
def test_the_solver_never_outlives_the_server(data, tmp_path, how):
    if how == "kill" and not sys.platform.startswith("linux"):
        pytest.skip("needs prctl")
    env = stand_in(tmp_path, "echo $$ > \"$(dirname \"$0\")/pid\"; exec sleep 60")
    c = Client("--root", str(data), "--root", str(tmp_path), env=env)
    c.send("tools/call", {"name": "solve", "arguments": {"A": "A.npz", "smallest": 1, "out": str(tmp_path / "r")}}, 1)
    end = time.monotonic() + 20
    while not (tmp_path / "pid").exists() or not (tmp_path / "pid").read_text().strip():
        assert time.monotonic() < end
        time.sleep(0.02)
    pid, start = int((tmp_path / "pid").read_text()), time.monotonic()
    if how == "eof":
        c.process.stdin.close()
    else:
        c.process.send_signal(signal.SIGTERM if how == "term" else signal.SIGKILL)
    assert c.process.wait(10) == (-9 if how == "kill" else 0)
    assert time.monotonic() - start < 5
    for _ in range(100):
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            break
        time.sleep(0.05)
    else:
        pytest.fail("the solver still runs")
    if how != "kill":
        assert json.loads((tmp_path / "r/run.json").read_text())["ended"] in ("cancelled", "server closed")
        assert not (tmp_path / "r/scratch").exists()


def test_client_that_closes_its_end(data):
    p = subprocess.Popen([*_SERVER, "--root", str(data)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE)
    p.stdout.close()
    message = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": {"_meta": META}}).encode() + b"\n"
    try:
        for _ in range(100):  # the server notices when it answers
            p.stdin.write(message)
            p.stdin.flush()
            time.sleep(0.02)
    except BrokenPipeError:
        pass
    assert p.wait(10) == 0
    assert b"Traceback" not in p.stderr.read()
    p.stderr.close()


def test_module_form_from_the_build_tree(data):
    if not (_PY_DIR / "hsolve" / "mcp_server.py").is_file():
        pytest.skip("the Python package of the build tree is older")
    env = {**os.environ, "PYTHONPATH": str(_PY_DIR)}
    env.pop("HSOLVE", None)  # found next to the package
    r = subprocess.run([sys.executable, "-m", "hsolve.mcp_server", "--root", str(data), "call", "solve",
                        json.dumps({"A": "A.npz", "sigma": 1.0, "k": 3})], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    assert json.loads(r.stdout)["completeness"] == "proved"


# ------------------------------------------------------------------------- arguments and folders


@pytest.mark.parametrize("arguments, word", [
    ({}, "'A' is missing"),
    ({"A": "A.npz"}, "no target"),
    ({"A": "A.npz", "sigma": 1}, "k is missing"),
    ({"A": "A.npz", "k": 1}, "without sigma"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "smallest": 2}, "more than one target"),
    ({"A": "A.npz", "sigma": 1, "k": 0}, "at least 1"),
    ({"A": "A.npz", "sigma": 1, "k": 2.5}, "type integer"),
    ({"A": "A.npz", "sigma": 1, "k": True}, "type integer"),
    ({"A": "A.npz", "sigma": "1", "k": 1}, "type number"),
    ({"A": "A.npz", "interval": [2, 1]}, "below"),
    ({"A": "A.npz", "interval": [1]}, "2 entries"),
    ({"A": "A.npz", "interval": [1, "x"]}, "type number"),
    ({"A": "A.npz", "intervall": [1, 2]}, "did you mean 'interval'"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "certificate": "none"}, "one of"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "config": {"hermitian_tol": 1}}, "cannot be set"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "config": {"export_certificate": "/x"}}, "cannot be set"),
    ({"A": "A.npz", "frequency_ghz": 1, "k": 1}, "length_unit"),
    ({"A": "A.npz", "frequency_ghz": -1, "k": 1, "length_unit": "mm"}, "negative"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "length_unit": "mm"}, "frequency_ghz only"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "time_limit_s": 0}, "greater than"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "time_limit_s": 1e9}, "maximum"),
    ({"A": "A\0.npz", "sigma": 1, "k": 1}, "null byte"),
    ({"A": "A.npz\nhsolve: error [io]: x.npz", "sigma": 1, "k": 1}, "control character"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "out": "a\u2028b"}, "control character"),
    ({"A": "A.npz", "sigma": 10 ** 400, "k": 1}, "finite number"),
    ({"A": "A.npz", "sigma": 1, "k": 10 ** 400}, "finite number"),
    ({"A": "A.npz", "sigma": 1, "k": 2 ** 31}, "at most 2147483647"),
    ({"A": "A.npz", "largest": 2 ** 31}, "at most 2147483647"),
    ({"A": "A.npz", "interval": [None, None]}, "only one end may be null"),
    ({"A": "A.npz", "interval": [None, 1], "k": 3}, "does not go with an interval"),
    ({"A": "A.npz", "interval": [None, 1], "certificate": "off"}, "needs the certificate"),
    ({"A": "A.npz", "frequency_ghz": [None, 1], "length_unit": "mm"}, "type number"),
    ({"A": "A.npz", "sigma": None, "k": 1}, "without sigma"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "config": {"certificate_delta": 1.1e-6}}, "certificate_delta"),
    ({"A": "notes.txt", "sigma": 1, "k": 1}, "formats"),
    ({"A": "none.npz", "B": "b", "sigma": 1, "k": 1}, "does not exist"),
    ({"A": ".", "sigma": 1, "k": 1}, "not a regular file"),
])
def test_wrong_arguments(data, arguments, word):
    before = sorted(data.iterdir())
    tools = agent_tools.Toolbox([data])
    with pytest.raises(agent_tools.ToolError) as e:
        tools.call("solve", arguments)
    assert word in str(e.value)
    assert e.value.document()["answer"].startswith("No result.")
    assert sorted(data.iterdir()) == before  # refused before a folder was made


def test_paths_stay_inside_the_roots(tmp_path):
    root, outside = tmp_path / "root", tmp_path / "root-other"
    (root / "sub").mkdir(parents=True)
    outside.mkdir()
    sp.save_npz(outside / "secret.npz", lap(5))
    sp.save_npz(root / "sub" / "A.npz", lap(5))
    (root / "link.npz").symlink_to(outside / "secret.npz")
    (root / "dir").symlink_to(outside)
    (root / "loop").symlink_to(root / "loop")
    (root / "fine.npz").symlink_to(root / "sub" / "A.npz")
    os.mkfifo(root / "pipe.npz")
    tools = agent_tools.Toolbox([root])
    for name in ("../root-other/secret.npz", str(outside / "secret.npz"), "link.npz", "dir/secret.npz",
                 "sub/../../root-other/secret.npz", "/etc/passwd", "sub/../dir/secret.npz"):
        with pytest.raises(agent_tools.ToolError) as e:
            tools.call("inspect_matrix", {"A": name})
        assert "outside the folders" in str(e.value), name
        with pytest.raises(agent_tools.ToolError) as e:
            tools.call("solve", {"A": "sub/A.npz", "B": name, "smallest": 1})
        assert "outside the folders" in str(e.value), name
    for name in ("loop", "pipe.npz", "sub"):
        with pytest.raises(agent_tools.ToolError):
            tools.call("inspect_matrix", {"A": name})
    for out in ("../new", "dir/new", str(outside / "new"), "link.npz"):
        with pytest.raises(agent_tools.ToolError):
            tools.space.new_folder(out)
    assert sorted(p.name for p in outside.iterdir()) == ["secret.npz"]
    assert tools.call("inspect_matrix", {"A": "fine.npz"})["hermitian"] is True
    with pytest.raises(agent_tools.ToolError, match="not empty"):
        tools.space.new_folder("sub")
    assert [p.name for p in (root / "sub").iterdir()] == ["A.npz"]
    (root / "sub" / "a\nb.npz").symlink_to(root / "sub" / "A.npz")
    (root / "plain.npz").symlink_to(root / "sub" / "a\nb.npz")
    assert tools.space.resolve("plain.npz").name == "A.npz"  # the last name counts
    (root / "sub" / "c\nd.npz").write_bytes((root / "sub" / "A.npz").read_bytes())
    (root / "plain2.npz").symlink_to(root / "sub" / "c\nd.npz")
    with pytest.raises(agent_tools.ToolError, match="control characters"):
        tools.space.resolve("plain2.npz")
    with pytest.raises(agent_tools.ToolError) as e:
        tools.call("inspect_matrix", {"A": "sub/cd.npz"})
    assert "\n" not in str(e.value)
    assert tools.space.new_folder("a/b/c").is_dir()
    assert tools.space.new_folder(None) != tools.space.new_folder(None)
    # A result folder whose files are links out of the roots says nothing about them.
    (root / "run").mkdir()
    (outside / "report.json").write_text(json.dumps(good_report()))
    (root / "run" / "report.json").symlink_to(outside / "report.json")
    with pytest.raises(agent_tools.ToolError, match="no report.json"):
        tools.call("explain_report", {"folder": "run"})
    # The default folder for results may not be a link to the outside either.
    (root / "hsolve-runs").rename(root / "x")
    (root / "hsolve-runs").symlink_to(outside)
    with pytest.raises(agent_tools.ToolError, match="outside"):
        tools.space.new_folder(None)


def test_claim_may_not_name_files_outside(data, tmp_path):
    root = tmp_path / "r"
    (root / "claim").mkdir(parents=True)
    sp.save_npz(root / "A.npz", lap(5))
    np.save(tmp_path / "outside.npy", np.zeros(1))
    for where in ("eigenvalues", "eigenvectors", "file"):
        doc = {"eigenvalues": "e.npy", "eigenvectors": "v.npy", "lower": {"file": "l"}, "upper": {"file": "u"}}
        doc.update({"lower": {"file": "../../outside.npy"}} if where == "file" else {where: "../../outside.npy"})
        (root / "claim" / "claim.json").write_text(json.dumps(doc))
        with pytest.raises(agent_tools.ToolError, match="outside the folders"):
            agent_tools.Toolbox([root]).call("check_certificate", {"claim": "claim", "A": "A.npz"})


def test_roots_are_checked(tmp_path):
    (tmp_path / "a\nb").mkdir()
    for roots in ([], [str(tmp_path / "none")], ["/"], [str(tmp_path / "a\nb")]):
        with pytest.raises(ValueError):
            agent_tools.Workspace(roots)
    r = subprocess.run(_SERVER, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    assert r.returncode == 2 and "--root" in r.stderr


# ----------------------------------------------------------------------------- the wording


def good_report() -> dict:
    """What hsolve 1.2.0 writes for the 3 eigenvalues of a standard problem nearest to 0.5 (shortened)."""
    values = [0.49, 0.52, 0.45]
    return {
        "schema_version": 1, "solver": "hsolve", "version": "1.2.0", "problem": "standard", "n": 400,
        "complex_scalars": False, "scale": 8.0, "norm2_a": 8.0, "norm2_b": 1.0, "success": True, "warnings": [],
        "hermitian_defect_a": 0.0, "hermitian_defect_b": 0.0, "sigma_requested": 0.5, "zero_modes_filtered": 0,
        "zero_cluster_dim": -1, "time_total_s": 0.1, "peak_rss_bytes": 1 << 26,
        "certificate": {"performed": True, "passed": True, "rigorous": True, "method": "exact", "count_inertia": 3,
                        "count_found": 3, "lower": 0.44, "upper": 0.56, "failure_probability": 0.0, "note": ""},
        "pairs": [{"lambda_re": x, "lambda_im": 0.0, "accepted": True, "backward_error": 1e-13,
                   "abs_residual": 8e-13} for x in values],
        "subspace": {"b_min": 1.0, "groups": [
            {"kind": "cluster", "pairs": [i], "dimension": 1, "unreturned": 0, "lower": x - 1e-12, "upper": x + 1e-12}
            for i, x in enumerate(values)]},
    }


TARGET = {"mode": "nearest", "sigma": 0.5, "k": 3}
CLAIMS_PROOF = ("Proved", "proved that", "is proved")


def said(changes=None, target=TARGET, options={}) -> dict:  # noqa: B006 (never changed)
    report = good_report()
    if changes:
        changes(report)
    a = agent_report.assess(report, target, options)
    if a["completeness"] != "proved":
        assert not any(w in a["answer"] for w in CLAIMS_PROOF), a["answer"]
        assert "NOT proved" in a["answer"] or "not proved" in a["answer"] or "Only if" in a["answer"]
        assert a["not_proved"]
    else:
        assert a["answer"].startswith("Proved: ")
    return a


def test_a_good_report_is_proved():
    a = said()
    assert a["completeness"] == "proved" and not a["not_proved"] and not a["remarks"]
    assert "the 3 eigenvalues nearest to 0.5" in a["answer"] and a["count_in_window"] == 3
    assert "Sylvester" in a["basis"]


def _paths(x, path=()):
    if isinstance(x, dict):
        for k, v in x.items():
            yield (*path, k)
            yield from _paths(v, (*path, k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _paths(v, (*path, i))


# Fields without influence on what is proved.
NEUTRAL = {"n", "complex_scalars", "norm2_a", "norm2_b", "warnings", "hermitian_defect_a", "hermitian_defect_b",
           "sigma_requested", "zero_modes_filtered", "zero_cluster_dim", "time_total_s", "peak_rss_bytes", "schema_version",
           "solver", "note", "failure_probability", "lambda_im", "accepted", "backward_error", "abs_residual", "subspace",
           "b_min", "groups", "kind", "dimension", "unreturned", "pairs"}


@pytest.mark.parametrize("path", [p for p in _paths(good_report())], ids=lambda p: ".".join(map(str, p)))
@pytest.mark.parametrize("value", ["absent", None, "x", -7])
def test_damaged_reports_prove_less(path, value):
    """No single missing or senseless field may leave the word "proved" where the field matters."""
    def change(report):
        x = report
        for k in path[:-1]:
            x = x[k]
        if value == "absent":
            del x[path[-1]]
        else:
            x[path[-1]] = value
    try:
        a = said(change)
    except (TypeError, AttributeError, KeyError, ValueError):
        return  # the tool reports an error, no answer
    if path == ("pairs",) or path[-1] not in NEUTRAL and not (path[0] == "subspace"):
        # An end of the window that is null stands for infinity, and a wider window is no damage.
        wider = path[-1] in ("lower", "upper") and value is None or path[-1] == "lower" and value == -7
        assert a["completeness"] != "proved" or wider, (path, value, a["answer"])


@pytest.mark.parametrize("name, change, options, level, words", [
    ("indefinite", lambda r: (r.update(problem="generalized_indefinite"),
                              r["certificate"].update(performed=False, passed=False, method="none", rigorous=False,
                                                      note="not available for indefinite B")), None, "not_proved",
     "B is not positive definite"),
    ("off", lambda r: r["certificate"].update(performed=False, passed=False, method="none", rigorous=False,
                                              note="disabled by configuration"), None, "not_proved", "switched off"),
    ("not completed", lambda r: (r.update(success=False), r["certificate"].update(
        performed=True, passed=False, count_inertia=-1, note="not completed: memory")), None, "not_proved",
     "could not be completed"),
    ("missing", lambda r: (r.update(success=False), r["certificate"].update(passed=False, count_inertia=5)), None,
     "not_proved", "needs 5 eigenvalues, 3 good ones"),
    ("randomized", lambda r: r["certificate"].update(method="randomized", failure_probability=1e-12), None, "probable",
     "probability up to 1e-12"),
    ("screening", lambda r: r["certificate"].update(method="randomized", rigorous=False, failure_probability=1e-3), None,
     "not_proved", "screening"),
    ("forced", lambda r: r.update(problem="generalized_definite"), {"problem": "generalized_definite"}, "conditional",
     "you said so"),
    ("export failed", lambda r: r.update(success=False), None, "window_only", "exit code 1"),
    ("penalty", lambda r: r.update(scale=1e14, norm2_a=1e14), None, "not_proved", "farther eigenvalue"),
    ("unresolved", lambda r: (r["certificate"].update(count_inertia=90, count_found=90),
                              [g.update(lower=-1e5, upper=1e5) for g in r["subspace"]["groups"]]), None, "not_proved",
     "known only to within"),
    ("useless values", lambda r: [g.update(lower=g["lower"] - 1, upper=g["upper"] + 1, residual=0.5, orthogonality=0.0)
                                  for g in r["subspace"]["groups"]], None, "window_only", "Only their number is certain"),
    ("no error bound", lambda r: (r["subspace"].update(groups=[], b_min=None), r.update(problem="generalized_definite")),
     None, "window_only", "how far they are from the eigenvalues is not known"),
    ("small window", lambda r: r["certificate"].update(lower=0.48), None, "window_only", "does not reach"),
])
def test_wording_of_unproved_cases(name, change, options, level, words):
    a = said(change, options=options or {})
    assert a["completeness"] == level
    assert words in " ".join(a["not_proved"]), a["not_proved"]
    if level != "probable":
        assert a["next"] or name in ("export failed", "small window", "no error bound")


def test_target_not_known_or_changed():
    a = said(target=None)
    assert a["completeness"] == "window_only" and "does not record the target" in a["not_proved"][0]
    assert said(target={**TARGET, "k": 4})["completeness"] == "window_only"
    a = said(target={"mode": "interval", "lower": 0.3, "upper": 0.56})
    assert a["completeness"] == "window_only" and "covers" in a["not_proved"][0]

    def filtered(r):
        r["zero_modes_filtered"] = 40
        r["certificate"]["note"] = "zero band (-1e-07, 1e-07) excluded"
    a = said(filtered, options={"zero_filter_tol": 1e-8})
    assert "outside the zero band" in a["answer"] and "40 eigenvalues left out" in a["remarks"][0]
    # The number alone shows it too, and a band that was asked for, unless the window lies beside it.
    assert "outside the zero band" in said(lambda r: r.update(zero_modes_filtered=3))["answer"]
    assert "outside the zero band" not in said(options={"zero_filter_tol": 1e-8})["answer"]
    a = said(lambda r: r["certificate"].update(lower=-0.1), options={"zero_filter_tol": 1e-8})
    assert "outside the zero band" in a["answer"]
    a = said(lambda r: r.update(warnings=["input: A: upper triangle mirrored to full Hermitian storage (auto)"],
                                hermitian_defect_a=1e-12))
    assert any("one triangle" in x for x in a["remarks"]) and any("Hermitian part" in x for x in a["remarks"])


def test_run_with_unknown_configuration():
    """A folder of the command line does not tell whether B was checked or the configuration asserted it."""
    a = said(lambda r: r.update(problem="generalized_definite"), options=None)
    assert a["completeness"] == "conditional" and "does not say whether" in a["not_proved"][0]
    assert said(options=None)["completeness"] == "proved"  # without B there is no such question


@pytest.mark.parametrize("options", [None, {"problem": "generalized_definite"}])
def test_a_proven_bound_of_b_is_enough(options):
    """The verdict states B >= b_bound diag(B) and where it is from; then nobody has to vouch for B."""
    def bound(value, source, performed=True):
        def change(r):
            r.update(problem="generalized_definite")
            r["verdict"] = {"performed": performed, "status": "proven", "b_bound": value, "b_bound_source": source}
        return said(change, options=options)["completeness"]
    # The reports of this test have their target's window and values; "verdict" adds only what is said about B.
    for source in ("diagonal", "dominance", "gershgorin", "incomplete_cholesky", "inertia_count"):
        assert bound(0.1, source) != "conditional", source
    for wrong in ((0.0, "diagonal"), (0.1, "estimate"), (None, "none"), (0.1, "inertia_count", False)):
        assert bound(*wrong) == "conditional", wrong


def test_values_not_exact_enough_for_hsolve():
    a = said(lambda r: (r.update(success=False), r.update(verdict={"performed": True, "reasons": ["ACC"]})))
    assert a["completeness"] != "proved" and any("value_tol" in x for x in a["next"])


def test_conditions_add_up():
    def both(r):
        r.update(problem="generalized_definite")
        r["certificate"].update(method="randomized", failure_probability=1e-12)
    a = said(both, options={"problem": "generalized_definite"})
    assert a["completeness"] == "conditional" and "very probable, not proved" in a["answer"]
    assert all(x.startswith(("If B is positive definite", "With the stated probability")) for x in a["proved"])
    a = said(lambda r: (both(r), r["certificate"].update(performed=False)), options={"problem": "generalized_definite"})
    assert a["completeness"] == "not_proved" and "If B is positive definite, each value" in a["answer"]


def test_interval_that_was_changed():
    asked = {"mode": "interval", "lower": 0.44, "upper": 0.56}
    a = said(target=asked)
    assert a["completeness"] == "proved" and "all eigenvalues in [0.44, 0.56]" in a["answer"] and not a["remarks"]
    assert a["failure_probability"] is None  # and not 0: rounding errors are measured, not bounded
    # A wider window: only the values in the interval that was asked are the answer.
    a = said(target={**asked, "lower": 0.46})
    assert a["completeness"] == "proved" and "the 2 listed values are all eigenvalues in [0.46, 0.56]" in a["answer"]
    assert a["listed"] == [0, 1] and "1 value of the run lies outside of [0.46, 0.56]" in a["remarks"][0]
    a = said(target={**asked, "lower": 0.4399999})   # the smallest gap is one
    assert a["completeness"] == "window_only" and "covers [0.44, 0.56] only" in a["not_proved"][0]
    # On which side of an end a value lies is known up to its error (1e-12), unless the count was made at this very end.
    for distance, edge in ((0.9e-12, 1), (1.2e-12, 0)):
        for lower in (0.45 - distance, 0.45 + distance):
            a = said(target={**asked, "lower": lower})
            assert a["completeness"] == "proved" and ("may lie just outside" in a["answer"]) == bool(edge)
            assert len(a["listed"]) == (3 if edge or lower < 0.45 else 2)
            assert ("On which side" in " ".join(a["not_proved"])) == bool(edge)
    a = said(lambda r: r["certificate"].update(lower=0.45), target={**asked, "lower": 0.45})
    assert a["completeness"] == "proved" and len(a["listed"]) == 3 and not a["not_proved"]
    # As written, the sentences must be true: no rounded ends.
    a = said(lambda r: (r["certificate"].update(lower=0.450000001, count_inertia=0, count_found=0), r.update(pairs=[]),
                        r["subspace"].update(groups=[])), target={"mode": "interval", "lower": 0.450000001, "upper": 0.450000002})
    assert a["answer"] == "Proved: [0.450000001, 0.450000002] contains no eigenvalue."


def test_error_that_rests_on_an_estimate():
    """Without a proof for lambda_min(B) the errors of the values are estimates; a random test found one 3 % too small."""
    def pencil(source):
        return lambda r: (r.update(problem="generalized_definite"), r["subspace"].update(b_min_source=source))
    for source in ("estimate", "something new", None):
        a = said(pencil(source))
        assert a["completeness"] == "proved" and "by an estimate that is not proved." in a["answer"]
        assert not any("is within" in x for x in a["proved"]) and any("subspace_bound" in x for x in a["remarks"])
        assert a["largest_value_error"] is None and a["largest_value_error_estimate"] > 0
    a = said(pencil("gershgorin"))
    assert "estimate" not in a["answer"] and any("is within" in x for x in a["proved"])


def test_a_large_spectrum_does_not_hide_a_nearer_one():
    """The rounding of the shift grows with the spectrum. What the count leaves open within it is said, however small a part
    of the distances it is: a random test found the second copy of a double eigenvalue nearer by 2e-9 of them, unsaid."""
    large = lambda r: r.update(scale=1e10, norm2_a=1e10)  # noqa: E731
    for d, level in ((1e-9, "proved"), (4e-6, "proved"), (1e-4, "not_proved")):  # a copy of 0.52 is not listed
        a = said(both(of_the_smallest, large), target={"mode": "nearest", "sigma": 0.485 + d, "k": 3})
        assert a["completeness"] == level and ("count as equal" in a["answer"]) == (level == "proved"), d
        assert level != "proved" or 2 * d <= a["ties_within"] <= 2.1 * d + 1e-11, (d, a["ties_within"])
    a = said(both(of_the_smallest, large), target={"mode": "nearest", "sigma": 0.485 + 1e-12, "k": 3})
    assert a["completeness"] == "proved" and a["ties_within"] is None

    # Nothing in the window is unlisted, but it ends before it is as far from sigma as the last listed value.
    def ends(upper):
        return both(large, lambda r: r["certificate"].update(upper=upper))
    a = said(ends(0.55 - 1e-7))
    assert a["completeness"] == "proved" and 1e-7 <= a["ties_within"] <= 1.1e-7 and "count as equal" in a["answer"]
    assert said(ends(0.55 - 1e-12))["ties_within"] is None and said(ends(0.56))["ties_within"] is None

    def one(r):
        r["pairs"], r["subspace"]["groups"] = r["pairs"][:1], r["subspace"]["groups"][:1]
        r["certificate"].update(count_inertia=1, count_found=1)
    a = said(both(ends(0.492 - 5e-6), one), target={"mode": "nearest", "sigma": 0.491, "k": 1})
    assert a["completeness"] == "not_proved" and "before the last listed one" in a["not_proved"][0]


def test_ties_next_to_sigma():
    """What counts as equal is a part of the distances, not of sigma. Until an independent review an allowance of 1e-6 sigma was
    accepted here at any distance; with levels 1e-5 apart at 1e4 it excused every choice."""
    value = good_report()["pairs"][0]["lambda_re"]

    def one(r):  # one of two equal eigenvalues, known to within 1e-10
        r["pairs"] = r["pairs"][:1]
        r["certificate"].update(count_inertia=2, count_found=2)
        r["subspace"]["groups"] = [{**r["subspace"]["groups"][0], "unreturned": 1, "lower": value - 1e-10, "upper": value + 1e-10,
                                    "residual": 1e-10, "orthogonality": 0.0}]
    for distance, level, clause in ((1e-3, "proved", False), (0.5e-6, "proved", True), (0.3e-6, "not_proved", False),
                                    (1e-8, "not_proved", False), (1e-14, "not_proved", False), (5e-15, "proved", True)):
        run = both(one, lambda r: r.update(sigma_requested=value + distance))
        a = said(run, target={"mode": "nearest", "sigma": value + distance, "k": 1})
        assert a["completeness"] == level and ("count as equal" in a["answer"]) == clause == bool(a["ties_within"]), distance
        if level == "not_proved":
            assert "not small against the distances" in a["not_proved"][0] and any("k = 2" in x for x in a["next"])
        elif clause:  # on sigma itself nothing can be nearer but for the error
            assert a["ties_within"] <= (4.1e-10 if distance > 1e-9 else 2.1e-10)


def levels_at_1e4(r):
    """Found by an independent review: A = 1e-3 tridiag(-1, 2, -1) + 1e4, sigma = 10000.002, k = 3. hsolve puts levels 1.6e-5 apart into
    one group, because it measures by the whole spectrum."""
    values = [10000.002007834379, 10000.00199216562, 10000.001976497368]
    r.update(scale=1e4, norm2_a=1e4, sigma_requested=10000.002)
    r["pairs"] = [{**r["pairs"][0], "lambda_re": x, "abs_residual": 8e-10} for x in values]
    r["certificate"].update(lower=10000.001968663952, upper=10000.002031336055, count_inertia=4, count_found=4)
    r["subspace"]["groups"] = [{"kind": "cluster", "pairs": [0, 1, 2], "dimension": 4, "unreturned": 1, "residual": 8e-10,
                                "lower": values[2] - 8e-10, "upper": 10000.0020235027, "orthogonality": 1e-15}]


def test_levels_that_are_close_compared_with_sigma():
    for sigma in (10000.0021, 10000.00201, 10000.0020001):  # none of the three nearest to the first one is listed
        a = said(levels_at_1e4, target={"mode": "nearest", "sigma": sigma, "k": 3}, options=None)
        assert a["completeness"] in ("window_only", "not_proved") and not a["covers"]
    a = said(levels_at_1e4, target={"mode": "nearest", "sigma": 10000.002, "k": 3})
    assert a["completeness"] == "not_proved" and "can be up to 4.8e-05 nearer to sigma" in a["not_proved"][0]
    assert a["next"][0].startswith("Solve again with k = 4") and "ties_within" in a and a["ties_within"] is None
    assert a["largest_value_error"] < 1e-9 and "within 8.1e-10" in a["answer"]


@pytest.mark.parametrize("shift", [1e4, -1e6])
def test_a_shift_of_the_spectrum_changes_no_level(shift):
    """What is proved depends on distances: A + shift I with sigma + shift is the same question. (Only values known to less
    than 1e-6 of sigma can lose by a smaller sigma: for these the limit is still a part of it, besides that of the distances.)"""
    def moved(run):
        def change(r):
            if run:
                run(r)
            for x in (*r["pairs"], *r["subspace"]["groups"], r["certificate"], r):
                for k in ("lambda_re", "lower", "upper", "sigma_requested"):
                    if isinstance(x.get(k), float):
                        x[k] += shift
            r["scale"] += abs(shift)
        return change
    for run in (None, one_more, of_the_smallest, of_the_largest, both(one_more, width(2e-7)), both(one_more, cut_last(4e-7)),
                both(one_more, cut_last(6e-5)), both(of_the_smallest, cut_last(1e-6))):
        for d in (0.0, 1e-7, 1e-5, 1e-3):
            for t in ({"mode": "nearest", "sigma": 0.5 + d, "k": 3}, {"mode": "smallest", "k": 3}, {"mode": "largest", "k": 3}):
                there = {**t, "sigma": t["sigma"] + shift} if "sigma" in t else t
                assert said(moved(run), target=there)["completeness"] == said(run, target=t)["completeness"], (run, t)


def test_how_far_the_target_may_reach_beyond_the_listed_ones():
    """The error of the values and the rounding of the shift, 7e-15 here; nothing that grows with sigma."""
    def level(run, by):  # a target that needs an interval longer than the known one by so much
        return said(run, target={"mode": "nearest", "sigma": 0.5 + by / 2, "k": 3})["completeness"]
    for error, by, good in ((0.0, 5e-15, True), (0.0, 1e-14, False), (1e-9, 0.9e-9, True), (1e-9, 1.1e-9, False),
                            (1e-7, 0.9e-7, True), (1e-7, 1.1e-7, False)):
        assert level(both(one_more, width(error)), by) == ("proved" if good else "not_proved"), (error, by)
    # Where all of the window is listed, only what the shift is rounded by.
    ends = both(width(1e-9), lambda r: r["certificate"].update(lower=0.45, upper=0.55))
    assert level(ends, 5e-15) == "proved" and level(ends, 1e-14) == level(ends, 0.9e-9) == "window_only"


def cut_last(size):
    """The group of the last value holds one more eigenvalue and is so wide; the values are known to within 1e-9."""
    def change(r):
        for g in r["subspace"]["groups"]:
            i = g["pairs"][0]
            x = r["pairs"][i]["lambda_re"]
            g.update(residual=1e-9, orthogonality=0.0, lower=x - 1e-9, upper=x + 1e-9)
            if i == len(r["pairs"]) - 1:
                g.update(unreturned=1, dimension=2, upper=x - 1e-9 + size)
    return change


def test_a_group_of_different_eigenvalues():
    """The one that is not listed may lie anywhere in the group."""
    near, small = {"mode": "nearest", "sigma": 0.5, "k": 3}, {"mode": "smallest", "k": 3}
    for size, distance, level in ((4.9e-7, 0.05, "proved"), (5.1e-7, 0.05, "not_proved"),  # 1e-6 of sigma, as before
                                  (0.9e-7, 1e-4, "proved"), (1.1e-7, 1e-4, "not_proved")):  # 1e-3 of the distance
        def run(r):
            one_more(r)
            for x, y in zip((r["pairs"][2], r["pairs"][0], r["pairs"][1]), (-1.0, 0.2, 0.4)):
                x["lambda_re"] = 0.5 + y * distance
            cut_last(size)(r)
        assert said(run, target=near)["completeness"] == level, (size, distance)
    for run, target in ((of_the_smallest, small), (of_the_largest, {"mode": "largest", "k": 3})):
        for size, level in ((3.9e-9, "proved"), (4.2e-9, "not_proved"), (1e-7, "not_proved"), (1e-3, "not_proved")):
            a = said(both(run, cut_last(size)), target=target)
            assert a["completeness"] == level, (target, size)
            assert level == "proved" or "than the last listed one" in a["not_proved"][0] and "k = 4" in a["next"][0]


def test_errors_of_the_values():
    r = good_report()
    r["subspace"]["groups"] = [{"kind": "cluster", "pairs": [0, 1, 2], "dimension": 3, "unreturned": 0, "lower": 0.44,
                                "upper": 0.53, "residual": 1e-9, "orthogonality": 1e-12}]
    assert max(agent_report.value_errors(r)) == pytest.approx(1e-9, rel=1e-3)  # not the width of the group
    r["subspace"]["groups"][0]["orthogonality"] = 0.5
    assert max(agent_report.value_errors(r)) == pytest.approx(0.08)
    r["problem"] = "generalized_indefinite"
    assert agent_report.value_errors(r) == [None] * 3


def test_cut_group_is_named():
    def cut(r):
        r["certificate"].update(count_inertia=5, count_found=5)
        r["subspace"]["groups"][2].update(dimension=3, unreturned=2)
    a = said(cut)
    assert a["completeness"] == "proved"
    assert "cuts a multiple eigenvalue" in a["remarks"][0] and "k = 5" in a["next"][0]


def test_errors_are_rounded_up():
    for x in (1.0, 1.23456e-7, 9.99e-3, 5e300, 2.5e-13, 0.1):
        assert float(agent_report._up(x)) >= x * (1 - 1e-12) and float(agent_report._up(x)) <= 1.11 * x


def test_every_error_code_has_advice():
    text = (_ROOT / "docs" / "PYTHON.md").read_text(encoding="utf-8")
    for code in ("invalid_input", "io", "not_hermitian", "unsupported", "factorization_failed", "singular",
                 "out_of_memory_budget", "not_converged", "internal"):
        assert code in text and agent_report.ADVICE[code][1]


# ---- One test per rule, on both sides of its limit.


def of_the_smallest(r):
    """The report of a run for the 3 smallest: the window is open below, and a 4th eigenvalue lies in it."""
    r["certificate"].update(lower=None, upper=0.6, count_inertia=4, count_found=4)
    order = sorted(range(3), key=lambda i: r["pairs"][i]["lambda_re"])
    r["pairs"] = [r["pairs"][i] for i in order]
    r["subspace"]["groups"] = [{**r["subspace"]["groups"][i], "pairs": [j]} for j, i in enumerate(order)]


def of_the_largest(r):
    of_the_smallest(r)
    r["certificate"].update(lower=0.4, upper=None)
    r["pairs"].reverse()
    r["subspace"]["groups"] = [{**g, "pairs": [2 - g["pairs"][0]]} for g in r["subspace"]["groups"]]


def one_more(r):
    """A 4th eigenvalue in the window that is not listed."""
    r["certificate"].update(count_inertia=4, count_found=4)


def width(size):
    """The values are known to within size."""
    return lambda r: [g.update(lower=r["pairs"][g["pairs"][0]]["lambda_re"] - size,
                               upper=r["pairs"][g["pairs"][0]]["lambda_re"] + size) for g in r["subspace"]["groups"]]


def both(*changes):
    return lambda r: [c(r) for c in changes]


def no_ends(r):
    """A window without ends that does not hold all 400: of an unknown kind of run."""
    r["certificate"].update(lower=None, upper=None)


@pytest.mark.parametrize("run, target, level, word", [
    # A run for the nearest that lists all of its window ...
    (None, {"mode": "nearest", "sigma": 0.51, "k": 3}, "window_only", "does not reach"),
    (None, {"mode": "nearest", "sigma": 0.495, "k": 3}, "proved", ""),
    (None, {"mode": "smallest", "k": 3}, "window_only", "no smaller one"),
    (None, {"mode": "largest", "k": 3}, "window_only", "no larger one"),
    (None, {"mode": "nearest", "sigma": 0.5, "k": 2}, "window_only", "3 values are listed, 2 were asked for"),
    (None, {"mode": "nearest", "sigma": 0.5, "k": 4}, "window_only", "only 3 of 4 values"),
    (None, {"mode": "interval", "lower": 0.5, "upper": 0.53}, "proved", ""),
    (None, {"mode": "interval", "lower": None, "upper": 0.53}, "window_only", "covers"),
    # ... and one that does not: only what lies nearer than the farthest listed one is known.
    (one_more, {"mode": "nearest", "sigma": 0.5, "k": 3}, "proved", ""),
    (one_more, {"mode": "nearest", "sigma": 0.501, "k": 3}, "not_proved", "1 counted eigenvalue is not listed"),
    (one_more, {"mode": "nearest", "sigma": 0.499, "k": 3}, "proved", ""),
    (one_more, {"mode": "interval", "lower": 0.451, "upper": 0.549}, "proved", ""),
    (one_more, {"mode": "interval", "lower": 0.45, "upper": 0.549}, "not_proved", "not listed"),
    (one_more, {"mode": "interval", "lower": 0.451, "upper": 0.551}, "not_proved", "not listed"),
    # Runs for the smallest and the largest.
    (of_the_smallest, {"mode": "smallest", "k": 3}, "proved", ""),
    (of_the_smallest, {"mode": "smallest", "k": 2}, "window_only", "2 were asked for"),
    (of_the_smallest, {"mode": "largest", "k": 3}, "window_only", "no larger one"),
    (of_the_smallest, {"mode": "nearest", "sigma": 0.4, "k": 3}, "proved", ""),
    (of_the_smallest, {"mode": "nearest", "sigma": 0.5, "k": 3}, "not_proved", "not listed"),
    (of_the_smallest, {"mode": "interval", "lower": None, "upper": 0.51}, "proved", ""),
    (of_the_smallest, {"mode": "interval", "lower": None, "upper": 0.52}, "not_proved", "not listed"),
    (of_the_smallest, {"mode": "interval", "lower": 0.51, "upper": None}, "window_only", "covers (-infinity, 0.6]"),
    (of_the_largest, {"mode": "largest", "k": 3}, "proved", ""),
    (of_the_largest, {"mode": "smallest", "k": 3}, "window_only", "no smaller one"),
    (of_the_largest, {"mode": "interval", "lower": 0.46, "upper": None}, "proved", ""),
    (of_the_largest, {"mode": "interval", "lower": 0.45, "upper": None}, "not_proved", "not listed"),
    (lambda r: (one_more(r), no_ends(r)), {"mode": "nearest", "sigma": 0.5, "k": 3}, "not_proved", "not listed"),
])
def test_only_the_region_of_the_run_is_proved(run, target, level, word):
    """explain_report takes any target: what is proved follows from the window, not from what is asked."""
    a = said(run, target=target, options=None)
    assert a["completeness"] == level, a
    assert word in " ".join(a["not_proved"]) and a["covers"] == (level == "proved")


def test_the_window_of_a_verdict_does_not_tell_the_target_of_the_run():
    """After a retry a nearest run can state a half-infinite window with eigenvalues that it does not list (1.2.0 states
    one only for smallest and largest). The report then says what the run was for; without that nothing is guessed."""
    own = {"mode": "nearest", "sigma": 0.5, "k": 3}

    def run(end, target=own):
        def change(r):
            r["certificate"].update(count_inertia=5, count_found=5, **{end: None})
            r.update(verdict={"passed": True}, **({"target": target} if target else {}))
        return change
    for end, mode, asked in (("lower", "smallest", {"lower": None, "upper": 0.51}),
                             ("upper", "largest", {"lower": 0.46, "upper": None})):
        for target in ({"mode": mode, "k": 3}, {"mode": "interval", **asked}):
            assert said(run(end), target=target, options=None)["completeness"] == "not_proved"
            assert said(run(end, None), target=target, options=None)["completeness"] == "not_proved"
            assert said(run(end, {"mode": mode, "k": 3}), target=target, options=None)["completeness"] == "proved"
        assert said(run(end), target=own, options=None)["completeness"] == "proved"
        assert said(run(end, None), target=own, options=None)["completeness"] == "not_proved"
        a = said(run(end), target=None, options=None)
        assert a["completeness"] == "window_only" and "no target was named" in a["not_proved"][0]


def test_a_listed_value_outside_of_the_window_is_not_one_of_those_counted():
    """The window of a verdict can end just before the last listed value (one of several equal ones). As many are counted
    as listed, but one of the counted ones is not listed: here one below 0.44."""
    own = {"mode": "nearest", "sigma": 0.48, "k": 3}

    def run(r, upper=0.52 - 1e-9, size=1e-8):
        r["certificate"].update(lower=None, upper=upper)
        r.update(verdict={"passed": True}, target=own, sigma_requested=0.48)
        width(size)(r)
        for p in r["pairs"]:
            p["abs_residual"] = size
    asked = {"mode": "interval", "lower": None, "upper": 0.51}
    for upper in (0.52 - 1e-9, 0.52 + 1e-9, 0.52 - 1e-3):
        a = said(lambda r: run(r, upper), target=asked, options=None)  # noqa: B023
        assert a["completeness"] == "not_proved" and "1 counted eigenvalue is not listed" in a["not_proved"][0]
    assert said(run, target=own, options=None)["completeness"] == "proved"
    assert said(lambda r: run(r, 0.53), target=asked, options=None)["completeness"] == "proved"
    # An interval that ends where the window ends: 0.52 is not part of the answer.
    for upper in (0.52 - 1e-3, 0.52 - 1e-7):
        def four(r):
            run(r, upper)  # noqa: B023
            r["certificate"].update(lower=0.44, count_inertia=2, count_found=2)
        a = said(four, target={"mode": "interval", "lower": 0.44, "upper": upper}, options=None)
        assert a["completeness"] == "proved" and len(a["listed"]) == 2, a
    # The ends of an interval are the run's own: what lies on one belongs to the window as counted.
    own = {"mode": "interval", "lower": 0.45, "upper": 0.52}
    a = said(lambda r: (run(r, 0.52), r["certificate"].update(lower=0.45)), target=own, options=None)
    assert a["completeness"] == "proved", a


def test_a_run_for_everything_answers_every_target():
    for n, level in ((3, "proved"), (4, "window_only")):
        for t in ({"mode": "smallest", "k": 3}, {"mode": "largest", "k": 3}, {"mode": "nearest", "sigma": 9.0, "k": 3},
                  {"mode": "interval", "lower": None, "upper": 0.5}):
            assert said(lambda r: r.update(n=n), target=t)["completeness"] == level

    def banded(count):  # 3 listed and those in the zero band are all
        return lambda r: (r.update(n=10, zero_modes_filtered=count), r["certificate"].update(
            note=f"zero band (-1e-07, 1e-07) excluded: {count} eigenvalue(s) by inertia"))
    assert said(banded(7), target={"mode": "smallest", "k": 3})["completeness"] == "proved"
    assert said(banded(6), target={"mode": "smallest", "k": 3})["completeness"] == "window_only"


def test_more_listed_than_counted():
    for count in (2, 1):
        a = said(lambda r: r["certificate"].update(count_inertia=count, count_found=count))
        assert a["completeness"] == "not_proved" and "more values are listed" in a["not_proved"][0]


def test_counted_but_not_found():
    for need, found in ((4, 3), (3, 4), (-1, 3), (True, 1)):
        a = said(lambda r: r["certificate"].update(count_inertia=need, count_found=found))
        assert a["completeness"] == "not_proved" and "incomplete" in a["not_proved"][0]


def test_unlisted_eigenvalues_in_an_interval():
    asked = {"mode": "interval", "lower": 0.44, "upper": 0.56}
    a = said(one_more, target=asked, options={"target": asked})
    assert a["completeness"] == "not_proved" and "1 counted eigenvalue is not listed" in a["not_proved"][0]


@pytest.mark.parametrize("run, target, size, distance", [
    (one_more, {"mode": "nearest", "sigma": 0.5, "k": 3}, 0.5, 0.05), (of_the_smallest, {"mode": "smallest", "k": 3}, 0.52, 0.52),
    (of_the_largest, {"mode": "largest", "k": 3}, 0.52, 0.45)])
def test_resolution_of_the_choice(run, target, size, distance):
    """Which eigenvalues are listed is decided when all are known to 1e-6; what counts as equal is said before that."""
    assert said(both(run, width(0.9e-6 * size)), target=target)["completeness"] == "proved"
    a = said(both(run, width(1.1e-6 * size)), target=target)
    assert a["completeness"] == "not_proved" and "known only to within" in a["not_proved"][0]
    assert said(width(1.1e-6 * size) if run is one_more else both(run, width(1.1e-6 * size), lambda r: (
        r["certificate"].update(count_inertia=3, count_found=3))), target=target)["completeness"] == "proved"  # none unlisted
    assert "count as equal" in said(both(run, width(0.6e-6 * distance)), target=target)["answer"]
    assert "count as equal" not in said(both(run, width(0.4e-6 * distance)), target=target)["answer"]


def test_an_estimated_error_may_be_much_larger():
    """lambda_min(B) was found up to 2e6 times too large by the estimate: the choice may then be 1500 times less sharp."""
    def pencil(source, size):
        return both(one_more, width(size), lambda r: (r.update(problem="generalized_definite"),
                                                      r["subspace"].update(b_min_source=source)))
    assert "count as equal" not in said(pencil("gershgorin", 1e-10))["answer"]
    assert "count as equal" in said(pencil("estimate", 1e-10))["answer"]
    assert said(pencil("gershgorin", 1e-7))["completeness"] == "proved"
    assert said(pencil("estimate", 1e-7))["completeness"] == "not_proved"
    for size, level in ((1e-9, "proved"), (1e-7, "not_proved")):  # 3e-6 and 3e-4 are more than 1e-6 and 1e-4 of 0.52
        a = said(both(of_the_smallest, pencil("estimate", size)), target={"mode": "smallest", "k": 3})
        assert a["completeness"] == level and ("values that differ by less than" in a["answer"]) == (level == "proved")


def test_values_must_be_known_to_1e_4():
    assert said(width(0.9e-4 * 0.52))["completeness"] == "proved"
    a = said(width(1.1e-4 * 0.52))
    assert a["completeness"] == "window_only" and "Only their number is certain" in a["not_proved"][0]


def test_penalty_limit():
    for factor, level in ((0.9e11, "proved"), (1.1e11, "not_proved")):
        assert said(lambda r: r.update(scale=factor * 0.5))["completeness"] == level
        assert said(both(of_the_smallest, lambda r: r.update(scale=factor * 0.5)),
                    target={"mode": "smallest", "k": 3})["completeness"] == "proved"  # only nearest is known to fail


def test_a_nearest_run_with_penalties_proves_no_other_target_either():
    asked = {"mode": "interval", "lower": 0.46, "upper": 0.54}
    assert said(one_more, target=asked)["completeness"] == "proved"
    assert said(both(one_more, lambda r: r.update(scale=1e12)), target=asked)["completeness"] == "not_proved"


def test_probability_limit():
    def run(p):
        return lambda r: r["certificate"].update(method="randomized", failure_probability=p, count_inertia=-1)
    a = said(run(1e-6))
    assert a["completeness"] == "probable" and "with probability up to 1e-06" in a["answer"]
    assert a["failure_probability"] == 1e-6
    a = said(run(1.1e-6))
    assert a["completeness"] == "not_proved" and "probability up to 1.1e-06" in a["not_proved"][0]
    assert "probability up to 1e-300" in said(run(0.0))["answer"]


@pytest.mark.parametrize("version, level", [("1.2.0", "proved"), ("1.10.0", "proved"), ("2.0.0-rc1", "proved"),
                                            ("1.1.9", "not_proved"), ("0.12.0", "not_proved"), ("", "not_proved")])
def test_older_versions(version, level):
    a = said(lambda r: r.update(version=version))
    assert a["completeness"] == level and (level == "proved" or "before 1.2.0" in a["not_proved"][0])


@pytest.mark.parametrize("note, known", [
    ("", True), ("8 slices", True), ("window is empty", True),
    ("4 slices; zero band (-7.3e-06, 7.3e-06) excluded: 600 eigenvalue(s) by inertia; nu(-7e-06) = 0 follows from equal "
     "counts around it; nu(0.1) = 600 follows from equal counts around it", True),
    ("endpoint inertia counted without null-pivot detection (dense cluster)", True),
    ("the counts at the ends are guesses", False), ("8 slices; one of them left out", False)])
def test_notes_of_the_certificate(note, known):
    a = said(lambda r: r["certificate"].update(note=note))
    assert a["completeness"] == ("proved" if known else "not_proved")
    assert known or "a note that is not known here" in a["not_proved"][0]


def test_a_group_at_the_end_that_is_not_counted_in_full():
    """smallest that ends in a large group of equal eigenvalues: count_inertia is what was asked for, not what is there."""
    def run(note, size=0.52):
        return lambda r: (of_the_smallest(r), r["certificate"].update(count_inertia=3, count_found=3, note=note))
    centre, target = "0.52", {"mode": "smallest", "k": 3}
    note = "cluster [0.51, 0.53] of 40 numerically equal eigenvalues (all in %s +- %s): 1 required"
    a = said(run(note % (centre, "1e-13")), target=target)
    assert a["completeness"] == "proved" and a["count_in_window"] == 42
    assert "contains exactly 42 eigenvalues" in a["proved"][0] and "lists 3 of them" in a["proved"][0]
    assert "any 1 of 40 eigenvalues" in a["remarks"][0]
    # The window is counted, but 39 eigenvalues in it are not listed.
    a = said(run(note % (centre, "1e-13")), target={"mode": "interval", "lower": None, "upper": 0.55})
    assert a["completeness"] == "not_proved" and "39 counted eigenvalues are not listed" in a["not_proved"][0]
    a = said(run(note % (centre, "1e-13")), target={"mode": "interval", "lower": None, "upper": 0.51})
    assert a["completeness"] == "proved" and len(a["listed"]) == 2
    a = said(run(note % (centre, "1e-3")), target=target)  # they need not be equal
    assert a["completeness"] == "not_proved"
    a = said(run("cluster [0.51, 0.53] of 40 numerically equal eigenvalues: 1 required"), target=target)
    assert a["completeness"] == "not_proved" and "unknown error" in a["not_proved"][0]
    # A verdict can leave the group out and end its window before it. Then none of the 40 was counted.
    a = said(lambda r: (run(note % (centre, "1e-13"))(r), r.update(verdict={"performed": True, "status": "narrower"}),
                        r["certificate"].update(upper=0.505, count_inertia=2, count_found=2)), target=target)
    assert a["count_in_window"] == 2 and a["completeness"] == "window_only"


def test_pairs_that_were_not_matched_with_the_eigenvalues():
    """hsolve 1.2.0, B with a condition of 2e12: the count of the window fits, but the pair that is not listed has a wrong
    value and hides a nearer eigenvalue. The report shows it only by a group that is the whole window."""
    def window(r):
        r["subspace"]["groups"] = [{"kind": "window", "pairs": [0, 1, 2], "dimension": r["certificate"]["count_found"],
                                    "unreturned": 0, "lower": 0.44, "upper": 0.56, "residual": 1e-12, "orthogonality": 1e-13}]
    assert said(window)["completeness"] == "proved"
    a = said(both(one_more, window))
    assert a["completeness"] == "not_proved" and "unknown error" in a["not_proved"][0]


def test_equally_near():
    """The path graph has the eigenvalues +-x: k = 1 lists one of the two."""
    a = said(both(one_more, width(1e-7)))  # not told apart: then it may also be nearer
    assert 2e-7 <= a["ties_within"] <= 2.1e-7 and "can be nearer than the last listed one, but by less than 2" in a["remarks"][0]
    assert "None is nearer" not in " ".join(a["remarks"])
    a = said(one_more)
    assert a["completeness"] == "proved" and "one can be equally near" in a["remarks"][0] and "k = 4" in a["remarks"][0]
    assert not said()["remarks"]


def test_matrices_that_are_not_hermitian():
    text = "input: %s: hermitian: relative defect %s <= hermitian_tol; A replaced by its Hermitian part (A + A^H)/2"
    for name in "AB":
        a = said(lambda r: r.update(warnings=[text % (name, "9e-11")]))
        assert a["completeness"] == "proved" and f"{name} in the file is not exactly Hermitian" in a["remarks"][0]
        a = said(lambda r: r.update(warnings=[text % (name, "0.0144")]))
        assert a["completeness"] == "not_proved" and f"the {name} of the file" in a["not_proved"][0]
        a = said(lambda r: r.update({f"hermitian_defect_{name.lower()}": 1.1e-10}))  # from the Python interface
        assert a["completeness"] == "not_proved"
        for change in (None, lambda r: r["certificate"].update(method="randomized", failure_probability=1e-12),
                       lambda r: r["subspace"].update(groups=[], b_min=None)):  # every sentence says of which matrix
            a = said(both(lambda r: r.update({"problem": "generalized_definite", f"hermitian_defect_{name.lower()}": 1e-3}),
                          change or (lambda r: None)), options={})
            for x in (a["answer"], *a["proved"]):
                assert f"(with the Hermitian part of {name} in place of the matrix in the file)" in x, x
    a = said(lambda r: r.update(hermitian_defect_a=1e-3))
    assert len(a["proved"]) == 1 and "of an eigenvalue (with the Hermitian part of A in place of" in a["proved"][0]
    assert said(lambda r: r.update(warnings=["A replaced by its Hermitian part, somehow"]))["completeness"] == "not_proved"


def test_pairs_that_were_not_accepted():
    def one(r):
        r["pairs"][1]["accepted"] = False
    a = said(one)
    assert a["completeness"] == "window_only" and "were not accepted" in a["not_proved"][0]
    a = said(both(one, lambda r: r.update(success=False)))
    assert "1 of the 3 listed pairs miss the tolerance" in " ".join(a["not_proved"])


def test_remarks_from_the_warnings():
    a = said(lambda r: r.update(warnings=["interval [0.5, 0.5] is narrower than the counts can tell: [0.4, 0.6] is solved and "
                                          "certified instead", "3 eigenvalues in (-1e-9, 1e-9) filtered: the "
                                          "factorizations do not tell them from zero"]))
    assert "The interval was widened: [0.4, 0.6] is solved" in " ".join(a["remarks"])
    assert any("may be small but not zero" in x for x in a["remarks"]) and "without zero_filter_tol" in a["next"][0]


def test_values_with_few_digits():
    """Small values next to large ones: the largest error alone would hide that they are hardly known."""
    def small(value, error):
        return lambda r: (r["pairs"][2].update(lambda_re=value), r["certificate"].update(lower=-1.0),
                          r["subspace"]["groups"][2].update(lower=value - error, upper=value + error))
    asked = {"mode": "interval", "lower": -1.0, "upper": 0.56}
    a = said(small(1e-6, 0.9e-10), target=asked)
    assert a["completeness"] == "proved" and not a["remarks"] and a["errors"][2] == pytest.approx(0.9e-10, rel=1e-3)
    a = said(small(1e-6, 1.1e-10), target=asked)
    assert a["completeness"] == "proved" and "1 listed value is known to fewer than 4 digits" in a["remarks"][0]
    a = said(small(1e-6, 1.1e-6), target=asked)
    assert "1 listed value cannot be told from zero" in a["remarks"][0]
    # The solver calls it a zero of the matrix: its own accuracy is that of the other values.
    zero = lambda r: r.update(verdict={"success": True, "accuracy": 1e-9, "zero_values": 1},
                              target={"mode": "interval", "lower": -1.0, "upper": 0.56})
    a = said(both(small(1e-15, 1e-16), zero), target=asked)
    assert "1 listed value is a zero for this matrix" in a["remarks"][0] and "fewer than 4" not in str(a["remarks"])
    a = said(both(small(1e-15, 1e-16), zero, lambda r: r["verdict"].update(accuracy=0.2)), target=asked)
    assert "1 listed value is known to fewer than 4 digits" in a["remarks"][0]
    a = said(both(small(1e-6, 1.1e-10), lambda r: r.update(scale=1e6)), target=asked)
    assert any("B x = mu A x" in x for x in a["next"])


def test_residual_bound_uses_b():
    r = good_report()
    r.update(problem="generalized_definite", norm2_a=0.0)
    r["subspace"].update(groups=[], b_min=1e-6)
    assert max(agent_report.value_errors(r)) == pytest.approx(8e-13 * 1e3)
    r.update(norm2_a=1.0)
    assert max(agent_report.value_errors(r)) == pytest.approx((8e-13 + 32 * 2 ** -53) * 1e3)
    r["subspace"].update(b_min=1.0, groups=[{"kind": "window", "pairs": [0, 1, 2], "dimension": 3, "unreturned": 0, "lower": 0.0,
                                             "upper": 1.0, "residual": 1e-9, "orthogonality": 1e-3}])
    assert max(agent_report.value_errors(r)) == pytest.approx(1e-3, rel=1e-3)  # vectors that are not quite orthogonal


# ------------------------------------------------------------------------------- inspect_matrix


def inspect(data: Path, **arguments) -> dict:
    return agent_tools.Toolbox([data]).call("inspect_matrix", arguments)


def test_inspect_describes(data):
    r = inspect(data, A="A.npz", sigma=9.0)
    assert r["A"]["shape"] == [60, 60] and r["A"]["nonzeros"] == 178 and r["A"]["scalars"] == "real"
    assert r["A"]["diagonal"] == {"positive": 60, "negative": 0, "zero": 0} and r["A"]["stored_triangle"] == "both"
    lo, hi = r["spectrum"]["all_eigenvalues_lie_in"]
    assert lo <= lap_values()[0] and hi >= lap_values()[-1] and hi < 4.01
    lo, hi = r["spectrum"]["smallest_eigenvalue_at_most"], r["spectrum"]["largest_eigenvalue_at_least"]
    assert lo == pytest.approx(lap_values()[0], abs=1e-9) and hi == pytest.approx(lap_values()[-1])
    assert any("outside the range" in f for f in r["findings"])
    assert inspect(data, A="dense.npy")["A"]["nonzeros"] == 178
    assert inspect(data, A="cplx.npz")["A"]["scalars"] == "complex"


def test_inspect_finds_the_traps(data):
    r = inspect(data, A="nonherm.npz")
    assert r["hermitian"] is False and "refuse" in r["answer"] and "completeness_can_be_proved" not in r
    r = inspect(data, A="lossy.npz")
    assert r["hermitian"] is False and any("complex symmetric" in f for f in r["findings"])
    r = inspect(data, A="upper.npz")
    assert r["A"]["stored_triangle"] == "upper" and r["hermitian"] is True and r["A"]["nonzeros"] == 178
    r = inspect(data, A="curl.npz")
    assert r["spectrum"]["zero_or_tiny_eigenvalues"] == 60 and any("null space" in f for f in r["findings"])
    r = inspect(data, A="penalty.npz")
    assert r["A"]["rows_above_1e6_median"] == 9 and any("Penalty" in h for h in r["next"])
    r = inspect(data, A="A.npz", B="Bindef.npz")
    assert r["B_positive_definite"] is False and r["completeness_can_be_proved"] is False
    assert "cannot prove" in r["answer"] and "spectrum" not in r and any("exchanged" in h for h in r["next"])
    assert not any("exchanged" in h for h in inspect(data, A="curl.npz", B="Bcurl.npz")["next"])  # A is singular
    assert inspect(data, A="A.npz", B="B.npz")["completeness_can_be_proved"] is True


@pytest.mark.parametrize("arguments, code, word", [
    ({"A": "broken.npz"}, "io", "cannot be read"), ({"A": "rect.npz"}, "invalid_input", "not square"),
    ({"A": "A.npz", "B": "small.npz"}, "invalid_input", "do not belong together"),
    ({"A": "Anpz.npz"}, "io", "similar names there: A.npz")])
def test_inspect_failures(data, arguments, code, word):
    with pytest.raises(agent_tools.ToolError) as e:
        inspect(data, **arguments)
    assert e.value.code == code and word in str(e.value)


@pytest.mark.parametrize("kind, index", [("csr", 1200), ("csc", 1200), ("csc", -5)])
def test_inspect_damaged_indices(tmp_path, kind, index):
    """SciPy loads such a file; using it would be a memory fault."""
    m = sp.identity(1000, format=kind)
    m.indices[3] = index
    sp.save_npz(tmp_path / "bad.npz", m)
    with pytest.raises(agent_tools.ToolError) as e:
        inspect(tmp_path, A="bad.npz")
    assert e.value.code == "io" and "indices" in e.value.message


def test_inspect_with_an_old_scipy(monkeypatch):
    monkeypatch.delattr(sp, "diags_array", raising=False)  # SciPy 1.11
    assert abs(agent_inspect.scaled(sp.csr_matrix(np.diag([4.0, 1e6]))) - sp.identity(2)).max() < 1e-15


def test_inspect_ill_conditioned_b(tmp_path):
    """The condition of B after scaling: hsolve proves a bound up to about 1e10."""
    sp.save_npz(tmp_path / "A.npz", sp.diags([np.arange(1.0, 41.0)], [0], format="csr"))
    for gap, proof in ((1e-6, True), (4e-9, True), (1e-12, False)):
        b = sp.block_diag([np.array([[1.0, 1.0 - gap], [1.0 - gap, 1.0]]), np.array([[1, .7, .7], [.7, 1, .7], [.7, .7, 1]]),
                           sp.identity(35)], format="csr")
        sp.save_npz(tmp_path / f"B{gap:g}.npz", b)
        r = inspect(tmp_path, A="A.npz", B=f"B{gap:g}.npz")
        assert (r["completeness_can_be_proved"] is not False) is proof, gap
        assert any('"problem": "generalized_definite"' in x for x in r["next"]) is (gap == 4e-9)


@pytest.mark.parametrize("defect, hermitian", [(0.9e-10, True), (1.1e-10, False)])
def test_inspect_uses_the_hermitian_limit_of_the_solver(tmp_path, defect, hermitian):
    a = lap().tolil()
    a[3, 4] += defect * scipy.sparse.linalg.norm(lap()) / math.sqrt(2)
    sp.save_npz(tmp_path / "A.npz", a.tocsr())
    assert inspect(tmp_path, A="A.npz")["hermitian"] is hermitian


def test_inspect_says_what_to_do_without_a_lower_bound(tmp_path):
    """K - 1000 M with a mass matrix that is not diagonal: no cheap lower bound of the spectrum exists."""
    k, m = lap(30) * 900.0, sp.diags([0.9, 2.0, 0.9], [-1, 0, 1], shape=(30, 30), format="csr") / 3
    sp.save_npz(tmp_path / "A.npz", sp.kronsum(k, k).tocsr() - 1000.0 * sp.kron(m, m, format="csr"))
    sp.save_npz(tmp_path / "B.npz", (sp.kron(m, m) + 0.05 * sp.kron(m, sp.identity(30))).tocsr())
    r = inspect(tmp_path, A="A.npz", B="B.npz")
    assert "all_eigenvalues_lie_in" not in r["spectrum"] and any("[null, X]" in h for h in r["next"])


def test_inspect_bounds_and_triangles(tmp_path, data):
    b = sp.load_npz(data / "B.npz")
    for sign in (1, -1):  # the bound of A is divided by the largest or the smallest value of B, as its sign asks
        sp.save_npz(tmp_path / "A.npz", (sign * lap() + sign * 1.0 * sp.identity(60)).tocsr())
        w = scipy.linalg.eigvalsh(sign * (lap().toarray() + np.eye(60)), b.toarray())
        sp.save_npz(tmp_path / "B.npz", b)
        lo, hi = inspect(tmp_path, A="A.npz", B="B.npz")["spectrum"]["all_eigenvalues_lie_in"]
        assert lo <= w[0] and w[-1] <= hi and lo > 2 * w[0] - 5 and hi < 2 * w[-1] + 5
    # One triangle of a complex matrix: the other one is its conjugate.
    phase = sp.diags(np.exp(1j * np.arange(60)))
    sp.save_npz(tmp_path / "U.npz", sp.triu(phase @ lap() @ phase.conj(), format="csr"))
    r = inspect(tmp_path, A="U.npz")
    assert r["hermitian"] is True and r["A"]["stored_triangle"] == "upper"
    assert r["spectrum"]["smallest_eigenvalue_at_most"] == pytest.approx(lap_values()[0], abs=1e-9)
    assert r["spectrum"]["largest_eigenvalue_at_least"] == pytest.approx(lap_values()[-1], abs=1e-9)


def test_inspect_estimates_for_a_larger_matrix(tmp_path):
    sp.save_npz(tmp_path / "A.npz", curl_like(700))
    sp.save_npz(tmp_path / "B.npz", sp.diags([0.24, 1.0, 0.24], [-1, 0, 1], shape=(2100, 2100), format="csr") +
                sp.diags([0.27, 0.27], [-9, 9], shape=(2100, 2100), format="csr"))
    r = inspect(tmp_path, A="A.npz")
    assert 1200 < r["spectrum"]["zero_or_tiny_eigenvalues"] < 1600 and "estimates" in r["spectrum"]["counts_are"]
    r = inspect(tmp_path, A="A.npz", B="B.npz")
    assert r["B_positive_definite"] is False  # 1 - 0.48 - 0.54 < 0, not visible in the diagonal


# ----------------------------------------------------------------------- solve, explain, check


@needs_exe
def test_solve_targets(client, data):
    values = lap_values()
    r = client.tool("solve", A="A.npz", sigma=1.0, k=4)
    assert r["success"] and r["completeness"] == "proved" and r["eigenvalues_total"] == 4
    assert np.sort(r["eigenvalues"]) == pytest.approx(np.sort(values[np.argsort(abs(values - 1))[:4]]), abs=1e-10)
    assert (Path(r["folder"]) / "eigenvectors.npy").is_file() and Path(r["folder"]).parent.name == "hsolve-runs"
    assert not list(Path(r["folder"]).glob("scratch*"))
    r = client.tool("solve", A="A.npz", interval=[0, 1], max_values=3)
    n = int((values <= 1).sum())
    assert r["completeness"] == "proved" and r["eigenvalues_total"] == n and len(r["eigenvalues"]) == 3
    assert f"Only the first 3 of {n}" in r["eigenvalues_note"]
    r = client.tool("solve", A="A.npz", interval=[5, 6])
    assert r["completeness"] == "proved" and "contains no eigenvalue" in r["answer"]
    r = client.tool("solve", A="cplx.npz", largest=2)
    assert r["eigenvalues"] == pytest.approx(values[::-1][:2], abs=1e-10)
    r = client.tool("solve", A="A.npz", B="B.npz", smallest=2)
    assert r["completeness"] == "proved" and r["problem"]["problem"] == "generalized_definite"
    r = client.tool("solve", A="upper.npz", smallest=1)
    assert any("one triangle" in x for x in r["remarks"])
    r = client.tool("solve", A="double.npz", sigma=float(values[5]) + 1e-4, k=1)
    assert r["completeness"] == "proved" and any("cuts a multiple" in x for x in r["remarks"])


@needs_exe
def test_solve_without_proof(client):
    r = client.tool("solve", A="A.npz", B="Bindef.npz", sigma=1.0, k=3)
    assert r["success"] and r["completeness"] == "not_proved" and r["answer"].startswith("NOT proved")
    assert "count_in_window" not in r and "basis" not in r
    r = client.tool("solve", A="A.npz", sigma=1.0, k=3, certificate="off")
    assert r["completeness"] == "not_proved" and "switched off" in " ".join(r["not_proved"])
    r = client.tool("solve", A="A.npz", sigma=1.0, k=3, certificate="randomized")
    assert r["completeness"] == "probable" and "not proved" in r["answer"]
    r = client.tool("solve", A="penalty.npz", sigma=1.0, k=3)
    assert r["completeness"] == "not_proved"
    r = client.tool("solve", A="A.npz", B="B.npz", sigma=1.0, k=3, config={"problem": "generalized_definite"})
    assert r["completeness"] == "proved"  # a declared type does not replace the proof of a bound
    r = client.tool("solve", A="A.npz", sigma=1.0, k=3, config={"value_tol": 1e-3})
    assert r["completeness"] == "proved"
    # Whatever hsolve finds out about lambda_min(B): an error that rests on an estimate is not called a bound.
    for bound in ("auto", "on"):
        r = client.tool("solve", A="A.npz", B="Bblocks.npz", largest=3, config={"subspace_bound": bound})
        source = json.loads((Path(r["folder"]) / "report.json").read_text())["subspace"]["b_min_source"]
        assert source == ("estimate" if bound == "auto" else "inertia_count") and r["completeness"] == "proved"
        assert ("largest_value_error_estimate" in r) == ("an estimate that is not proved" in r["answer"]) == (bound == "auto")
    r = client.tool("solve", A="A.npz", sigma=1.0, k=3, tol=1e-19)
    assert r["success"] is False and r["completeness"] == "not_proved" and "exit code 1" in r["answer"]
    r = client.tool("solve", A="curl.npz", sigma=1.0, k=3, zero_filter_tol=1e-8)  # the window does not reach zero
    assert r["completeness"] == "proved" and "zero band" not in r["answer"]
    r = client.tool("solve", A="curl.npz", sigma=0, k=3)  # three of 60 zeros
    assert r["completeness"] == "not_proved" and "zero_filter_tol" in " ".join(r["next"])
    r = client.tool("solve", A="curl.npz", smallest=3)
    assert r["completeness"] == "not_proved" and any("any 3 of 60" in x for x in r["remarks"])
    r = client.tool("solve", A="curl.npz", sigma=0, k=3, zero_filter_tol=1e-8)
    assert r["completeness"] == "proved" and "outside the zero band" in r["answer"]
    assert "60 eigenvalues left out" in r["remarks"][0]


@needs_exe
@pytest.mark.parametrize("arguments, code", [
    ({"A": "nonherm.npz", "sigma": 1, "k": 1}, "not_hermitian"), ({"A": "broken.npz", "sigma": 1, "k": 1}, "io"),
    ({"A": "A.npz", "sigma": 1, "k": 100}, "invalid_input"), ({"A": "rect.npz", "sigma": 1, "k": 1}, "invalid_input"),
    ({"A": "A.npz", "B": "small.npz", "sigma": 1, "k": 1}, "invalid_input"),
    ({"A": "A.npz", "B": "Bindef.npz", "interval": [0, 1]}, "unsupported"),
    ({"A": "A.npz", "sigma": 1, "k": 1, "memory_budget_gb": 1e-6}, "out_of_memory_budget")])
def test_solve_refusals(data, arguments, code):
    status, r = call("solve", arguments, "--root", str(data))
    assert status == 2 and r["error"] == code and r["next"] and r["answer"].startswith("No result.")
    assert "eigenvalues" not in r and Path(r["folder"]).is_dir()
    status, again = call("explain_report", {"folder": r["folder"]}, "--root", str(data))
    assert status == 2 and again["error"] == code and again["message"] == r["message"]


@pytest.mark.parametrize("script, code", [
    ("[ \"$(ulimit -c)\" = 0 ] && kill -SEGV $$; exit 2", "killed"),  # and no core file
    ("echo 'hsolve: error: std::bad_alloc' >&2; exit 2", "crashed"),
    ("echo 'hsolve: error [singular]: x' >&2; exit 2", "singular"),
    ("printf 'hsolve: error [io]: a\\nhsolve: error [singular]: b\\n' >&2; exit 2", "io"), ("exit 0", "crashed"), ("exit 77", "crashed"),
    ("yes | head -c 30000000; exit 2", "crashed"), ("echo '{}' > \"$8/report.json\"", "io"), ("exec sleep 60", "time_limit")])
def test_solver_that_misbehaves(data, tmp_path, script, code):
    env = stand_in(tmp_path, script)
    c = Client("--root", str(data), "--root", str(tmp_path), env=env)
    arguments = {"A": "A.npz", "B": "B.npz", "sigma": 1, "k": 1, "out": str(tmp_path / "run"), "time_limit_s": 1.5}
    r = c.tool("solve", **arguments)
    assert r["error"] == code and "eigenvalues" not in r and r["answer"].startswith("No result.")
    assert len(json.dumps(r)) < 5000
    assert c.close() == 0


def test_no_program(data, tmp_path):
    status, r = call("solve", {"A": "A.npz", "smallest": 1, "out": str(tmp_path / "x")}, "--root", str(data), "--root",
                     str(tmp_path), env={"HSOLVE": "/nonexistent"})
    assert status == 2 and r["error"] == "no_program" and not (tmp_path / "x").exists()


def two_calls(data, tmp_path, env, first: dict, second: dict, *options: str) -> list[dict]:
    """Both messages in one write: the calls run side by side."""
    c = Client("--root", str(data), "--root", str(tmp_path), *options, env=env)
    lines = [json.dumps({"jsonrpc": "2.0", "id": i, "method": "tools/call", "params": {
        "_meta": META, "name": "solve", "arguments": a}}) + "\n" for i, a in (("a", first), ("b", second))]
    c.raw("".join(lines).encode())
    answers = [c.answer(i)["result"]["structuredContent"] for i in "ab"]
    assert c.close() == 0
    return answers


def test_one_folder_for_one_run(data, tmp_path):
    """Two calls with the same new folder: exactly one may have it, and its answer is that of its own target."""
    env = fake_solver(tmp_path, range(60))
    c = Client("--root", str(data), "--root", str(tmp_path), "--jobs", "2", env=env)
    for i in range(12):
        lines = [json.dumps({"jsonrpc": "2.0", "id": f"{i}{t}", "method": "tools/call", "params": {
            "_meta": META, "name": "solve", "arguments": {"A": "A.npz", t: 3, "out": str(tmp_path / f"r{i}")}}}) + "\n"
            for t in ("smallest", "largest")]
        c.raw("".join(lines).encode())
        answers = [c.answer(f"{i}{t}")["result"]["structuredContent"] for t in ("smallest", "largest")]
        good = [a for a in answers if "error" not in a]
        assert len(good) == 1 and "another call uses it" in next(a for a in answers if "error" in a)["message"]
        assert good[0]["eigenvalues"] == ([0, 1, 2] if good[0]["target"]["mode"] == "smallest" else [59, 58, 57])
    assert c.close() == 0
    # Whatever mixed the files: a folder whose two records differ says nothing.
    config = tmp_path / "r0" / "config.json"
    config.write_text(config.read_text().replace('"k": 3', '"k": 2'))
    with pytest.raises(agent_tools.ToolError, match="files of two runs"):
        agent_tools.Toolbox([tmp_path]).call("explain_report", {"folder": "r0"})


def by_hand(env: dict, folder: Path, **target) -> None:
    """The program on the command line, without the solve tool."""
    config = folder.parent / "by_hand.json"
    config.write_text(json.dumps({"target": target}))
    folder.mkdir(exist_ok=True)
    subprocess.run([env["HSOLVE"], "--config", str(config), "--out", str(folder)], check=True)


def test_files_of_another_run(data, tmp_path):
    """Found by an independent review: a run of the command line on another matrix into the folder of a solve, or files copied from one,
    were explained as the proved answer for the matrix of the solve."""
    root, tools = ("--root", str(data), "--root", str(tmp_path)), agent_tools.Toolbox([data, tmp_path])
    env, results = fake_solver(tmp_path, range(60)), ("report.json", "eigenvalues.npy", "config.json")
    call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r")}, *root, env=env)
    call("solve", {"A": "A.npz", "smallest": 3, "threads": 1, "out": str(tmp_path / "same")}, *root, env=env)
    assert tools.call("explain_report", {"folder": "r"})["completeness"] == "proved"
    other = fake_solver(tmp_path, [x + 0.25 for x in range(60)])
    kept = {name: (tmp_path / "r" / name).read_bytes() for name in results}
    by_hand(other, tmp_path / "r", mode="smallest", k=3)
    with pytest.raises(agent_tools.ToolError) as e:
        tools.call("explain_report", {"folder": "r"})
    assert e.value.code == "io" and str(data / "A.npz") in e.value.message and "report.json, eigenvalues.npy are not" in e.value.message
    changed = {name: (tmp_path / "r" / name).read_bytes() for name in results[:2]}
    changed["config.json"] = (tmp_path / "same" / "config.json").read_bytes()  # the same target
    for names in itertools.chain.from_iterable(itertools.combinations(results, n) for n in (1, 2, 3)):
        for name in results:
            (tmp_path / "r" / name).write_bytes(changed[name] if name in names else kept[name])
        with pytest.raises(agent_tools.ToolError, match="files of two runs"):
            tools.call("explain_report", {"folder": "r"})
    for name in results:
        (tmp_path / "r" / name).write_bytes(kept[name])
    assert tools.call("explain_report", {"folder": "r"})["eigenvalues"] == [0, 1, 2]
    (tmp_path / "r" / "config.json").unlink()
    with pytest.raises(agent_tools.ToolError, match="config.json is not"):
        tools.call("explain_report", {"folder": "r"})


def test_every_answer_names_its_matrices(data, tmp_path):
    root, env = ("--root", str(data), "--root", str(tmp_path)), fake_solver(tmp_path, range(60))
    for name in "AB":
        (tmp_path / f"{name}1.npz").write_bytes((data / f"{name}.npz").read_bytes())
    status, r = call("solve", {"A": "A1.npz", "B": "B1.npz", "smallest": 3, "out": str(tmp_path / "r")}, *root, env=env)
    assert r["A"] == str(tmp_path / "A1.npz") and r["B"] == str(tmp_path / "B1.npz") and r["finished"][:2] == "20"
    assert "changed" not in r["answer"] and not any("changed" in x for x in r["remarks"])
    tools, a = agent_tools.Toolbox([data, tmp_path]), tmp_path / "A1.npz"
    assert {k: v for k, v in tools.call("explain_report", {"folder": "r"}).items()} == r
    # Written anew after the run: the old answer is not about the new file.
    sp.save_npz(a, lap() + 7 * sp.identity(60, format="csr"))
    r = tools.call("explain_report", {"folder": "r"})
    assert r["completeness"] == "proved" and "But the file of A has changed since the run began" in r["answer"]
    assert "The file of A has changed since the run began: the answer does not hold" in r["remarks"][0]
    a.unlink()
    (tmp_path / "B1.npz").touch()
    r = tools.call("explain_report", {"folder": "r"})
    assert "the file of A is gone and the file of B has changed" in r["answer"]
    # A matrix that this server may not look at.
    status, r = call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "s")}, *root, env=env)
    assert r["B"] is None
    r = agent_tools.Toolbox([tmp_path]).call("explain_report", {"folder": "s"})
    assert "is not known" in r["remarks"][0] and "changed" not in r["answer"]
    # The command line records no matrix.
    by_hand(env, tmp_path / "c", mode="smallest", k=3)
    r = tools.call("explain_report", {"folder": "c", "smallest": 3})
    assert r["completeness"] == "proved" and r["A"] == "not recorded" and r["B"] is None
    assert "does not say which matrix files were solved" in r["remarks"][0] and r["finished"] in r["remarks"][0]


def test_a_damaged_record_of_the_run(data, tmp_path):
    env = fake_solver(tmp_path, range(60))
    call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r")}, "--root", str(data), "--root", str(tmp_path), env=env)
    tools, run = agent_tools.Toolbox([data, tmp_path]), tmp_path / "r" / "run.json"
    good = json.loads(run.read_text())
    for key in good:
        for value in (None, 5, "x", [], {}, True, "absent"):
            record = {k: v for k, v in good.items() if k != key or value != "absent"}
            run.write_text(json.dumps(record if value == "absent" else {**good, key: value}))
            try:
                r = tools.call("explain_report", {"folder": "r"})
                assert r["completeness"] == "window_only" or key not in ("target", "solver_target", "files", "ended"), (key, value)
            except agent_tools.ToolError as e:
                assert e.code in ("io", "crashed", "refused"), (key, value)
    for ended, fields in (("time_limit", {"attempts": 5}), ("time_limit", {"attempts": [5]}), ("time_limit", {"seconds": "x"})):
        run.write_text(json.dumps({**good, "ended": ended, **fields}))
        with pytest.raises(agent_tools.ToolError, match="is damaged"):
            tools.call("explain_report", {"folder": "r"})
    run.write_text("")  # another call is just claiming the folder
    with pytest.raises(agent_tools.ToolError, match="has not ended"):
        tools.call("explain_report", {"folder": "r"})
    run.write_text(json.dumps(good))
    report = json.loads((tmp_path / "r" / "report.json").read_text())
    by_hand(env, tmp_path / "c", mode="smallest", k=3)
    for change in ({"schema_version": 2}, {"solver": "eigsh"}):
        (tmp_path / "c" / "report.json").write_text(json.dumps({**report, **change}))
        with pytest.raises(agent_tools.ToolError, match="not a report of hsolve in a known version"):
            tools.call("explain_report", {"folder": "c", "smallest": 3})


def test_no_run_inside_of_the_folder_of_another(data, tmp_path):
    """The outer run deletes its scratch files and old certificates: a finished result in there was gone."""
    env, root = fake_solver(tmp_path, range(60)), ("--root", str(data), "--root", str(tmp_path))
    call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r")}, *root, env=env)
    for inside in ("claim", "scratch", "x/y"):
        status, r = call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r" / inside)}, *root, env=env)
        assert status == 2 and r["error"] == "refused" and "the folder of another run" in r["message"]
        assert not (tmp_path / "r" / inside).exists()
    space = agent_tools.Workspace([tmp_path])
    # The outer folder is claimed just after the first look: the inner call looks again and gives up its own.
    (tmp_path / "s").mkdir()
    look = space._refuse_inside_a_run

    def slow(folder):
        look(folder)
        (tmp_path / "s" / "run.json").exists() or space._claim(tmp_path / "s")
    space._refuse_inside_a_run = slow
    with pytest.raises(agent_tools.ToolError, match="another run"):
        space.new_folder("s/claim")
    assert not list((tmp_path / "s" / "claim").iterdir())
    # A run.json of another program is no obstacle.
    (tmp_path / "t").mkdir()
    (tmp_path / "t" / "run.json").write_text('{"name": "mesh"}')
    assert agent_tools.Workspace([tmp_path]).new_folder("t/x").is_dir()


def test_folder_of_a_run_that_has_not_ended(data, tmp_path):
    env = fake_solver(tmp_path, range(60))
    status, r = call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r")}, "--root", str(data), "--root",
                     str(tmp_path), env=env)
    assert status == 0 and r["completeness"] == "proved"
    tools, run = agent_tools.Toolbox([tmp_path]), tmp_path / "r" / "run.json"
    record = json.loads(run.read_text())
    for ended, word in ((None, "has not ended"), ("time_limit", "stopped after"), ("cancelled", "was cancelled")):
        run.write_text(json.dumps({**record, "ended": ended}))
        with pytest.raises(agent_tools.ToolError, match=word):
            tools.call("explain_report", {"folder": "r"})  # there is a report.json, perhaps of an earlier attempt
    run.write_text(json.dumps(record))
    assert tools.call("explain_report", {"folder": "r", "smallest": 3})["completeness"] == "proved"
    with pytest.raises(agent_tools.ToolError, match="the run had the target"):
        tools.call("explain_report", {"folder": "r", "smallest": 2})


@pytest.mark.parametrize("interval, runs", [
    ([None, 4.5], ["smallest 16"]), ([None, -1], ["smallest 16"]), ([None, 40.5], ["smallest 16", "smallest None"]),
    ([None, 59.5], ["smallest 16", "smallest None"]), ([None, 1e9], ["smallest 16", "smallest None"]),
    ([55.5, None], ["largest 16"]), ([20.5, None], ["largest 16", "largest None"])])
def test_interval_with_an_open_end(data, tmp_path, interval, runs):
    lo, hi = (x if x is not None else sign * math.inf for x, sign in zip(interval, (-1, 1)))
    env, out = fake_solver(tmp_path, range(60)), tmp_path / "run"
    status, r = call("solve", {"A": "A.npz", "interval": interval, "out": str(out), "max_values": 1000}, "--root", str(data),
                     "--root", str(tmp_path), env=env)
    want = [x for x in range(60) if lo <= x <= hi]
    assert status == 0 and r["completeness"] == "proved" and sorted(r["eigenvalues"]) == want == sorted(set(want)), r
    assert r["eigenvalues_total"] == len(want) and r["target"] == {"mode": "interval", "lower": interval[0], "upper": interval[1]}
    assert ("contains no eigenvalue" if not want else "are all eigenvalues in ") in r["answer"]
    assert ("(-infinity, " if interval[0] is None else ", infinity)") in r["answer"]
    log = [line.split()[1:] for line in (tmp_path / "log").read_text().splitlines()]
    assert len(log) == len(runs) and all(a == b.split()[0] and b.split()[1] in ("None", k) for (a, k), b in zip(log, runs))
    assert int(log[-1][1]) <= 60 and len(json.loads((out / "run.json").read_text()).get("attempts", [])) == len(log) - 1
    status, again = call("explain_report", {"folder": str(out), "max_values": 1000}, "--root", str(data), "--root",
                         str(tmp_path))
    assert {k: again[k] for k in ("answer", "eigenvalues", "remarks")} == {k: r[k] for k in ("answer", "eigenvalues", "remarks")}


def test_open_interval_that_is_not_finished(data, tmp_path):
    """Time runs out after the first attempt: no numbers, but what is known."""
    env = fake_solver(tmp_path, range(60), delay=1.0)
    status, r = call("solve", {"A": "A.npz", "interval": [None, 50], "out": str(tmp_path / "r"), "time_limit_s": 1.9}, "--root",
                     str(data), "--root", str(tmp_path), env=env)
    assert status == 2 and r["error"] == "time_limit" and "eigenvalues" not in r
    # 16 were found, all of them inside. Whether there are more is not known at this point.
    assert "holds at least 16 eigenvalues" in r["message"] and not (tmp_path / "r" / "report.json").exists()
    # Only what the count of that attempt proves: nothing without one, nor when B is positive definite by assertion only.
    box, target = agent_tools.Toolbox([tmp_path]), {"mode": "interval", "lower": None, "upper": 50.0}
    for upper, change, more, proves in ((50.0, None, {}, 16), (14.5, None, {}, None), (50.0, "screening", {}, 0),
                                        (50.0, None, {"problem": "generalized_definite"}, 0)):
        folder, r = tmp_path / "attempt", good_report()
        folder.mkdir(exist_ok=True)
        r.update(n=60, pairs=[{**r["pairs"][0], "lambda_re": float(x)} for x in range(16)])
        r["certificate"].update(lower=None, upper=15.5, count_inertia=16, count_found=16)
        if change:
            r["certificate"].update(method="randomized", rigorous=False, failure_probability=1e-3)
        r["subspace"]["groups"] = []
        (folder / "report.json").write_text(json.dumps(r))
        got = box._more(folder, {**target, "upper": upper}, {"target": {"mode": "smallest", "k": 16}, **more}, 60)
        assert got is None if proves is None else got[1] == proves, (upper, change, more, got)


def test_a_certificate_that_fails_ends_the_search(data, tmp_path):
    env = fake_solver(tmp_path, range(60), problem="generalized_indefinite")
    status, r = call("solve", {"A": "A.npz", "interval": [None, 50], "out": str(tmp_path / "r")}, "--root", str(data), "--root",
                     str(tmp_path), env=env)
    assert r["completeness"] == "not_proved" and len((tmp_path / "log").read_text().splitlines()) == 1


@pytest.mark.parametrize("name, write", [
    ("A.npz", lambda p, m: sp.save_npz(p, m)), ("A.npy", lambda p, m: np.save(p, m.toarray())),
    ("A.mtx", lambda p, m: p.write_text("%%MatrixMarket matrix coordinate real general\n% x\n\n37 37 1\n1 1 1.0\n"))])
def test_order_of_a_matrix_file(tmp_path, name, write):
    write(tmp_path / name, lap(37))
    assert agent_tools.matrix_order(tmp_path / name) == 37
    (tmp_path / name).write_bytes(b"x" + (tmp_path / name).read_bytes()[:40])
    assert agent_tools.matrix_order(tmp_path / name) is None


def test_progress_grows(data, tmp_path):
    """The time spent waiting counts too: the protocol demands values that grow."""
    env = stand_in(tmp_path, "sleep 7; exit 3")
    c = Client("--root", str(data), "--root", str(tmp_path), env=env)
    for i in (1, 2):
        c.send("tools/call", {"name": "solve", "arguments": {"A": "A.npz", "smallest": 1}, "_meta": {"progressToken": i}}, i)
    for i in (1, 2):
        assert c.answer(i)["result"]["isError"]
    told = [[m["params"] for m in c.waiting if m.get("method") == "notifications/progress"
             and m["params"]["progressToken"] == i] for i in (1, 2)]
    values = [[p["progress"] for p in t] for t in told]
    assert all(v and v == sorted(set(v)) for v in values)
    late = [i for i in (0, 1) if "waiting" in told[i][0]["message"]]  # either of them may be the first
    assert len(late) == 1 and values[late[0]][-1] > 7
    c.close()


def test_limits_of_the_server(data, tmp_path):
    env = fake_solver(tmp_path, range(60), delay=0.4)
    root = ("--root", str(data), "--root", str(tmp_path))
    # Memory: more than the server allows is refused; a run without a number gets the limit through the environment.
    status, r = call("solve", {"A": "A.npz", "smallest": 1, "memory_budget_gb": 2.1}, *root, "--memory-gb", "2", env=env)
    assert status == 2 and "above this server's limit of 2 GiB" in r["message"]
    status, r = call("solve", {"A": "A.npz", "smallest": 1, "memory_budget_gb": 1.9}, *root, "--memory-gb", "2", env=env)
    assert status == 0
    assert agent_tools.Toolbox([data], memory_gb=2.0)._environment()["HSOLVE_MEMORY_LIMIT_GB"] == "2.0"
    # Threads: at most those of the server.
    for asked, want in ((None, 3), (0, 3), (2, 2), (5, 3)):
        out = tmp_path / f"threads{asked}"
        call("solve", {"A": "A.npz", "smallest": 1, "threads": asked, "out": str(out)}, *root, "--threads", "3", env=env)
        assert json.loads((out / "config.json").read_text())["threads"] == want
    # One solve at a time, or as many as --jobs says.
    for jobs, apart in ((1, True), (2, False)):
        (tmp_path / "log").unlink()
        two_calls(data, tmp_path, env, {"A": "A.npz", "smallest": 1}, {"A": "A.npz", "smallest": 1}, "--jobs", str(jobs))
        a, b = (float(line.split()[0]) for line in (tmp_path / "log").read_text().splitlines())
        assert (b - a > 0.39) == apart


def test_order_of_the_values(data, tmp_path):
    env, root = fake_solver(tmp_path, range(60)), ("--root", str(data), "--root", str(tmp_path))
    for target, order, values in (({"largest": 3}, "descending", [59, 58, 57]), ({"smallest": 3}, "ascending", [0, 1, 2]),
                                  ({"sigma": 9.9, "k": 3}, "by distance from sigma", [10, 9, 11]),
                                  ({"interval": [3.5, 6.5]}, "ascending", [4, 5, 6]),
                                  ({"interval": [56.5, None]}, "descending", [59, 58, 57])):
        status, r = call("solve", {"A": "A.npz", **target}, *root, env=env)
        assert status == 0 and r["order"] == order and r["eigenvalues"] == values
        assert len(r["eigenvalue_errors"]) == 3 and all(0 < e < 1e-9 for e in r["eigenvalue_errors"])
        # A folder without run.json: the target that is asked decides.
        (Path(r["folder"]) / "run.json").unlink()
        status, r = call("explain_report", {"folder": r["folder"], "sigma": values[-1] + 0.0, "k": 3}, *root)
        assert r["order"] == "by distance from sigma" and r["eigenvalues"][0] == values[-1]
        if "interval" not in target and "sigma" not in target:
            status, r = call("explain_report", {"folder": r["folder"], **target}, *root)
            assert r["completeness"] == "proved" and r["order"] == order and r["eigenvalues"] == values


def test_a_folder_without_the_record_of_the_run(data, tmp_path):
    """As the command line leaves it: nothing vouches for B, and the values must be those of the report."""
    env, root = fake_solver(tmp_path, range(60), problem="generalized_definite"), ("--root", str(data), "--root", str(tmp_path))
    status, r = call("solve", {"A": "A.npz", "B": "B.npz", "smallest": 3, "out": str(tmp_path / "r")}, *root, env=env)
    assert status == 0 and r["completeness"] == "proved"
    (tmp_path / "r" / "run.json").unlink()
    tools = agent_tools.Toolbox([tmp_path])
    r = tools.call("explain_report", {"folder": "r", "smallest": 3})
    assert r["completeness"] == "conditional" and "does not say whether hsolve checked it" in " ".join(r["not_proved"])
    np.save(tmp_path / "r" / "eigenvalues.npy", np.array([0.0, 1.0, 2.0 + 1e-15 * 4]))
    with pytest.raises(agent_tools.ToolError, match="different eigenvalues"):
        tools.call("explain_report", {"folder": "r", "smallest": 3})


def test_a_certificate_that_was_not_exported(data, tmp_path):
    env = fake_solver(tmp_path, range(60), certificate_export={"written": False, "note": "the disk is full"})
    status, r = call("solve", {"A": "A.npz", "smallest": 1}, "--root", str(data), "--root", str(tmp_path), env=env)
    assert r["certificate_export"].startswith("NOT written") and "was not exported: the disk is full" in " ".join(r["remarks"])


@needs_exe
def test_units(data):
    f = agent_tools.lambda_to_frequency(1.0, "mm")
    assert f == pytest.approx(299.792458 / (2 * math.pi))
    status, r = call("solve", {"A": "A.npz", "frequency_ghz": f, "length_unit": "mm", "k": 2}, "--root", str(data))
    assert status == 0 and r["target"]["sigma"] == pytest.approx(1.0)
    assert "only if the eigenvalue of these matrices is k0^2" in r["remarks"][0]
    assert r["frequencies_ghz"][0] == pytest.approx(f * math.sqrt(r["eigenvalues"][0]))
    status, r = call("solve", {"A": "A.npz", "frequency_ghz": [f / 2, f], "length_unit": "mm"}, "--root", str(data))
    assert status == 0 and r["target"]["lower"] == pytest.approx(0.25) and r["target"]["upper"] == pytest.approx(1.0)


@needs_exe
def test_explain_a_folder_of_the_command_line(data, tmp_path):
    out = tmp_path / "cli"
    subprocess.run([str(_EXE), "--A", str(data / "A.npz"), "--sigma", "1", "--k", "3", "--out", str(out), "-q"], check=True)
    root = ("--root", str(tmp_path))
    status, r = call("explain_report", {"folder": "cli"}, *root)
    assert status == 0 and r["completeness"] == "window_only" and "no target was named" in " ".join(r["not_proved"])
    status, r = call("explain_report", {"folder": "cli", "sigma": 1, "k": 3}, *root)
    assert status == 0 and r["completeness"] == "proved" and "not checked again" in r["source"]
    subprocess.run([str(_EXE), "--A", str(data / "A.npz"), "--B", str(data / "B.npz"), "--smallest", "2", "--out",
                    str(tmp_path / "pencil"), "-q"], check=True)
    status, r = call("explain_report", {"folder": "pencil", "smallest": 2}, *root)
    assert r["completeness"] == "proved"  # the report names the proven bound of B
    status, r = call("explain_report", {"folder": "cli", "sigma": 1.4, "k": 3}, *root)  # not the target of that run
    assert r["completeness"] == "window_only"
    values = np.load(out / "eigenvalues.npy")
    np.save(out / "eigenvalues.npy", values * 1.01)
    status, r = call("explain_report", {"folder": "cli"}, *root)
    assert status == 2 and "different eigenvalues" in r["message"]


@needs_exe
def test_certificate_check(data, tmp_path):
    root = ("--root", str(data), "--root", str(tmp_path))
    env = {"HSOLVE_HSCHECK": ""}
    status, r = call("solve", {"A": "A.npz", "B": "B.npz", "sigma": 1, "k": 3, "export_certificate": True,
                               "out": str(tmp_path / "run")}, *root)
    assert status == 0 and r["certificate_export"].endswith("claim")
    check = {"claim": r["folder"], "A": "A.npz", "B": "B.npz"}
    status, r = call("check_certificate", check, *root, env=env)
    assert status == 0 and r["checker"] == "check_claim" and r["result"] == "consistent"
    assert "NOT a proof" in r["answer"] and r["proves"].startswith("Nothing")
    status, r = call("check_certificate", {**check, "A": "cplx.npz"}, *root, env=env)
    assert status == 1 and r["passed"] is False and "FAILED" in r["answer"] and r["proves"] == "Nothing."
    status, r = call("check_certificate", {**check, "A": "broken.npz"}, *root, env=env)
    assert status == 2 and "checked nothing" in r["message"] and "result" not in r
    status, r = call("check_certificate", {**check, "checker": "hscheck"}, *root, env=env)
    assert status == 2 and "HSOLVE_HSCHECK" in r["message"]
    status, r = call("check_certificate", {**check, "claim": str(data)}, *root, env=env)
    assert status == 2 and "no complete certificate" in r["message"]
    # A stand-in for hscheck: the exit status decides, and the target goes along.
    p = tmp_path / "hscheck"
    for lines, code, good in (("verified: the claim holds\\nproved     the 3 nearest ...", 0, True),
                              ("not verified: x\\nreason     the pencil is too close", 1, False),
                              ("verified: but crashed", 101, False), ("not verified", 0, False), ("", 0, False)):
        p.write_text(f"#!/bin/sh\necho \"$@\" > {tmp_path}/arguments\nprintf '{lines}\\n'\nexit {code}\n")
        p.chmod(0o755)
        status, r = call("check_certificate", check, *root, env={"HSOLVE_HSCHECK": str(p)})
        assert (status == 0) == good and r["checker"] == "hscheck" and r["passed"] is good
        assert ("3 nearest" in r["answer"]) == good and ("Do not claim a proof" in r["answer"]) != good
        assert "--config" in (tmp_path / "arguments").read_text()


def claim_folder(folder: Path, windows: int, **config) -> Path:
    """What a run with an exported certificate leaves behind, as far as the caller of hscheck looks at it."""
    names = [""] if windows == 1 else [f"window{i + 1}" for i in range(windows)]
    for name in names:
        (folder / "claim" / name).mkdir(parents=True)
        (folder / "claim" / name / "claim.json").write_text("{}")
    (folder / "config.json").write_text(json.dumps({"target": {"mode": "smallest", "k": 2}, **config}))
    (folder / "run.json").write_text(json.dumps({"tool": "hsolve solve", "ended": "0"}))
    return folder


def hscheck(folder: Path, bad: str = "nothing") -> dict:
    """A stand-in for hscheck that says which claim it saw and whether it got the target."""
    p = folder / "hscheck-stand-in"
    p.write_text(f"""#!/bin/sh
case "$*" in *{bad}*) echo "not verified"; echo "reason     too close in $4"; exit 1;; esac
echo "verified: the claim holds"
case "$*" in *--config*) echo "proved     the 2 smallest eigenvalues are listed";; esac
echo "proved     the count of $4 is right"
""")
    p.chmod(0o755)
    return {"HSOLVE_HSCHECK": str(p)}


NOT_THE_TARGET = "The target of the run was NOT part of this check"


def test_hscheck_checks_the_target_only_when_it_can(data, tmp_path):
    root, env = ("--root", str(data), "--root", str(tmp_path)), hscheck(tmp_path, "window2")

    def check(folder):
        return call("check_certificate", {"claim": str(folder), "A": "A.npz"}, *root, env=env)
    # One window, no zero band: the target goes along.
    status, r = check(claim_folder(tmp_path / "one", 1))
    assert status == 0 and "The 2 smallest" in r["answer"] and NOT_THE_TARGET not in r["answer"]
    assert r["target_checked"] == {"mode": "smallest", "k": 2} and len(r["results"]) == 1
    for off in (-1, None):
        status, r = check(claim_folder(tmp_path / f"off{off}", 1, zero_filter_tol=off))
        assert r["target_checked"]
    # hscheck knows no zero band, so with one it can only check the windows.
    status, r = check(claim_folder(tmp_path / "band", 1, zero_filter_tol=0))
    assert status == 0 and NOT_THE_TARGET in r["answer"] and "each side of the zero band" in r["answer"]
    assert r["target_checked"] is None and "smallest" not in r["answer"]
    # Several windows: every one must hold, and none of them alone is the target.
    status, r = check(claim_folder(tmp_path / "two", 2))
    assert status == 1 and r["passed"] is False and r["result"] == "not verified" and "Do not claim a proof" in r["answer"]
    assert [w["verified"] for w in r["results"]] == [True, False] and "window2" in r["answer"] and r["proves"] == "Nothing."
    env = hscheck(tmp_path)
    status, r = check(tmp_path / "two")
    assert status == 0 and NOT_THE_TARGET in r["answer"] and "zero band" not in r["answer"] and r["target_checked"] is None
    assert [w["verified"] for w in r["results"]] == [True, True]


@needs_exe
def test_the_whole_way_with_open_ends(data, tmp_path):
    """solve with an interval that is open on one side, with the real solver, against a dense one."""
    a, b = sp.load_npz(data / "A.npz"), sp.load_npz(data / "B.npz")
    sp.save_npz(tmp_path / "S.npz", (a - 1.7 * b).tocsr())
    w = scipy.linalg.eigvalsh((a - 1.7 * b).toarray(), b.toarray())
    root = ("--root", str(data), "--root", str(tmp_path))
    for ends in ((None, 0.0), (float(w[-1]) - 0.4, None), (None, float(w[-1]) + 1.0), (None, float(w[0]) - 1e-3),
                 (float(w[20] + w[21]) / 2, None)):
        lo, hi = -math.inf if ends[0] is None else ends[0], math.inf if ends[1] is None else ends[1]
        status, r = call("solve", {"A": "S.npz", "B": "B.npz", "interval": ends, "max_values": 100}, *root)
        assert status == 0 and r["completeness"] == "proved", (ends, r)
        want = w[(w >= lo) & (w <= hi)]
        assert len(r["eigenvalues"]) == len(want) and np.allclose(np.sort(r["eigenvalues"]), want, rtol=0, atol=1e-10)
        again = call("explain_report", {"folder": r["folder"], "max_values": 100}, *root)[1]
        assert again["answer"] == r["answer"] and again["eigenvalues"] == r["eigenvalues"]


@needs_exe
def test_folders_of_the_command_line_prove_only_their_own_target(data, tmp_path):
    """Every run explained with every target; what is called proved is compared with the whole spectrum."""
    w, root, levels = lap_values(), ("--root", str(tmp_path)), {}
    runs = {"smallest": ["--smallest", "5"], "largest": ["--largest", "5"], "nearest": ["--sigma", "1", "--k", "5"],
            "interval": ["--interval", "0.9", "1.3"], "narrow": ["--interval", f"{w[7] - 1e-3}", f"{w[7] + 1e-3}"]}
    listed = {}
    for name, options in runs.items():
        subprocess.run([str(_EXE), "--A", str(data / "A.npz"), *options, "--out", str(tmp_path / name), "-q"], check=True)
        listed[name] = np.sort(np.load(tmp_path / name / "eigenvalues.npy"))
    tools = agent_tools.Toolbox([tmp_path])
    targets = [{m: k} for m in ("smallest", "largest") for k in (1, 2, 3, 5, 6)]
    targets += [{"sigma": c, "k": k} for c in (0, 0.2, 0.95, 1, 1.05, 2, 3.9) for k in (1, 2, 3, 5, 6)]
    targets += [{"interval": x} for x in ([0.9, 1.3], [1.0, 1.1], [0.5, 1.0], [None, 0.01], [None, 0.5], [3.99, None], [2, 2.5])]
    for name in runs:
        for t in targets:
            r = tools.call("explain_report", {"folder": name, **t})
            level = levels[name, json.dumps(t)] = r["completeness"]
            assert level in ("proved", "window_only", "not_proved") and ("Proved: " in r["answer"]) == (level == "proved")
            if level != "proved":
                continue
            if "interval" in t:
                lo, hi = (x if x is not None else s * math.inf for x, s in zip(t["interval"], (-1, 1)))
                want = w[(w >= lo) & (w <= hi)]
            else:
                key = {"smallest": w, "largest": -w}.get(next(iter(t)), abs(w - t.get("sigma", 0)))
                want = w[np.argsort(key)[:next(iter(t.values())) if "sigma" not in t else t["k"]]]
            got = np.sort(r["eigenvalues"])
            assert len(got) == len(want) and np.allclose(got, np.sort(want), rtol=0, atol=1e-10), (name, t)
    assert levels["smallest", '{"smallest": 5}'] == levels["largest", '{"largest": 5}'] == "proved"
    assert levels["nearest", '{"sigma": 1, "k": 5}'] == levels["interval", '{"interval": [0.9, 1.3]}'] == "proved"
    assert levels["interval", '{"interval": [1.0, 1.1]}'] == levels["smallest", '{"interval": [null, 0.01]}'] == "proved"
    assert levels["smallest", '{"largest": 5}'] != "proved" != levels["nearest", '{"smallest": 5}']


@needs_exe
def test_the_hermitian_part_of_a_real_run(data, tmp_path):
    """Through solve such a matrix is refused; a folder of the command line may come from a larger hermitian_tol."""
    a = lap().tolil()
    a[3, 40] = 0.5
    sp.save_npz(tmp_path / "N.npz", a.tocsr())
    a = lap().tolil()
    a[3, 4] += 1e-10  # a relative defect of about 5e-11: accepted by default, but to be mentioned
    sp.save_npz(tmp_path / "T.npz", a.tocsr())
    config = tmp_path / "c.json"
    config.write_text(json.dumps({"target": {"mode": "nearest", "sigma": 1.0, "k": 3}, "hermitian_tol": 1.0}))
    tools = agent_tools.Toolbox([tmp_path])
    for name, level in (("N", "not_proved"), ("T", "proved")):
        subprocess.run([str(_EXE), "--A", str(tmp_path / f"{name}.npz"), "--config", str(config), "--out",
                        str(tmp_path / f"run{name}"), "-q"], check=True)
        r = tools.call("explain_report", {"folder": f"run{name}", "sigma": 1, "k": 3})
        assert r["completeness"] == level and "Hermitian part" in " ".join(r["remarks"]), r
        assert ("in place of the matrix in the file" in r["answer"]) == (name == "N")
    status, r = call("solve", {"A": "N.npz", "sigma": 1, "k": 3}, "--root", str(tmp_path))
    assert status == 2 and r["error"] == "not_hermitian"


@needs_exe
def test_close_levels_far_from_zero(tmp_path, monkeypatch):
    """Levels 1.6e-5 apart at 1e4, and the folder of a command-line run asked for another sigma: an independent review got
    "Proved" for three values of which none was among the three nearest."""
    monkeypatch.setenv("HSOLVE", str(_EXE))
    n = 400
    sp.save_npz(tmp_path / "A.npz", (1e-3 * lap(n) + 1e4 * sp.identity(n)).tocsr())
    w = 1e4 + 1e-3 * lap_values(n)
    subprocess.run([str(_EXE), "--A", str(tmp_path / "A.npz"), "--sigma", "10000.002", "--k", "3", "--out", str(tmp_path / "o"),
                    "-q"], check=True)
    tools = agent_tools.Toolbox([tmp_path])
    for sigma in np.r_[10000.0021, 10000.002 + np.linspace(-1e-4, 1e-4, 41)]:
        r = tools.call("explain_report", {"folder": "o", "sigma": float(sigma), "k": 3})
        right = np.allclose(np.sort(r["eigenvalues"]), np.sort(w[np.argsort(abs(w - sigma))[:3]]), rtol=0, atol=2e-9)
        assert right or r["completeness"] in ("window_only", "not_proved"), (sigma, r["answer"])
    # The advice leads to a proof.
    r = tools.call("solve", {"A": "A.npz", "sigma": 10000.002, "k": 3})
    assert r["completeness"] == "not_proved" and "k = 4" in " ".join(r["next"])
    r = tools.call("solve", {"A": "A.npz", "sigma": 10000.002, "k": 4})
    assert r["completeness"] == "proved" and "count as equal" not in r["answer"]


@needs_exe
def test_a_run_of_the_command_line_into_the_folder_of_a_solve(data, tmp_path, monkeypatch):
    monkeypatch.setenv("HSOLVE", str(_EXE))
    tools = agent_tools.Toolbox([data, tmp_path])
    sp.save_npz(tmp_path / "A1.npz", lap() + sp.identity(60, format="csr"))
    tools.call("solve", {"A": "A.npz", "smallest": 3, "out": str(tmp_path / "r")})
    command = [str(_EXE), "--A", str(tmp_path / "A1.npz"), "--out", str(tmp_path / "r"), "-q", "--smallest"]
    assert subprocess.run([*command, "100"], capture_output=True).returncode == 2  # an error leaves the files of the solve
    r = tools.call("explain_report", {"folder": "r"})
    assert r["completeness"] == "proved" and r["A"] == str(data / "A.npz")
    subprocess.run([*command, "3"], check=True)
    with pytest.raises(agent_tools.ToolError, match="files of two runs"):
        tools.call("explain_report", {"folder": "r"})


@needs_exe
def test_two_real_runs_with_one_folder(data, tmp_path):
    w = lap_values()
    for i in range(5):
        c = {"A": "A.npz", "out": str(tmp_path / f"r{i}")}
        answers = two_calls(data, tmp_path, {}, {**c, "smallest": 3}, {**c, "largest": 3}, "--jobs", "2")
        good = [a for a in answers if "error" not in a]
        assert len(good) == 1 and [a["error"] for a in answers if "error" in a] == ["refused"]
        want = w[:3] if good[0]["target"]["mode"] == "smallest" else w[-3:]
        assert good[0]["completeness"] == "proved" and np.allclose(np.sort(good[0]["eigenvalues"]), want, atol=1e-10)


def test_too_many_calls(data, tmp_path):
    """The 17th call at the same time is refused, and the others are answered."""
    env = stand_in(tmp_path, "sleep 0.5; exit 3")
    c = Client("--root", str(data), "--root", str(tmp_path), "--jobs", "16", env=env)
    c.raw("".join(json.dumps({"jsonrpc": "2.0", "id": i, "method": "tools/call", "params": {
        "_meta": META, "name": "solve", "arguments": {"A": "A.npz", "smallest": 1}}}) + "\n" for i in range(17)).encode())
    errors = [c.answer(i)["result"]["structuredContent"]["error"] for i in range(17)]
    assert errors[16] == "refused" and "refused" not in errors[:16]
    assert c.tool("inspect_matrix", A="A.npz")["hermitian"] is True  # there is room again
    assert c.close() == 0


def test_text_that_is_not_unicode(client):
    """A lone surrogate in a request comes back in the message: the answer must still be text that UTF-8 can hold."""
    for arguments in ({"A": "x\ud800.npz"}, {"A": "A.npz", "\ud800": 1}):
        r = client.tool("inspect_matrix", **arguments)
        assert "error" in r and "\\ud800" in r["message"] and json.dumps(r, ensure_ascii=False).encode()
    assert client.tool("inspect_matrix", A="A.npz")["hermitian"] is True


def test_only_answers_reach_the_client(data):
    """What a library prints goes to stderr, and a call that ends after it was cancelled is not answered."""
    c = Client(str(data), server=[sys.executable, "-c", f"""
import sys
sys.path.insert(0, {str(_SOURCES)!r})
import mcp_server
def call(self, name, arguments, call):
    print("noise", flush=True)
    if arguments["A"] == "late":
        call.cancelled.set()
    return {{"answer": arguments["A"]}}
mcp_server.Toolbox.call = call
sys.exit(mcp_server.main(["--root", sys.argv[1]]))"""])
    for i in ("late", "good"):
        c.send("tools/call", {"name": "solve", "arguments": {"A": i}}, i)
    assert c.answer("good", 10)["result"]["structuredContent"] == {"answer": "good"}
    assert c.request("tools/list", timeout=10)["result"] and not any(m.get("id") == "late" for m in c.waiting)
    assert c.close() == 0


def test_call_from_the_command_line(data):
    status, r = call("inspect_matrix", {"A": "A.npz"}, cwd=data)  # without --root: the current folder
    assert status == 0 and r["hermitian"] is True
    status, r = call("inspect_matrix", {"A": "../A.npz"}, cwd=data)
    assert status == 2 and "outside" in r["message"]
    r = subprocess.run([*_SERVER, "call", "inspect_matrix", "-"], input='{"A": "A.npz"}', capture_output=True, text=True,
                       cwd=data)
    assert r.returncode == 0
    for bad in (["call", "nope", "{}"], ["call", "solve", "{"], ["call", "solve", "[]"], ["call"], ["x"]):
        r = subprocess.run([*_SERVER, *bad], capture_output=True, text=True, cwd=data)
        assert r.returncode == 2 and r.stderr and not r.stdout
    r = subprocess.run([*_SERVER, "tools"], capture_output=True, text=True)
    assert [t["name"] for t in json.loads(r.stdout)] == [t["name"] for t in agent_tools.TOOLS]
