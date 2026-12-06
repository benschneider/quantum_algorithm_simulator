"""Serve the local experiment and save one browser's six randomized blocks."""

import csv
import gzip
import json
from pathlib import Path
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import random
import sys
import time
from taguchi_map_wasm import fixture, ROOT

HERE = Path(__file__).parent
BLOCKS = 6


def design(seed=37771):
    with open(ROOT / "wasm_matrix.csv") as f:
        cases = {int(r["id"]): r for r in csv.DictReader(f) if r["mult"] == "1.1"}
    assert len(cases) == 108
    stamps = {}
    with gzip.open(ROOT / "wasm_raw.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            k = int(r["id"]), int(r["method"])
            value = [int(r["choice"]), int(r["payload"]), r["digest"]]
            assert stamps.setdefault(k, value) == value
    fixtures = {
        i: dict(
            id=i,
            shots=int(r["shots"]),
            kib=int(r["kib"]),
            rank=int(r["rank"]),
            fixture=fixture(r),
            expected=[stamps[i, arm] for arm in (5, 6)],
        )
        for i, r in cases.items()
    }
    orders = []
    for b in range(BLOCKS):
        ids = list(fixtures)
        random.Random(seed + b).shuffle(ids)
        orders.append(ids)
    return dict(fixtures=fixtures, orders=orders)


def serve(wasm, dest, seed=37771):
    files = {
        "/": ("text/html", (HERE / "browser_map.html").read_bytes()),
        "/worker.js": ("text/javascript", (HERE / "browser_map.js").read_bytes()),
        "/map.wasm": ("application/wasm", wasm.read_bytes()),
        "/cases": ("application/json", json.dumps(design(seed)).encode()),
    }
    results = []

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def reply(self, kind, body):
            self.send_response(200)
            for k, v in [
                ("Content-Type", kind),
                ("Cross-Origin-Opener-Policy", "same-origin"),
                ("Cross-Origin-Embedder-Policy", "require-corp"),
                ("Cache-Control", "no-store"),
                ("Content-Length", str(len(body))),
            ]:
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.headers.get("Host") != host or self.path not in files:
                return self.send_error(404)
            self.reply(*files[self.path])

        def do_POST(self):
            n = int(self.headers.get("Content-Length", "0"))
            if (
                self.path != "/result"
                or self.headers.get("Origin") != "http://" + host
                or not 0 < n < 1000000
            ):
                return self.send_error(403)
            d = json.loads(self.rfile.read(n))
            if "error" not in d and (
                d.get("block") != len(results) or len(d.get("rows", [])) != 1080
            ):
                return self.send_error(400)
            results.append(d)
            print({k: v for k, v in d.items() if k != "rows"}, flush=True)
            self.reply("text/plain", b"ok")

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        host = f"127.0.0.1:{server.server_port}"
        print("http://" + host + "/", flush=True)
        server.timeout = 1
        deadline = time.monotonic() + 900
        while len(results) < BLOCKS:
            server.handle_request()
            if results and "error" in results[-1]:
                raise RuntimeError(results[-1])
            if time.monotonic() > deadline:
                raise TimeoutError()
    with gzip.open(dest, "wt") as f:
        json.dump(results, f)


if __name__ == "__main__":
    serve(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        int(sys.argv[3]) if len(sys.argv) > 3 else 37771,
    )
