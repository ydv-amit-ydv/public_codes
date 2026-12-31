#!/usr/bin/env python3
"""Speed check. Fills a running server with complete games and times every move,
from the moment it is sent until ALL players at that table have the new state.

    python server.py --port 5099 &
    python tests/bench.py --port 5099 --games 50
"""
from gevent import monkey

monkey.patch_all()
import argparse
import json
import os
import random
import socket
import sys
import time
from pathlib import Path

import gevent

sys.path.insert(0, str(Path(__file__).parent.parent))
from board import LINKS


class Browser:
    def __init__(self, host, port):
        self.s = socket.create_connection((host, port))
        self.s.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        self.s.sendall(f"GET /ws HTTP/1.1\r\nHost: {host}\r\nUpgrade: websocket\r\nConnection: Upgrade\r\n"
                       "Sec-WebSocket-Key: dGhlIHNhbXBsZSBub25jZQ==\r\nSec-WebSocket-Version: 13\r\n\r\n".encode())
        self.f = self.s.makefile("rb")
        while self.f.readline() != b"\r\n":
            pass

    def send(self, **m):
        d = json.dumps(m).encode()
        mask = os.urandom(4)
        self.s.sendall(bytes((0x81, 0x80 | len(d))) + mask + bytes(c ^ mask[i % 4] for i, c in enumerate(d)))

    def until(self, test):
        while True:
            op, n = self.f.read(2)
            if n == 126:
                n = int.from_bytes(self.f.read(2), "big")
            body = self.f.read(n)
            if op == 0x89:      # answer pings, or the server hangs up on us
                self.s.sendall(b"\x8a\x80\0\0\0\0")
            if op == 0x81:
                m = json.loads(body)
                if m["t"] == "err":
                    raise RuntimeError(m["m"])
                if test(m):
                    return m


def table(a, times, sizes):
    ps = [Browser(a.host, a.port) for _ in range(4)]
    ps[0].send(t="create", name="P0", public=False)
    code = ps[0].until(lambda m: m["t"] == "you")["code"]
    for i, p in enumerate(ps[1:], 1):
        p.send(t="join", name=f"P{i}", code=code)
        p.until(lambda m: m["t"] == "you")
    ps[0].send(t="wantx", id=1)
    ps[0].send(t="start")
    views = [p.until(lambda m: m["t"] == "s" and m["g"]) for p in ps]
    done = lambda g: (len(g["log"]), g["round"], g["turn"], sum(q[3] for q in g["pawns"]))
    while views[0]["g"]["turn"] != "over" and time.perf_counter() < a.end:
        g = views[0]["g"]
        busy = {q[1] for q in g["pawns"]}
        if g["turn"] == "x":
            who, move = 0, {"to": random.choice(list(LINKS[g["x"]]["t"] - busy) or [0]), "k": "t"}
            if not move["to"]:
                break
        else:
            picks = [(i, to, k) for i, q in enumerate(g["pawns"]) if not q[3] for j, k in enumerate("tbu")
                     if q[2] < 0 or g["wallets"][q[2]][j] for to in LINKS[q[1]][k] - busy]
            i, to, k = random.choice(picks)
            who, move = g["pawns"][i][0] - 1 if g["pawns"][i][0] else 1, {"p": i, "to": to, "k": k}
        before = done(g)
        gevent.sleep(random.random() * 2 * a.think)
        t0 = time.perf_counter()
        ps[who].send(t="mv", **move)
        views = [p.until(lambda m: m["t"] == "s" and done(m["g"]) != before) for p in ps]
        times.append(time.perf_counter() - t0)
        sizes.append(len(json.dumps(views[1], separators=(",", ":"))))
    for p in ps:
        p.s.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=5050)
    ap.add_argument("--games", type=int, default=50)
    ap.add_argument("--think", type=float, default=0.5, help="average seconds between moves at a table")
    ap.add_argument("--seconds", type=float, default=25, help="stop starting new moves after this long")
    a = ap.parse_args()
    a.end = time.perf_counter() + a.seconds
    times, sizes, t0 = [], [], time.perf_counter()
    gevent.joinall([gevent.spawn(table, a, times, sizes) for _ in range(a.games)], raise_error=True)
    took = time.perf_counter() - t0
    times.sort()
    q = lambda f: times[min(len(times) - 1, int(len(times) * f))] * 1000
    print(f"{a.games} games at once, {a.games * 4} players, {len(times)} moves in {took:.1f} s ({len(times) / took:.0f} moves/s)")
    print(f"move -> on every screen's socket: median {q(.5):.2f} ms, 95% {q(.95):.2f} ms, 99% {q(.99):.2f} ms, worst {times[-1] * 1000:.2f} ms")
    print(f"largest update: {max(sizes)} bytes")
