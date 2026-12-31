"""A tiny MQTT-over-WebSocket broker, only for testing the online version without
the public relays:  python tests/mini_broker.py 8090
then open the page with  ?relay=ws://127.0.0.1:8090/mqtt
A second number loses that share of all messages:  python tests/mini_broker.py 8090 0.1"""
from gevent import monkey

monkey.patch_all()
import random
import sys

from flask import Flask
from flask_sock import Sock
from gevent.pywsgi import WSGIServer

LOSS = float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != "-v" else 0
app = Flask(__name__)
app.config["SOCK_SERVER_OPTIONS"] = {"subprotocols": ["mqtt"], "cors_allowed_origins": "*"}
subs = {}


@Sock(app).route("/mqtt")
def mqtt(ws):
    mine = set()
    try:
        while True:
            p = ws.receive()
            n, i, mul = 0, 1, 1
            while True:
                n, mul, i = n + (p[i] & 127) * mul, mul * 128, i + 1
                if p[i - 1] < 128:
                    break
            kind, body = p[0] >> 4, p[i:i + n]
            if kind == 1:
                ws.send(b"\x20\x02\0\0")
            elif kind == 8:
                topic = bytes(body[4:4 + int.from_bytes(body[2:4], "big")])
                mine.add(topic)
                subs.setdefault(topic, set()).add(ws)
                ws.send(b"\x90\x03" + bytes(body[:2]) + b"\0")
            elif kind == 3:
                topic = bytes(body[2:2 + int.from_bytes(body[:2], "big")])
                if "-v" in sys.argv:
                    print(bytes(body[2:]).decode(), flush=True)
                for other in list(subs.get(topic, ())):
                    if random.random() < LOSS:
                        continue
                    try:
                        other.send(bytes(p))
                    except Exception:
                        subs[topic].discard(other)
            elif kind == 12:
                ws.send(b"\xd0\0")
    finally:
        for t in mine:
            subs[t].discard(ws)


if __name__ == "__main__":
    WSGIServer(("127.0.0.1", int(sys.argv[1])), app, log=None).serve_forever()
