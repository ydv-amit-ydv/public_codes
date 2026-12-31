#!/usr/bin/env python3
"""Scotland Yard online. Run it, open the address it prints, share the code.

The server keeps every game in memory and is the only one that knows where
Mr. X is. Browsers get one small page, then talk over a single WebSocket.
"""
from gevent import monkey

monkey.patch_all()

import argparse
import gzip
import hashlib
import json
import re
import socket
import threading
import webbrowser
from pathlib import Path

from flask import Flask, Response, jsonify, request
from flask_sock import Sock
from gevent.pywsgi import WSGIHandler, WSGIServer

from board import client_board
from rooms import Client, Rooms

WEB = Path(__file__).parent / "web"


def build_page():
    """Fold styles, scripts and the board into one file: one request, no waiting."""
    html = (WEB / "index.html").read_text("utf-8")
    board = json.dumps(client_board(), separators=(",", ":"))
    html = html.replace("/*BOARD*/", f"const BOARD={board};")
    return re.sub(r"/\*INCLUDE (\S+)\*/", lambda m: (WEB / m[1]).read_text("utf-8"), html).encode()


app = Flask(__name__, static_folder=None)
app.config["SOCK_SERVER_OPTIONS"] = {"ping_interval": 20, "max_message_size": 1024}
sock = Sock(app)
rooms = Rooms()

PAGE = build_page()
PAGE_GZ = gzip.compress(PAGE, 9)
ETAG = '"' + hashlib.sha256(PAGE).hexdigest()[:16] + '"'


@app.get("/")
def index():
    if request.headers.get("If-None-Match") == ETAG:
        return Response(status=304, headers={"ETag": ETAG})
    headers = {"ETag": ETAG, "Cache-Control": "no-cache", "Vary": "Accept-Encoding"}
    if "gzip" in request.headers.get("Accept-Encoding", ""):
        headers["Content-Encoding"] = "gzip"
        return Response(PAGE_GZ, mimetype="text/html", headers=headers)
    return Response(PAGE, mimetype="text/html", headers=headers)


@app.get("/tables")
def tables():
    return jsonify(rooms.open_tables())


@sock.route("/ws")
def play(ws):
    ws.sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
    client = Client(ws.sock)
    threading.Thread(target=client.writer, daemon=True).start()
    try:
        while client.open:
            text = ws.receive()
            try:
                message = json.loads(text)
            except (ValueError, TypeError, RecursionError):
                continue
            if isinstance(message, dict):
                rooms.handle(client, message)
    finally:
        client.close()
        rooms.gone(client)


class Handler(WSGIHandler):
    def handle_one_response(self):
        super().handle_one_response()
        # Once a WebSocket ends, never read what is left of it as a new request.
        if self.environ.get("HTTP_UPGRADE", "").lower() == "websocket":
            self.close_connection = True


def lan_address():
    with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
        try:
            s.connect(("192.0.2.1", 9))  # sends nothing, only picks a route
            return s.getsockname()[0]
        except OSError:
            return None


def main():
    p = argparse.ArgumentParser(description="Scotland Yard online")
    p.add_argument("--host", default="0.0.0.0", help="127.0.0.1 = this computer only")
    p.add_argument("--port", type=int, default=5050)
    p.add_argument("--open", action="store_true", help="open the browser")
    a = p.parse_args()
    server = WSGIServer((a.host, a.port), app, log=None, handler_class=Handler)
    server.start()
    print(f"\n  Scotland Yard is running\n\n  On this computer:  http://127.0.0.1:{a.port}")
    lan = lan_address() if a.host == "0.0.0.0" else None
    if lan:
        print(f"  On your network:   http://{lan}:{a.port}   <- give this to the other players")
    print("\n  Ctrl+C stops it.\n", flush=True)
    if a.open:
        webbrowser.open(f"http://127.0.0.1:{a.port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
