#!/usr/bin/env python3
"""Folds styles, scripts and the board into one HTML file: one request, no waiting.

server.py serves the server version. Run this file to refresh online/index.html,
the version that needs no server and can sit on GitHub Pages.
"""
import json
import re
from pathlib import Path

from board import client_board

HERE = Path(__file__).parent
WEB = HERE / "web"
VAULT = HERE / "private_vault.json"
ONLINE = HERE / "online" / "index.html"


def build_page(online=False):
    html = (WEB / "index.html").read_text("utf-8")
    extra = "\n".join(f"/*INCLUDE {f}*/" for f in ("private.js", "relay.js", "table.js", "online.js")) if online else ""
    html = html.replace("/*ONLINE*/", extra)
    html = html.replace("/*BOARD*/", f"const BOARD={json.dumps(client_board(), separators=(',', ':'))};")
    if online:
        html = html.replace("<title>", '<meta name="robots" content="noindex,nofollow">\n<meta name="referrer" content="no-referrer">\n<title>')
    html = re.sub(r"/\*INCLUDE (\S+)\*/", lambda m: (WEB / m[1]).read_text("utf-8"), html)
    return html.replace("/*VAULT*/", json.dumps(json.loads(VAULT.read_text()), separators=(",", ":")))


if __name__ == "__main__":
    ONLINE.parent.mkdir(exist_ok=True)
    ONLINE.write_text(build_page(online=True), "utf-8", newline="\n")
    print(f"wrote {ONLINE}")
