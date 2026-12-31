import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))
from board import LINKS
from rooms import Client, Rooms


def body(f):
    n = f[1]
    return json.loads(f[4:] if n == 126 else f[2:])


class Tab(Client):
    def __init__(self, rooms):
        super().__init__(None)
        self.rooms = rooms

    def do(self, **m):
        self.queue.clear()
        self.rooms.handle(self, m)
        return [body(f) for f in self.queue]

    @property
    def s(self):
        return body(self.state)


@pytest.fixture
def table():
    rooms = Rooms()
    tabs = [Tab(rooms) for _ in range(3)]
    you = tabs[0].do(t="create", name="Ann", colour="red", public=True)[0]
    for t, n in zip(tabs[1:], ("Bob", "Bob")):
        t.do(t="join", name=n, colour="red", code=you["code"].lower())
    return rooms, tabs, you


def start(tabs):
    tabs[0].do(t="wantx", id=1)
    tabs[0].do(t="start")


def test_lobby(table):
    rooms, (a, b, c), you = table
    assert [s[1] for s in a.s["seats"]] == ["Ann", "Bob", "Bob 2"]
    assert len({s[2] for s in a.s["seats"]}) == 3          # colours never clash
    assert rooms.open_tables() == [[you["code"], "Ann", 3]]
    assert b.do(t="start")[0]["t"] == "err"
    assert b.do(t="colour", c="red")[0]["t"] == "err"
    b.do(t="wantx", id=2)                                   # volunteering is fine
    assert a.s["wantx"] == 2
    assert c.do(t="wantx", id=3)[0]["t"] == "err"
    a.do(t="leave")
    assert b.s["host"] == 2 and len(b.s["seats"]) == 2


def test_only_mr_x_is_told_where_he_is(table):
    rooms, tabs, you = table
    start(tabs)
    watcher = Tab(rooms)
    watcher.do(t="watch", code=you["code"])
    a, b, c = tabs
    at = a.s["g"]["x"]
    busy = {p[1] for p in a.s["g"]["pawns"]}
    to = min(LINKS[at]["t"] - busy)
    assert b.do(t="mv", to=to, k="t", p=0)[0]["t"] == "err"  # not Bob's turn
    a.do(t="mv", to=to, k="t")
    assert a.s["g"]["log"] == [["t", to, 0]] and a.s["g"]["x"] == to
    for other in (b, c, watcher):
        assert other.s["g"]["log"] == [["t", 0, 0]]
        assert "x" not in other.s["g"] and "x0" not in other.s["g"]
    assert watcher.do(t="mv", to=1, k="t", p=0) == []


def test_ownership_and_reconnect(table):
    rooms, (a, b, c), you = table
    token = c.do(t="resume", code=you["code"], token="nope")
    assert token[0]["t"] == "gone"
    # c gave up its seat by leaving for another one, so sit down again
    c.do(t="join", name="Cat", code=you["code"])
    mine = [body(f) for f in c.queue if body(f)["t"] == "you"][0]
    start([a])
    g = a.s["g"]
    a.do(t="mv", to=min(LINKS[g["x"]]["t"] - {p[1] for p in g["pawns"]}), k="t")
    theirs = next(i for i, p in enumerate(g["pawns"]) if p[0] == mine["id"])
    assert "moves that piece" in b.do(t="mv", p=theirs, to=1, k="t")[0]["m"]
    rooms.gone(c)
    assert "moves that piece" not in b.do(t="mv", p=theirs, to=1, k="t")[0]["m"]
    back = Tab(rooms)
    assert back.do(t="resume", code=you["code"], token=mine["token"])[0]["id"] == mine["id"]
    soft = Tab(rooms)
    assert soft.do(t="resume", code=you["code"], token=mine["token"], soft=1)[0]["t"] == "gone"


def test_table_closes_when_all_left_or_idle(table, monkeypatch):
    rooms, (a, b, c), you = table
    start([a])
    rooms.gone(c)                             # lost connection: still a player
    a.do(t="leave")
    assert b.s["g"]["why"] == "Mr. X left the game." and b.s["host"] == 2
    b.do(t="leave")
    assert you["code"] in rooms.by_code       # c may still come back
    room = rooms.by_code[you["code"]]
    d = Tab(rooms)
    d.do(t="watch", code=you["code"])
    room.touched -= 3 * 3600 - 60
    rooms.sweep()
    assert you["code"] in rooms.by_code
    d.do(t="ping")                            # an open page alone is not activity
    room.touched -= 120
    d.queue.clear()
    rooms.sweep()
    assert you["code"] not in rooms.by_code
    assert body(d.queue[0]) == {"t": "gone", "why": "idle"}


def test_table_closes_at_once_when_the_last_player_leaves(table):
    rooms, tabs, you = table
    start(tabs)
    for t in tabs:
        assert you["code"] in rooms.by_code
        t.do(t="leave")
    assert you["code"] not in rooms.by_code


@pytest.mark.parametrize("m", [
    {}, {"t": None}, {"t": "mv"}, {"t": "mv", "to": "5", "k": []}, {"t": "mv", "to": 1, "k": "t", "p": 99},
    {"t": "colour", "c": {}}, {"t": "wantx", "id": []}, {"t": "join"}, {"t": "create", "name": None},
    {"t": "resume", "token": 5, "code": []}, {"t": "watch", "code": {}},
])
def test_junk_never_crashes(table, m):
    _, tabs, _ = table
    start(tabs)
    for t in tabs:
        t.do(**m)
