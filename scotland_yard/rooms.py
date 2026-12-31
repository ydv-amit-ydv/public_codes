"""Lobbies and seats: who is at the table, and what each of them gets sent."""
import json
import secrets
import threading
import time

from engine import Game, Illegal

COLOURS = ("red", "blue", "green", "yellow", "violet", "orange")
LETTERS = "ABCDEFGHJKLMNPQRSTUVWXYZ"
REACTIONS = 6
MAX_ROOMS = 5000
IDLE_SECONDS = 3 * 3600   # nobody did anything for this long: the table closes


def frame(obj):
    """Encode once as a finished WebSocket text frame. The same bytes then go
    to every client who may see them."""
    data = json.dumps(obj, separators=(",", ":"), ensure_ascii=False).encode()
    n = len(data)
    if n < 126:
        return bytes((0x81, n)) + data
    if n < 65536:
        return b"\x81\x7e" + n.to_bytes(2, "big") + data
    return b"\x81\x7f" + n.to_bytes(8, "big") + data


class Client:
    """One connection. Holds only the newest state, so a slow phone skips
    stale frames and can never hold up the other players."""

    def __init__(self, sock):
        self.sock = sock
        self.room = None
        self.seat = None
        self.state = None
        self.queue = []
        self.wake = threading.Event()
        self.open = True

    def push(self, data):
        if len(self.queue) < 32:
            self.queue.append(data)
        self.wake.set()

    def push_state(self, data):
        self.state = data
        self.wake.set()

    def close(self):
        self.open = False
        self.wake.set()

    def writer(self):
        try:
            while True:
                self.wake.wait()
                self.wake.clear()
                if not self.open:
                    return
                queue, self.queue = self.queue, []
                state, self.state = self.state, None
                if state:
                    queue.append(state)
                self.sock.sendall(b"".join(queue))
        except OSError:
            self.open = False


class Seat:
    __slots__ = ("id", "token", "name", "colour", "client", "left", "said")

    def __init__(self, id_, name, colour):
        self.id = id_
        self.token = secrets.token_urlsafe(12)
        self.name = name
        self.colour = colour
        self.client = None
        self.said = 0.0     # when this player last sent a reaction
        self.left = False   # left on purpose, not just disconnected


class Room:
    def __init__(self, code, public):
        self.code = code
        self.public = public
        self.seats = []
        self.watchers = set()
        self.next_id = 1
        self.want_x = 0     # seat id that will play Mr. X, 0 = draw at random
        self.game = None
        self.touched = time.monotonic()
        self.lock = threading.RLock()

    # ---- helpers -----------------------------------------------------------
    def seat(self, id_):
        return next((s for s in self.seats if s.id == id_), None)

    def host(self):
        """The first player at the table who is connected."""
        return next((s for s in self.seats if s.client), None)

    def is_over(self):
        return all(s.left for s in self.seats)

    def broadcast(self):
        host = self.host()
        base = {
            "t": "s",
            "code": self.code,
            "host": host.id if host else 0,
            "wantx": self.want_x,
            "seats": [[s.id, s.name, s.colour, int(bool(s.client))] for s in self.seats],
        }
        game = self.game
        base["g"] = game.view(False) if game else None
        everyone = frame(base)
        for s in self.seats:
            if s.client:
                if game and s.id == game.x_seat:
                    base["g"] = game.view(True)
                    s.client.push_state(frame(base))
                else:
                    s.client.push_state(everyone)
        for w in self.watchers:
            w.push_state(everyone)

    # ---- coming and going ----------------------------------------------------
    def sit(self, client, name, colour):
        if self.game:
            raise Illegal("That game has already started. You can watch it.")
        self.drop_absent()
        if len(self.seats) >= 6:
            raise Illegal("That table is full.")
        taken = {s.colour for s in self.seats}
        if colour not in COLOURS or colour in taken:
            colour = next(c for c in COLOURS if c not in taken)
        names = {s.name.casefold() for s in self.seats}
        base, n = name, 2
        while name.casefold() in names:
            name, n = f"{base[:14]} {n}", n + 1
        seat = Seat(self.next_id, name, colour)
        self.next_id += 1
        self.seats.append(seat)
        self.attach(client, seat)

    def attach(self, client, seat):
        self.watchers.discard(client)
        if seat.client and seat.client is not client:
            seat.client.push(frame({"t": "bye"}))
            seat.client.seat = seat.client.room = None
        seat.client, client.seat, client.room = client, seat, self
        seat.left = False
        client.push(frame({"t": "you", "id": seat.id, "token": seat.token, "code": self.code}))
        self.broadcast()

    def watch(self, client):
        client.room, client.seat = self, None
        self.watchers.add(client)
        client.push(frame({"t": "you", "id": 0, "code": self.code}))
        self.broadcast()

    def detach(self, client, leaving=False):
        self.watchers.discard(client)
        seat, client.room, client.seat = client.seat, None, None
        if seat and seat.client is client:
            seat.client = None
            if leaving and not self.game:
                self.remove(seat)
            elif leaving:
                seat.left = True
                if seat.id == self.game.x_seat:
                    self.game.give_up()
        self.broadcast()

    def remove(self, seat):
        self.seats.remove(seat)
        if self.want_x == seat.id:
            self.want_x = 0

    def drop_absent(self):
        for s in [s for s in self.seats if not s.client]:
            self.remove(s)

    # ---- actions ---------------------------------------------------------------
    def act(self, seat, m):
        kind, game = m.get("t"), self.game
        if kind == "mv":
            if not game:
                raise Illegal("The game has not started.")
            to, ticket = m.get("to"), m.get("k")
            if type(to) is not int or not isinstance(ticket, str):
                raise Illegal("Bad move.")
            if seat.id == game.x_seat:
                game.x_move(to, ticket, bool(m.get("d")))
            else:
                index = m.get("p")
                if type(index) is not int or not 0 <= index < len(game.pawns):
                    raise Illegal("No such piece.")
                owner = self.seat(game.pawns[index].seat)
                # Police, and pieces whose player has dropped out, are shared.
                if owner and owner is not seat and owner.client:
                    raise Illegal(f"{owner.name} moves that piece.")
                game.pawn_move(index, to, ticket)
        elif kind == "colour":
            colour = m.get("c")
            if game or colour not in COLOURS:
                return
            if any(s.colour == colour for s in self.seats if s is not seat):
                raise Illegal("Somebody already has that colour.")
            seat.colour = colour
        elif kind == "wantx":
            wanted = m.get("id")
            if game or (wanted != 0 and not self.seat(wanted)):
                return
            mine = wanted == seat.id and not self.want_x or wanted == 0 and self.want_x == seat.id
            if seat is not self.host() and not mine:
                raise Illegal("Only the host can change who plays Mr. X.")
            self.want_x = wanted
        elif kind == "start":
            if game:
                return
            if seat is not self.host():
                raise Illegal("The host starts the game.")
            self.drop_absent()
            if len(self.seats) < 2:
                raise Illegal("You need at least two players.")
            x = self.want_x or secrets.choice(self.seats).id
            self.game = Game(x, [s.id for s in self.seats if s.id != x], secrets.SystemRandom())
        elif kind == "again":
            if not game or game.turn != "over":
                return
            self.game = None
            self.want_x = 0
        elif kind == "say":
            now = time.monotonic()
            if game and type(m.get("e")) is int and 0 <= m["e"] < REACTIONS and now - seat.said > .7:
                seat.said = now
                note = frame({"t": "say", "id": seat.id, "e": m["e"]})
                for c in [s.client for s in self.seats if s.client] + list(self.watchers):
                    c.push(note)
            return
        else:
            return
        self.broadcast()


class Rooms:
    def __init__(self):
        self.by_code = {}

    def create(self, public):
        self.sweep()
        if len(self.by_code) >= MAX_ROOMS:
            raise Illegal("The server is full. Try again later.")
        while True:
            code = "".join(secrets.choice(LETTERS) for _ in range(4))
            if code not in self.by_code:
                room = self.by_code[code] = Room(code, public)
                return room

    def sweep(self):
        now = time.monotonic()
        for code, room in list(self.by_code.items()):
            if now - room.touched > IDLE_SECONDS:
                self.close(room, "idle")

    def close(self, room, why=""):
        self.by_code.pop(room.code, None)
        with room.lock:
            for c in [s.client for s in room.seats if s.client] + list(room.watchers):
                c.room = c.seat = None
                c.push(frame({"t": "gone", "why": why}))

    def open_tables(self):
        out = []
        for room in list(self.by_code.values()):
            host = room.host()
            if room.public and not room.game and host and len(room.seats) < 6:
                out.append([room.code, host.name, sum(1 for s in room.seats if s.client)])
                if len(out) == 20:
                    break
        return out

    def handle(self, client, m):
        """One message from a browser."""
        kind = m.get("t")
        if kind == "ping":
            client.push(PONG)
            if m.get("a") and client.room:
                client.room.touched = time.monotonic()
            return
        if client.room:
            client.room.touched = time.monotonic()
        try:
            if kind in ("create", "join", "resume", "watch"):
                self._enter(client, kind, m)
            elif kind == "leave":
                self.gone(client, leaving=True)
            elif client.room and client.seat:
                with client.room.lock:
                    if client.seat:
                        client.room.act(client.seat, m)
        except Illegal as e:
            client.push(frame({"t": "err", "m": str(e)}))
            room = client.room
            if room and kind == "mv":
                # Undo the move the browser drew ahead of our answer.
                with room.lock:
                    room.broadcast()

    def _enter(self, client, kind, m):
        name = " ".join(str(m.get("name") or "").split())[:16]
        if kind in ("create", "join") and not name:
            raise Illegal("Please enter your name.")
        if kind == "create":
            room = self.create(bool(m.get("public")))
        else:
            room = self.by_code.get(str(m.get("code") or "").upper())
            if not room:
                client.push(frame({"t": "gone"}))
                return
        self.gone(client)
        with room.lock:
            if kind == "resume":
                token = str(m.get("token") or "")
                seat = next((s for s in room.seats
                             if secrets.compare_digest(s.token.encode(), token.encode())), None)
                # "soft" = a token found in another tab; never steal a live seat.
                if not seat or (m.get("soft") and seat.client):
                    client.push(frame({"t": "gone"}))
                    return
                room.attach(client, seat)
            elif kind == "watch":
                room.watch(client)
            else:
                room.sit(client, name, m.get("colour"))

    def gone(self, client, leaving=False):
        room = client.room
        if room:
            with room.lock:
                room.detach(client, leaving)
            # The last player has left: nobody can come back to this table.
            if leaving and room.is_over():
                self.close(room)


PONG = frame({"t": "pong"})
