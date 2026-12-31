"""Scotland Yard rules. No networking in here: a Game is plain data plus three
actions (start, x_move, pawn_move), and view() says who may see what.

Rules follow the current Ravensburger edition: 22 rounds, Mr. X surfaces after
his moves 3, 8, 13, 18 and 24.
"""
import random

from board import ANY, LINKS

ROUNDS = 22
SURFACE = frozenset((3, 8, 13, 18, 24))
START_X = (35, 45, 51, 71, 78, 104, 106, 127, 132, 146, 166, 170, 172)
START_D = (13, 26, 29, 34, 50, 53, 91, 94, 103, 112, 117, 123, 138, 141, 155, 174)
TICKETS = (11, 8, 4)  # taxi, bus, underground for each detective
SLOT = {"t": 0, "b": 1, "u": 2}


class Illegal(Exception):
    """The move breaks a rule. The text is shown to the player."""


class Pawn:
    __slots__ = ("seat", "pos", "wallet", "moved")

    def __init__(self, seat, pos, wallet):
        self.seat = seat      # seat id of the detective, 0 for the police
        self.pos = pos
        self.wallet = wallet  # index into Game.wallets, -1 = needs no tickets
        self.moved = False


class Game:
    def __init__(self, x_seat, detectives, rng=random):
        n = len(detectives)
        if not 1 <= n <= 5:
            raise Illegal("The game needs 2 to 6 players.")
        self.x_seat = x_seat
        # One detective runs two pieces from a shared, doubled set of tickets.
        if n == 1:
            self.wallets = [[2 * t for t in TICKETS]]
            owners = [(detectives[0], 0), (detectives[0], 0)]
        else:
            self.wallets = [list(TICKETS) for _ in detectives]
            owners = [(seat, i) for i, seat in enumerate(detectives)]
        # Police fill the board up to four pursuers.
        owners += [(0, -1)] * (4 - len(owners))
        spots = rng.sample(START_D, len(owners))
        self.pawns = [Pawn(s, p, w) for (s, w), p in zip(owners, spots)]
        self.x_pos = rng.choice(START_X)
        self.x_start = self.x_pos
        self.black = 5
        self.double = 3 if n == 5 else 2
        self.log = []          # [ticket, station, part of a double move]
        self.busy = []         # where the pursuers stood at each of those moves
        self.round = 1
        self.turn = "x"        # "x", "d" or "over"
        self.second = False    # Mr. X still owes the second half of a double
        self.winner = self.why = None

    # ---- what is legal -------------------------------------------------
    def occupied(self):
        return {p.pos for p in self.pawns}

    def x_can_move(self):
        here = self.x_pos
        busy = self.occupied()
        if self.black and ANY[here] - busy:
            return True
        links = LINKS[here]
        return bool((links["t"] | links["b"] | links["u"]) - busy)

    def pawn_can_move(self, pawn, busy):
        links = LINKS[pawn.pos]
        if pawn.wallet < 0:
            return any(links[k] - busy for k in "tbu")
        have = self.wallets[pawn.wallet]
        return any(have[i] and links[k] - busy for k, i in SLOT.items())

    # ---- actions ---------------------------------------------------------
    def x_move(self, to, ticket, double=False):
        if self.turn != "x":
            raise Illegal("It is not Mr. X's turn.")
        if double:
            if self.second:
                raise Illegal("Only one double move per round.")
            if not self.double:
                raise Illegal("No double-move tickets left.")
        if ticket == "x":
            if not self.black:
                raise Illegal("No black tickets left.")
            reachable = ANY[self.x_pos]
        elif ticket in SLOT:
            reachable = LINKS[self.x_pos][ticket]
        else:
            raise Illegal("Unknown ticket.")
        if to not in reachable:
            raise Illegal("That ticket does not go there.")
        if to in self.occupied():
            raise Illegal("A detective is standing there.")

        if ticket == "x":
            self.black -= 1
        if double:
            self.double -= 1
        self.x_pos = to
        self.log.append((ticket, to, bool(double or self.second)))
        self.busy.append([p.pos for p in self.pawns])
        if double and self.x_can_move():
            self.second = True
            return
        self.second = False
        self.turn = "d"
        for p in self.pawns:
            p.moved = False
        busy = self.occupied()
        if not any(self.pawn_can_move(p, busy) for p in self.pawns):
            self._end("x", "No detective can move any more.")

    def pawn_move(self, index, to, ticket):
        if self.turn != "d":
            raise Illegal("It is not the detectives' turn.")
        if not 0 <= index < len(self.pawns):
            raise Illegal("No such piece.")
        pawn = self.pawns[index]
        if pawn.moved:
            raise Illegal("That piece has already moved this round.")
        if ticket not in SLOT:
            raise Illegal("Unknown ticket.")
        if to not in LINKS[pawn.pos][ticket]:
            raise Illegal("That ticket does not go there.")
        if to in self.occupied():
            raise Illegal("Another piece is standing there.")
        if pawn.wallet >= 0:
            have = self.wallets[pawn.wallet]
            if not have[SLOT[ticket]]:
                raise Illegal("No tickets of that kind left.")
            have[SLOT[ticket]] -= 1
        pawn.pos = to
        pawn.moved = True
        if to == self.x_pos:
            self._end("d", f"Mr. X was caught at station {to}.")
            return
        busy = self.occupied()
        if any(not p.moved and self.pawn_can_move(p, busy) for p in self.pawns):
            return
        # Round complete. Pieces that cannot move forfeit their turn.
        if self.round == ROUNDS:
            self._end("x", f"Mr. X stayed free for all {ROUNDS} rounds.")
            return
        self.round += 1
        self.turn = "x"
        if not self.x_can_move():
            self._end("d", f"Mr. X is surrounded at station {self.x_pos}.")

    def give_up(self):
        if self.turn != "over":
            self._end("d", "Mr. X left the game.")

    def _end(self, winner, why):
        self.turn, self.winner, self.why = "over", winner, why

    # ---- who sees what -----------------------------------------------------
    def view(self, as_x):
        """State for Mr. X (as_x) or for everybody else. Hidden stations are
        left out of the detectives' copy entirely, not just flagged."""
        open_ = as_x or self.turn == "over"
        out = {
            "round": self.round,
            "turn": self.turn,
            "xseat": self.x_seat,
            "black": self.black,
            "double": self.double,
            "second": self.second,
            "pawns": [[p.seat, p.pos, p.wallet, int(p.moved)] for p in self.pawns],
            "wallets": self.wallets,
            "busy": self.busy,
            "log": [
                [k, at if open_ or i in SURFACE else 0, int(d)]
                for i, (k, at, d) in enumerate(self.log, 1)
            ],
        }
        if open_:
            out["x"] = self.x_pos
            out["x0"] = self.x_start
        if self.winner:
            out["winner"], out["why"] = self.winner, self.why
        return out
