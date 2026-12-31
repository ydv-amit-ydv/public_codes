"""The board: 199 stations and their links, prepared once when the server starts.

Everything the game asks for during play is a lookup into the tables built here.
"""
import heapq
from math import hypot
from pathlib import Path

DATA = Path(__file__).parent / "data"
KINDS = {"taxi": "t", "bus": "b", "underground": "u", "water": "w"}


def _load():
    pos = {}
    for line in (DATA / "stations.txt").read_text().split("\n"):
        if line.strip():
            n, x, y, _ = line.split()
            pos[int(n)] = (int(x), int(y))
    edges = {k: set() for k in KINDS.values()}
    for line in (DATA / "connections.txt").read_text().split("\n"):
        if line.strip():
            a, b, kind = line.split()
            a, b = int(a), int(b)
            edges[KINDS[kind]].add((min(a, b), max(a, b)))
    return pos, edges


POS, EDGES = _load()


def _links():
    """LINKS[station][kind] -> frozenset of stations one ride away."""
    out = [None] + [{k: set() for k in "tbuw"} for _ in range(len(POS))]
    for kind, pairs in EDGES.items():
        for a, b in pairs:
            out[a][kind].add(b)
            out[b][kind].add(a)
    return [None] + [{k: frozenset(v) for k, v in s.items()} for s in out[1:]]


LINKS = _links()
# Every station reachable by any means at all. Mr. X with a black ticket.
ANY = [None] + [frozenset().union(*s.values()) for s in LINKS[1:]]


def _bus_route(a, b):
    """Draw a bus line along the streets (taxi links) when that is not a silly
    detour, and never through a stop the bus does not serve on this link."""
    def dist(p, q):
        return hypot(POS[p][0] - POS[q][0], POS[p][1] - POS[q][1])

    limit = dist(a, b) * 1.45
    heap, done = [(0, a, (a,))], set()
    while heap:
        d, n, path = heapq.heappop(heap)
        if n == b:
            return path
        if n in done:
            continue
        done.add(n)
        for m in LINKS[n]["t"]:
            if m not in done and (m == b or not LINKS[m]["b"]):
                nd = d + dist(n, m)
                if nd <= limit:
                    heapq.heappush(heap, (nd, m, path + (m,)))
    return (a, b)


def client_board():
    """The compact form embedded in the page. The browser uses it to draw the
    map and to work out legal moves by itself, with no round trip."""
    return {
        "pos": [0] + [list(POS[n]) for n in range(1, len(POS) + 1)],
        "t": sorted(EDGES["t"]),
        "b": [_bus_route(a, b) for a, b in sorted(EDGES["b"])],
        "u": sorted(EDGES["u"]),
        "w": sorted(EDGES["w"]),
    }
