import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))
from board import ANY, EDGES, LINKS, client_board
from engine import ROUNDS, SLOT, SURFACE, Game, Illegal


def options_x(g):
    busy = g.occupied()
    out = [(to, k) for k in "tbu" for to in LINKS[g.x_pos][k] - busy]
    return out + ([(to, "x") for to in ANY[g.x_pos] - busy] if g.black else [])


def options_pawn(g, i):
    p, busy = g.pawns[i], g.occupied()
    have = g.wallets[p.wallet] if p.wallet >= 0 else (1, 1, 1)
    return [(to, k) for k, s in SLOT.items() if have[s] for to in LINKS[p.pos][k] - busy]


def test_board():
    assert [len(EDGES[k]) for k in "tbuw"] == [346, 99, 20, 3]
    seen, todo = {1}, [1]
    while todo:
        for m in ANY[todo.pop()] - seen:
            seen.add(m)
            todo.append(m)
    assert len(seen) == 199
    ends = {(r[0], r[-1]) for r in client_board()["b"]}
    assert ends == EDGES["b"]


@pytest.mark.parametrize("n,pawns,police,double", [(1, 4, 2, 2), (2, 4, 2, 2), (3, 4, 1, 2), (4, 4, 0, 2), (5, 5, 0, 3)])
def test_setup(n, pawns, police, double):
    g = Game(9, list(range(1, n + 1)))
    assert len(g.pawns) == pawns and sum(p.wallet < 0 for p in g.pawns) == police
    assert g.double == double and g.black == 5
    assert g.wallets == ([[22, 16, 8]] if n == 1 else [[11, 8, 4]] * n)
    assert len(g.occupied()) == pawns


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5])
def test_random_games_finish_and_never_leak(n):
    for seed in range(60):
        r = random.Random(seed)
        g = Game(99, list(range(1, n + 1)), r)
        while g.turn != "over":
            if g.turn == "x":
                to, k = r.choice(options_x(g))
                g.x_move(to, k, not g.second and g.double > 0 and r.random() < 0.2)
            else:
                todo = [i for i, p in enumerate(g.pawns) if not p.moved and options_pawn(g, i)]
                assert todo
                i = r.choice(todo)
                g.pawn_move(i, *r.choice(options_pawn(g, i)))
            v = g.view(False)
            if g.turn != "over":
                assert "x" not in v and "x0" not in v
                assert all((s != 0) == (i in SURFACE) for i, (_, s, _) in enumerate(v["log"], 1))
        assert g.round <= ROUNDS and g.winner in ("x", "d")
        assert all(min(w) >= 0 for w in g.wallets) and g.black >= 0 and g.double >= 0
        assert g.view(False)["x"] == g.x_pos
        json.dumps(g.view(True))


def fixed(x=100, at=(1, 2, 3, 4), n=4):
    g = Game(9, list(range(1, n + 1)))
    g.x_pos = x
    for p, s in zip(g.pawns, at):
        p.pos = s
    return g


def test_ferry_needs_black_ticket():
    g = fixed(x=115)
    for k in "tbu":
        with pytest.raises(Illegal):
            g.x_move(108, k)
    g.x_move(108, "x")
    assert g.black == 4 and g.view(False)["log"] == [["x", 0, 0]]
    d = fixed(at=(115, 2, 3, 4))
    d.turn = "d"
    with pytest.raises(Illegal):
        d.pawn_move(0, 108, "x")


def test_double_move():
    g = fixed(x=1)
    g.pawns[0].pos = 199
    g.x_move(8, "t", True)
    assert g.turn == "x" and g.second and g.double == 1
    with pytest.raises(Illegal):
        g.x_move(18, "t", True)
    g.x_move(18, "t")
    assert g.turn == "d" and len(g.log) == 2


def test_capture_and_rules():
    g = fixed(x=8, at=(1, 100, 150, 199))
    with pytest.raises(Illegal):
        g.x_move(1, "t")           # occupied
    with pytest.raises(Illegal):
        g.pawn_move(0, 9, "t")     # not their turn
    g.x_move(18, "t")
    g.pawn_move(0, 8, "t")
    with pytest.raises(Illegal):
        g.pawn_move(0, 18, "t")    # already moved
    g2 = fixed(x=18, at=(1, 100, 150, 199))
    g2.x_move(8, "t")
    g2.wallets[0][0] = 0
    with pytest.raises(Illegal):
        g2.pawn_move(0, 8, "t")    # no ticket
    g2.wallets[0][0] = 1
    g2.pawn_move(0, 8, "t")
    assert g2.winner == "d"


def test_mr_x_surrounded():
    g = fixed(x=2, at=(9, 10, 150, 199))   # 2 links to 10 and 20 only
    assert ANY[2] == {10, 20}
    g.turn = "d"
    for p in g.pawns[1:]:
        p.moved = True
    g.pawn_move(0, 20, "t")
    assert g.winner == "d" and "surrounded" in g.why


def test_stranded_detectives_lose():
    g = fixed(x=100, at=(1, 2, 3, 4))
    g.wallets = [[0, 0, 0] for _ in range(4)]
    g.x_move(112, "t")
    assert g.winner == "x"


def test_online_version_matches_sources(tmp_path):
    """online/index.html is generated: run `python page.py` after changing web/."""
    from page import ONLINE, build_page
    assert ONLINE.read_text("utf-8") == build_page(online=True)
    assert "const Relay" not in build_page()


@pytest.mark.skipif(not shutil.which("node"), reason="needs Node.js")
def test_online_rules(tmp_path):
    f = tmp_path / "board.json"
    f.write_text(json.dumps(client_board()))
    for test in ("table.test.js", "bots.test.js"):
        subprocess.run(["node", str(Path(__file__).parent / test), str(f)], check=True)
