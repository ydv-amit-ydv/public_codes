// The computer players. They get the public game only (positions, tickets and
// Mr. X's travel log). A detective bot works out where Mr. X can be from that
// log, as a person would. Only the bot playing Mr. X knows its own station.
const Bots = (() => {
  const {LINKS, SURFACE, START_X, xCanMove} = Table, N = LINKS.length - 1, SLOT = {t: 0, b: 1, u: 2};
  const LEVELS = ["easy", "normal", "hard"];
  const near = LINKS.map(l => [...new Set([...l.t, ...l.b, ...l.u])]);
  let D = null;
  /** Rides between any two stations, worked out once. */
  function dist() {
    if (D) return D;
    D = Array.from({length: N + 1}, () => new Uint8Array(N + 1).fill(99));
    for (let s = 1; s <= N; s++) {
      const d = D[s], todo = [s]; d[s] = 0;
      for (let i = 0; i < todo.length; i++) for (const n of near[todo[i]]) if (d[n] === 99) { d[n] = d[todo[i]] + 1; todo.push(n); }
    }
    return D;
  }
  const after = (set, k, busy) => {
    const out = new Set();
    for (const c of set) for (const q of k === "x" ? "tbuw" : k) for (const n of LINKS[c][q]) if (!busy.includes(n)) out.add(n);
    return out;
  };
  /** Every station where Mr. X can be, going by the travel log. */
  function suspects(g) {
    let set = new Set(START_X);
    g.log.forEach(([k, at], i) => {
      for (const b of g.busy[i]) set.delete(b);           // was not caught there
      set = after(set, k, g.busy[i]);
      if (SURFACE.includes(i + 1)) set = new Set([at]);
    });
    for (const p of g.pawns) set.delete(p[1]);
    return set;
  }
  /** The same, with odds: Mr. X rarely walks next to a detective. station -> chance */
  function odds(g) {
    const d = dist();
    let now = new Map(START_X.map(n => [n, 1 / START_X.length]));
    g.log.forEach(([k, at], i) => {
      const busy = g.busy[i], next = new Map();
      for (const [c, w] of now) {
        if (busy.includes(c)) continue;
        const to = [...after([c], k, busy)], pull = to.map(n => {
          let m = 9; for (const b of busy) if (d[b][n] < m) m = d[b][n];
          return T.pull[Math.min(m, 4)];
        }), all = pull.reduce((a, b) => a + b, 0);
        to.forEach((n, j) => next.set(n, (next.get(n) || 0) + w * pull[j] / all));
      }
      now = SURFACE.includes(i + 1) ? new Map([[at, 1]]) : next;
    });
    for (const p of g.pawns) now.delete(p[1]);
    let sum = 0; for (const w of now.values()) sum += w;
    for (const [c, w] of now) now.set(c, w / (sum || 1));
    return now;
  }
  const T = {pull: [0, .08, .8, 1, 1.2], hit: 6, second: .5, third: .3, open: 6, count: .3,
             xhit: 120, d1: 2, d2: 1, free: 2.5, info: 2, black: 3, dbl: 8, when: 8};   // found by playing thousands of games
  const have = (g, p, k) => p[2] < 0 || g.wallets[p[2]][SLOT[k]] > 0;
  function pawnMoves(g, p, busy) {
    const out = [];
    for (const k of "tbu") if (have(g, p, k)) for (const n of LINKS[p[1]][k]) if (!busy.includes(n)) out.push([n, k]);
    return out;
  }
  const pick = a => a[Math.floor(Math.random() * a.length)];
  const best = (list, score) => { let top = -Infinity, out = list[0]; for (const m of list) { const v = score(m) + Math.random() * .01; if (v > top) { top = v; out = m; } } return out; };

  // ---- detectives. `mine` = the pieces this computer may move now. Returns [piece, station, ticket].
  function detective(g, mine, level) {
    const d = dist(), spots = g.pawns.map(p => p[1]);
    const can = mine.map(i => [i, pawnMoves(g, g.pawns[i], spots)]).filter(m => m[1].length);
    if (!can.length) return null;
    // Taking the last tickets of a kind costs a little: stuck detectives are no use.
    const price = (p, k) => p[2] < 0 ? 0 : [.02, .06, .1][SLOT[k]] + (g.wallets[p[2]][SLOT[k]] < 3 ? .15 : 0);
    if (level === "easy") {
      const [i, moves] = can[0], seen = SURFACE.filter(s => s <= g.log.length).pop();
      if (!seen || Math.random() < .3) return [i, ...pick(moves)];
      const at = g.log[seen - 1][1];                      // heads for where Mr. X was last seen
      return [i, ...best(moves, ([n]) => -d[n][at])];
    }
    const hard = level === "hard", belief = hard ? odds(g) : null;
    const set = hard ? [...belief.keys()] : [...suspects(g)], w = hard ? [...belief.values()] : set.map(() => 1 / set.length);
    const cost = pos => {
      let sum = 0;
      for (let i = 0; i < set.length; i++) {
        const c = set[i];
        let a = 99, b = 99, e = 99;                         // the two nearest pieces
        for (const p of pos) { const q = d[p][c]; if (q < a) { e = b; b = a; a = q; } else if (q < b) { e = b; b = q; } else if (q < e) e = q; }
        if (a === 0) { sum -= w[i] * T.hit; continue; }
        let v = a + T.second * b + T.third * e;
        {                                                 // and the ways out that nobody covers
          let open = 0;
          for (const n of near[c]) { let cover = 0; for (const p of pos) if (d[p][n] <= 1) { cover = 1; break; } if (!cover) open++; }
          v += (hard ? T.open : 1.6) * open / near[c].length + T.count * open;
        }
        sum += w[i] * v;
      }
      return sum;
    };
    const pos = [...spots], plan = new Map();
    for (let round = 0; round < (hard ? 3 : 1); round++) for (const [i, moves] of can) {
      const others = pos.filter((_, j) => j !== i);
      const free = moves.filter(([n]) => !others.includes(n));
      if (!free.length) continue;
      const m = best(free, ([n, k]) => { pos[i] = n; return -cost(pos) - price(g.pawns[i], k); });
      pos[i] = m[0]; plan.set(i, m);
    }
    // A piece that may stand on Mr. X goes first.
    const order = [...plan].sort((a, b) => set.includes(b[1][0]) - set.includes(a[1][0]));
    return order.length ? [order[0][0], ...order[0][1]] : [can[0][0], ...can[0][1][0]];
  }

  // ---- Mr. X. Returns {to, k, d}.
  function mrx(g, at, level) {
    const d = dist(), busy = g.pawns.map(p => p[1]), turn = g.log.length + 1;
    const moves = (from, black) => {
      const out = [];
      for (const k of "tbu") for (const n of LINKS[from][k]) if (!busy.includes(n)) out.push([n, k]);
      if (black) for (const n of new Set([..."tbuw"].flatMap(k => LINKS[from][k]))) if (!busy.includes(n)) out.push([n, "x"]);
      return out;
    };
    // Pieces that can be at a station with their next ride, tickets counted.
    const reach = Array(N + 1).fill(0);
    for (const p of g.pawns) for (const n of new Set(pawnMoves(g, p, []).map(m => m[0]))) reach[n]++;
    const plain = moves(at, false), all = moves(at, g.black > 0);
    if (level === "easy") {
      const list = plain.length ? plain : all, safe = list.filter(([n]) => !reach[n]);
      const [to, k] = pick(safe.length && Math.random() < .7 ? safe : list);
      return {to, k, d: 0};
    }
    const hard = level === "hard", before = hard ? suspects(g) : null, cache = {};
    const crowd = (set, k, t) => SURFACE.includes(t) ? 1 : after(set, k, busy).size;
    const spot = (n, size) => {
      const ds = busy.map(b => d[b][n]).sort((a, b) => a - b);
      const out = near[n].filter(m => !busy.includes(m)), open = out.filter(m => !reach[m]).length;
      const caught = reach[n] ? (hard ? Math.min(1, (1 + reach[n]) / size) : 1) : 0;
      return -T.xhit * caught + T.d1 * Math.min(ds[0], 4) + T.d2 * Math.min(ds[1], 5) + T.free * Math.min(open, 6) + (open ? 0 : -15);
    };
    const value = (n, k, set, t) => {
      const size = hard ? cache[k + t] ??= crowd(set, k, t) : 1;
      return spot(n, size) + (hard ? T.info * Math.log2(size) - (k === "x" ? T.black : 0) : k === "x" ? -12 : 0);
    };
    const one = best(all, ([n, k]) => value(n, k, before, turn)), v1 = value(one[0], one[1], before, turn);
    // A double move is for tight spots, or to vanish right after being seen.
    if (g.double && !g.second && v1 < (hard ? T.when : -20)) {
      let top = v1 + (hard ? T.dbl : 15), two = null;
      for (const [n, k] of plain) {
        const mid = hard ? (SURFACE.includes(turn) ? new Set([n]) : after(before, k, busy)) : null;
        for (const [m, q] of moves(n, false)) {
          const size = hard ? crowd(mid, q, turn + 1) : 1, v = spot(m, size) + (hard ? T.info * Math.log2(size) : 0);
          if (v > top) { top = v; two = [n, k]; }
        }
      }
      if (two) return {to: two[0], k: two[1], d: 1};
    }
    return {to: one[0], k: one[1], d: 0};
  }

  // ---- sits at the table and plays, at a pace people can follow
  class Driver {
    constructor(room, pace = 650) { this.room = room; this.pace = pace; this.timer = 0; this.seated = new Map(); }
    /** Call after every change at the table. */
    poke() {
      const r = this.room;
      for (const s of r.seats) if (s.bot && !this.seated.has(s.id)) { const c = {push() {}, bot: true}; this.seated.set(s.id, c); r.clients.set(c, s.id); }
      for (const id of [...this.seated.keys()]) if (!r.seat(id)) { r.clients.delete(this.seated.get(id)); this.seated.delete(id); }
      clearTimeout(this.timer);
      if (r.g && r.g.turn !== "over" && this.seated.size) this.timer = setTimeout(() => this.step(), this.pace * (r.g.turn === "x" ? 1.4 : 1));
    }
    stop() { clearTimeout(this.timer); }
    step() {
      const r = this.room, g = r.g;
      if (!g || g.turn === "over") return false;
      const say = (s, m) => { r.handle(this.seated.get(s.id), m); return true; };
      const x = r.seat(g.xseat);
      if (x && x.bot) {
        if (!r.botx || r.botx.game !== g.id) r.botx = {game: g.id, x0: pick(START_X), path: []};
        const b = r.botx, at = b.path.length ? b.path[b.path.length - 1] : b.x0, busy = g.pawns.map(p => p[1]);
        const stuck = g.turn === "x" && !xCanMove(at, busy, g.black > 0);
        if (stuck && g.second) return say(x, {t: "stuck"});
        if (busy.includes(at) || g.turn === "check" || stuck) return say(x, {t: "reveal", x0: b.x0, path: b.path});
        if (g.turn === "x") {
          const m = mrx(g, at, x.bot);
          b.path.push(m.to);
          return say(x, {t: "mv", k: m.k, d: m.d, at: SURFACE.includes(b.path.length) ? m.to : 0});
        }
      }
      if (g.turn !== "d") return false;
      // Police go with the people at the table; bots move them only among themselves.
      const people = r.seats.some(s => !s.bot && s.id !== g.xseat && r.clientOf(s.id));
      const mine = g.pawns.map((p, i) => i).filter(i => {
        const p = g.pawns[i], s = p[0] && r.seat(p[0]);
        return !p[3] && (s ? s.bot : !people);
      });
      const bot = r.seats.find(s => s.bot && s.id !== g.xseat);
      if (!bot || !mine.length) return false;
      const m = detective(g, mine, bot.bot);
      if (!m) return false;
      const owner = r.seat(g.pawns[m[0]][0]) || bot;
      return say(owner, {t: "mv", p: m[0], to: m[1], k: m[2]});
    }
  }
  return {Driver, LEVELS, suspects, T};
})();
