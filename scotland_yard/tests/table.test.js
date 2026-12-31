// Random complete games against web/table.js:  node tests/table.test.js board.json
"use strict";
const fs = require("fs"), path = require("path"), assert = require("assert");
const board = fs.readFileSync(process.argv[2], "utf8");
const Table = new Function("BOARD", fs.readFileSync(path.join(__dirname, "../web/table.js"), "utf8") + ";return Table")(JSON.parse(board));
const B = JSON.parse(board), L = {};
for (const k of "tbuw") for (const r of B[k]) for (const [a, b] of [[r[0], r.at(-1)], [r.at(-1), r[0]]]) (L[a] ??= {t: [], b: [], u: [], w: []})[k].push(b);
const pick = a => a[Math.floor(Math.random() * a.length)];
const ends = {};
for (let round = 0; round < 500; round++) {
  const players = 2 + round % 5, room = new Table.Room({code: "x", seats: [], next: 1, wantx: 0, g: null});
  const cs = Array.from({length: players}, () => ({push(m) { if (m.t === "s") this.s = m; else if (m.t === "err") throw Error(m.m); }}));
  cs.forEach((c, i) => room.handle(c, {t: i ? "join" : "create", name: "P" + i}));
  room.handle(cs[0], {t: "start"});
  const g = () => cs[0].s.g, xc = cs[g().xseat - 1];
  assert(g().pawns.length === Math.max(4, players - 1));
  const x0 = pick(Table.START_X); let at = x0; const route = [];
  const show = () => room.handle(xc, {t: "reveal", x0, path: route});
  while (g().turn !== "over") {
    const s = g(), busy = s.pawns.map(p => p[1]);
    if (s.turn !== "over") assert(!("x" in s) && s.log.every((l, i) => !l[1] === !Table.SURFACE.includes(i + 1)));
    if (busy.includes(at) || s.turn === "check") { show(); continue; }
    if (s.turn === "x") {
      if (!Table.xCanMove(at, busy, s.black > 0)) { room.handle(xc, {t: s.second ? "stuck" : "reveal", x0, path: route}); continue; }
      const opts = [..."tbuw"].flatMap(k => L[at][k].filter(n => !busy.includes(n) && (k !== "w" || s.black)).map(n => [n, k === "w" ? "x" : k]));
      const [to, k] = pick(opts), i = route.push(to); at = to;
      room.handle(xc, {t: "mv", k, d: !s.second && s.double && Math.random() < .2 ? 1 : 0, at: Table.SURFACE.includes(i) ? to : 0});
    } else {
      const opts = s.pawns.flatMap((p, i) => p[3] ? [] : ["t", "b", "u"].flatMap((k, j) => p[2] < 0 || s.wallets[p[2]][j] ? L[p[1]][k].filter(n => !busy.includes(n)).map(n => [i, n, k]) : []));
      const [i, to, k] = pick(opts), who = s.pawns[i][0];
      room.handle(who ? cs[who - 1] : cs.find(c => c !== xc), {t: "mv", p: i, to, k});
    }
  }
  const s = g(); assert(s.round <= 22 && s.wallets.flat().every(n => n >= 0) && s.black >= 0 && s.double >= 0);
  assert(s.x === at && !/add up|gave up/.test(s.why), s.why);
  const why = s.why.replace(/\d+/g, "#"); ends[why] = (ends[why] || 0) + 1;
}
// A made-up route is noticed.
const room = new Table.Room({code: "x", seats: [], next: 1, wantx: 0, g: null}), errs = [], a = {push(m) { if (m.t === "s") this.s = m; }}, b = {push(m) { if (m.t === "s") this.s = m; else if (m.t === "err") errs.push(m.m); }};
room.handle(a, {t: "create", name: "A"}); room.handle(b, {t: "join", name: "B"}); room.handle(a, {t: "wantx", id: 1});
room.handle(b, {t: "start"}); assert(errs.length === 1);
room.handle(a, {t: "start"}); room.handle(a, {t: "mv", k: "u", at: 0});
room.handle(a, {t: "reveal", x0: 35, path: [1]});
assert(a.s.g.winner === "d" && /add up/.test(a.s.g.why));
// Coming back by name: only to an empty seat of a running game, never Mr. X's.
const r2 = new Table.Room({code: "x", seats: [], next: 1, wantx: 0, g: null}), tab = () => ({push(m) { if (m.t === "s") this.s = m; else if (m.t === "you") this.id = m.id; else if (m.t === "err") this.e = m.m; }}), [p, q, w] = [tab(), tab(), tab()];
r2.handle(p, {t: "create", name: "A"}); r2.handle(q, {t: "join", name: "B"}); r2.handle(p, {t: "wantx", id: 1}); r2.handle(p, {t: "start"});
r2.handle(w, {t: "join", name: "b"}); assert(/started/.test(w.e));
r2.gone(q); r2.handle(w, {t: "join", name: "b"}); assert(w.id === 2);
r2.gone(p); w.e = ""; const z = tab(); r2.handle(z, {t: "join", name: "A"}); assert(/Mr. X can only/.test(z.e));
console.log("500 games ok", ends);
