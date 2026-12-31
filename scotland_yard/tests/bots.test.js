// Bots against bots:  node tests/bots.test.js board.json [games per pairing]
"use strict";
const fs = require("fs"), path = require("path"), assert = require("assert");
const src = f => fs.readFileSync(path.join(__dirname, "../web", f), "utf8");
const {Table, Bots} = new Function("BOARD", src("table.js") + src("bots.js") + ";return {Table, Bots}")(JSON.parse(fs.readFileSync(process.argv[2], "utf8")));
const GAMES = +process.argv[3] || 10;
let moves = 0, spent = 0, slowest = 0;
function game(xl, dl, n) {
  const r = new Table.Room({code: "t", seats: [], next: 1, wantx: 1, g: null}), errs = [];
  for (let i = 0; i <= n; i++) r.addBot(i ? dl : xl);
  const b = new Bots.Driver(r, 1e6); r.onChange = () => {}; b.poke(); b.stop();
  for (const c of b.seated.values()) c.push = m => m.t === "err" && errs.push(m.m);
  r.begin();
  while (r.g.turn !== "over") {
    if (r.botx && r.botx.game === r.g.id && r.g.turn === "d") {
      const at = r.botx.path.at(-1);          // the deduction never loses Mr. X
      assert(r.g.pawns.some(p => p[1] === at) || Bots.suspects(r.g).has(at));
    }
    const t = performance.now(); assert(b.step(), "nobody moved"); const q = performance.now() - t;
    moves++; spent += q; slowest = Math.max(slowest, q);
    assert(!errs.length, errs[0]);
  }
  assert(!/add up|gave up/.test(r.g.why), r.g.why);
  return r.g.winner === "x";
}
const rate = (x, d, n) => { let w = 0; for (let i = 0; i < GAMES; i++) w += game(x, d, n); return Math.round(100 * w / GAMES); };
console.log("Mr. X wins, % (rows Mr. X, columns detectives easy / normal / hard), 4 detectives");
for (const x of Bots.LEVELS) console.log(" ", x.padEnd(7), Bots.LEVELS.map(d => String(rate(x, d, 4)).padStart(4)).join(""));
console.log("normal against normal by number of detectives 1-5:", [1, 2, 3, 4, 5].map(n => rate("normal", "normal", n)).join(" "));
console.log("hard against hard by number of detectives 1-5:", [1, 2, 3, 4, 5].map(n => rate("hard", "hard", n)).join(" "));
console.log(`${moves} moves, ${(spent / moves).toFixed(2)} ms on average, slowest ${slowest.toFixed(0)} ms`);
