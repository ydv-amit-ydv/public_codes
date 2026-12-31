// Online version only: the lobby and the rules, run by the tab that created the
// game. It mirrors engine.py and rooms.py with one big difference: this tab does
// NOT know where Mr. X is. Mr. X's own browser keeps that to itself (online.js)
// and hands over the whole route at the end, which is then checked here.
const Table = (() => {
  const N = BOARD.pos.length - 1, ROUNDS = 22, SURFACE = [3, 8, 13, 18, 24], SLOT = {t: 0, b: 1, u: 2};
  const START_X = [35, 45, 51, 71, 78, 104, 106, 127, 132, 146, 166, 170, 172];
  const START_D = [13, 26, 29, 34, 50, 53, 91, 94, 103, 112, 117, 123, 138, 141, 155, 174];
  const TICKETS = [11, 8, 4], COLOURS = ["red", "blue", "green", "yellow", "violet", "orange"];
  const LINKS = Array.from({length: N + 1}, () => ({t: [], b: [], u: [], w: []}));
  for (const k of "tbuw") for (const r of BOARD[k]) { const a = r[0], b = r[r.length - 1]; LINKS[a][k].push(b); LINKS[b][k].push(a); }
  const linked = (a, b, k) => k === "x" ? [..."tbuw"].some(q => LINKS[a][q].includes(b)) : LINKS[a][k].includes(b);

  const rand = n => { const u = new Uint32Array(1), top = 2 ** 32 - 2 ** 32 % n; do crypto.getRandomValues(u); while (u[0] >= top); return u[0] % n; };
  const word = (n, chars = "ABCDEFGHJKLMNPQRSTUVWXYZ") => Array.from({length: n}, () => chars[rand(chars.length)]).join("");
  class Illegal extends Error {}
  const no = t => { throw new Illegal(t); };

  /** Can Mr. X leave this station at all? */
  function xCanMove(at, busy, black) { return [...(black ? "tbuw" : "tbu")].some(k => LINKS[at][k].some(n => !busy.includes(n))); }

  // ---- the game, as far as everybody may know it. Plain data, so it survives a reload.
  function newGame(x, detectives) {
    const n = detectives.length;
    if (n < 1 || n > 5) no("The game needs 2 to 6 players.");
    const owners = n === 1 ? [[detectives[0], 0], [detectives[0], 0]] : detectives.map((s, i) => [s, i]);
    while (owners.length < 4) owners.push([0, -1]);
    const spots = [...START_D];
    return {
      id: word(8), round: 1, turn: "x", xseat: x, black: 5, double: n === 5 ? 3 : 2, second: false,
      pawns: owners.map(([s, w]) => [s, spots.splice(rand(spots.length), 1)[0], w, 0]),
      wallets: n === 1 ? [TICKETS.map(t => 2 * t)] : detectives.map(() => [...TICKETS]),
      log: [], busy: [], end: "",
    };
  }
  const occupied = g => g.pawns.map(p => p[1]);
  const pawnCan = (g, p, busy) => ["t", "b", "u"].some(k => (p[2] < 0 || g.wallets[p[2]][SLOT[k]]) && LINKS[p[1]][k].some(n => !busy.includes(n)));

  function xMove(g, m) {
    if (g.turn !== "x") no("It is not Mr. X's turn.");
    if (m.d && g.second) no("Only one double move per round.");
    if (m.d && !g.double) no("No double-move tickets left.");
    if (m.k === "x" ? !g.black : !(m.k in SLOT)) no("No such ticket left.");
    const surfaced = SURFACE.includes(g.log.length + 1), busy = occupied(g);
    if (surfaced && (!Number.isInteger(m.at) || m.at < 1 || m.at > N || busy.includes(m.at))) no("Mr. X has to surface on a free station.");
    if (m.k === "x") g.black--;
    if (m.d) g.double--;
    g.log.push([m.k, surfaced ? m.at : 0, m.d || g.second ? 1 : 0]);
    g.busy.push(busy);
    g.second = !!m.d;
    if (!g.second) detectivesTurn(g);
  }
  function detectivesTurn(g) {
    g.second = false; g.turn = "d";
    for (const p of g.pawns) p[3] = 0;
    const busy = occupied(g);
    if (!g.pawns.some(p => pawnCan(g, p, busy))) { g.turn = "check"; g.end = "No detective can move any more."; }
  }
  function pawnMove(g, i, to, k) {
    if (g.turn !== "d") no("It is not the detectives' turn.");
    const p = g.pawns[i];
    if (p[3]) no("That piece has already moved this round.");
    if (!(k in SLOT) || !LINKS[p[1]][k].includes(to)) no("That ticket does not go there.");
    if (occupied(g).includes(to)) no("Another piece is standing there.");
    if (p[2] >= 0) { if (!g.wallets[p[2]][SLOT[k]]) no("No tickets of that kind left."); g.wallets[p[2]][SLOT[k]]--; }
    p[1] = to; p[3] = 1;
    const busy = occupied(g);
    if (g.pawns.some(q => !q[3] && pawnCan(g, q, busy))) return;
    if (g.round === ROUNDS) { g.turn = "check"; g.end = `Mr. X stayed free for all ${ROUNDS} rounds.`; }
    else { g.round++; g.turn = "x"; }
  }
  /** Mr. X's browser says the game is over and shows the route as proof. */
  function reveal(g, m) {
    if (g.turn === "over") return;
    const finish = (winner, why, path) => {
      Object.assign(g, {turn: "over", winner, why});
      if (path) { g.x0 = m.x0; g.x = path.length ? path[path.length - 1] : m.x0; g.log.forEach((l, i) => { l[1] = path[i]; }); }
      else { g.x0 = g.x = 0; }
    };
    const path = Array.isArray(m.path) ? m.path : null;
    if (!path) return finish("d", "Mr. X lost the trail and gave up.");
    let at = m.x0, ok = START_X.includes(at) && path.length === g.log.length;
    for (let i = 0; ok && i < path.length; i++) {
      const [k, seen] = g.log[i], to = path[i];
      ok = Number.isInteger(to) && linked(at, to, k) && !g.busy[i].includes(to) && (!SURFACE.includes(i + 1) || seen === to);
      at = to;
    }
    if (!ok) return finish("d", "Mr. X's route did not add up.");
    const busy = occupied(g);
    if (busy.includes(at)) finish("d", `Mr. X was caught at station ${at}.`, path);
    else if (g.turn === "check") finish("x", g.end, path);
    else if (g.turn === "x" && !g.second && !xCanMove(at, busy, g.black > 0)) finish("d", `Mr. X is surrounded at station ${at}.`, path);
  }

  // ---- the table: seats and connections. A client is {push(obj)}.
  class Room {
    constructor(saved) {
      Object.assign(this, saved);
      this.uid = this.uid || word(8); this.epoch = this.epoch || 1;   // which lobby, and how often it changed hands
      this.active = this.active || Date.now();                         // when a person last did something
      this.local = null;               // the client of the tab that runs this
      this.v = Date.now();             // goes up with every change, also across a reload
      this.clients = new Map();        // client -> seat id, 0 = watching
      this.onChange = () => {};
    }
    save() { return {code: this.code, seats: this.seats, next: this.next, wantx: this.wantx, g: this.g, solo: this.solo, botx: this.botx, uid: this.uid, epoch: this.epoch, active: this.active}; }
    /** The player whose tab runs the lobby. */
    get boss() { return this.local ? this.clients.get(this.local) || 0 : 1; }
    /** The next in line: gets a copy of the table, and runs it if this tab goes away. */
    deputy() { const s = this.seats.find(s => !s.bot && s.id !== this.boss && this.clientOf(s.id)); return s ? this.clientOf(s.id) : null; }
    seat(id) { return this.seats.find(s => s.id === id); }
    clientOf(id) { for (const [c, s] of this.clients) if (s === id) return c; return null; }
    state() {
      let g = null;
      if (this.g) { const {end, ...open} = this.g; g = open; }
      // Everybody gets the very same message: it holds no secrets.
      return JSON.parse(JSON.stringify({t: "s", v: this.v, code: this.code, host: this.boss, wantx: this.wantx, g,
        seats: this.seats.map(s => [s.id, s.name, s.colour, this.clientOf(s.id) || s.bot ? 1 : 0, s.bot || "", s.left || 0]), solo: this.solo ? 1 : 0}));
    }
    broadcast() {
      if (this.quiet) return;
      this.v++;
      const msg = this.state();
      for (const c of this.clients.keys()) c.push(msg);
      this.onChange(this);
      const d = !this.solo && this.local && this.deputy();
      if (d) d.push({t: "backup", table: JSON.parse(JSON.stringify(this.save()))});
    }
    attach(c, seat) {
      const old = this.clientOf(seat.id);
      if (old && old !== c) { this.clients.delete(old); old.push({t: "bye"}); }
      this.clients.set(c, seat.id); delete seat.left;
      c.push({t: "you", id: seat.id, token: seat.token, code: this.code, solo: this.solo ? 1 : 0});
      this.broadcast();
    }
    gone(c, leaving) {
      const id = this.clients.get(c);
      if (id === undefined) return;
      this.clients.delete(c);
      if (leaving && id) {
        if (!this.g) this.remove(id);
        else {
          this.seat(id).left = 1;
          if (id === this.g.xseat && this.g.turn !== "over") Object.assign(this.g, {turn: "over", winner: "d", why: "Mr. X left the game.", x: 0, x0: 0});
        }
      }
      this.broadcast();
    }
    remove(id) { this.seats = this.seats.filter(s => s.id !== id); if (this.wantx === id) this.wantx = 0; }
    dropAbsent() { for (const s of [...this.seats]) if (!s.bot && !this.clientOf(s.id)) this.remove(s.id); }
    handle(c, m) {
      if (!m || typeof m !== "object") return;
      if (m.t !== "ping" && m.t !== "sync" && m.t !== "resume" && !c.bot || m.a) this.active = Date.now();
      if (m.t === "ping") return c.push({t: "pong", v: this.v});
      if (m.t === "sync") return this.clients.has(c) && c.push({...this.state(), sync: 1});
      try {
        if (m.t === "join" || m.t === "create") this.join(c, m);
        else if (m.t === "resume") {
          const s = this.seats.find(s => s.token === m.token);
          if (!s || m.soft && this.clientOf(s.id)) return c.push({t: "gone"});
          this.attach(c, s);
        } else if (m.t === "watch") { this.clients.set(c, 0); c.push({t: "you", id: 0, code: this.code}); this.broadcast(); }
        else if (m.t === "leave") this.gone(c, true);
        else { const s = this.seat(this.clients.get(c)); if (s && this.act(s, m)) this.broadcast(); }
      } catch (e) {
        if (!(e instanceof Illegal)) throw e;
        c.push({t: "err", m: e.message});
        if (m.t === "mv") this.broadcast();
      }
    }
    join(c, m) {
      const here = this.seat(this.clients.get(c));
      if (here) return this.attach(c, here);     // asked twice
      let name = String(m.name || "").split(/\s+/).filter(Boolean).join(" ").slice(0, 16);
      if (!name) no("Please enter your name.");
      // In a running game, the name of a player who dropped out gets that seat back.
      const own = this.g && this.seats.find(s => s.name.toLowerCase() === name.toLowerCase() && !this.clientOf(s.id));
      if (own && own.id === this.g.xseat) no("Mr. X can only come back in the browser they played in.");
      if (own) return this.attach(c, own);
      if (this.g) no("That game has already started. You can watch it.");
      if (this.seats.length) this.dropAbsent();
      if (this.seats.length >= 6) no("That table is full.");
      const used = this.seats.map(s => s.colour), names = this.seats.map(s => s.name.toLowerCase()), base = name;
      for (let n = 2; names.includes(name.toLowerCase()); n++) name = `${base.slice(0, 14)} ${n}`;
      const s = {id: this.next++, name, token: word(16), colour: COLOURS.includes(m.colour) && !used.includes(m.colour) ? m.colour : COLOURS.find(q => !used.includes(q))};
      this.seats.push(s); this.attach(c, s);
    }
    begin() {
      const x = this.wantx || this.seats[rand(this.seats.length)].id;
      this.g = newGame(x, this.seats.filter(q => q.id !== x).map(q => q.id));
    }
    /** One person against the computer: o = {name, colour, role: x|d|any, detectives, level}. */
    startSolo(c, o) {
      const n = Math.min(5, Math.max(1, o.detectives | 0)), x = o.role === "x" || o.role !== "d" && rand(2) === 0;
      this.solo = {level: o.level}; this.quiet = true;
      this.join(c, o);
      for (let i = 0; i < n; i++) this.addBot(o.level);
      this.wantx = x ? 1 : this.seats[1].id;
      this.begin(); this.quiet = false; this.broadcast();
    }
    addBot(level) {
      if (this.seats.length >= 6) no("That table is full.");
      const names = this.seats.map(s => s.name), colours = this.seats.map(s => s.colour);
      this.seats.push({id: this.next++, name: ["Ada", "Basil", "Cleo", "Dexter", "Edith"].find(n => !names.includes(n)) || "Bot " + this.next,
        token: word(16), bot: ["easy", "hard"].includes(level) ? level : "normal", colour: COLOURS.find(q => !colours.includes(q))});
    }
    act(s, m) {
      const g = this.g, host = s.id === this.boss;
      if (m.t === "mv") {
        if (!g) no("The game has not started.");
        if (s.id === g.xseat) { xMove(g, m); return true; }
        const p = Number.isInteger(m.p) && g.pawns[m.p], o = p && this.seat(p[0]);
        if (!p) no("No such piece.");
        if (o && o !== s && this.clientOf(o.id)) no(`${o.name} moves that piece.`);
        pawnMove(g, m.p, m.to, m.k); return true;
      }
      if (m.t === "reveal" && g && s.id === g.xseat) { reveal(g, m); return true; }
      if (m.t === "stuck" && g && s.id === g.xseat && g.second) { detectivesTurn(g); return true; }
      if (m.t === "say") {                     // a reaction, shown once and forgotten
        if (g && Number.isInteger(m.e) && m.e >= 0 && m.e < 6 && !(Date.now() - s.said < 700)) { s.said = Date.now(); for (const q of this.clients.keys()) q.push({t: "say", id: s.id, e: m.e}); }
        return false;
      }
      if (m.t === "again" && g && g.turn === "over") {
        this.g = null;
        if (this.solo) this.begin(); else this.wantx = 0;
        return true;
      }
      if (g) return false;
      if (m.t === "addbot" && host) { this.addBot(m.level); return true; }
      if (m.t === "dropbot" && host && (this.seat(m.id) || {}).bot) { this.remove(m.id); return true; }
      if (m.t === "colour" && COLOURS.includes(m.c)) {
        if (this.seats.some(q => q !== s && q.colour === m.c)) no("Somebody already has that colour.");
        s.colour = m.c; return true;
      }
      if (m.t === "wantx" && (m.id === 0 || this.seat(m.id))) {
        if (!host && !(m.id === s.id && !this.wantx || m.id === 0 && this.wantx === s.id)) no("Only the host can change who plays Mr. X.");
        this.wantx = m.id; return true;
      }
      if (m.t === "start") {
        if (!host) no("The host starts the game.");
        this.dropAbsent();
        if (this.seats.length < 2) no("You need at least two players.");
        this.begin(); return true;
      }
      return false;
    }
  }
  return {Room, LINKS, START_X, SURFACE, rand, xCanMove};
})();
