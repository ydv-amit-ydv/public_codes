// Online version only: stands in for the WebSocket to the Flask server, so the
// rest of the page does not notice the difference. The tab that creates a game
// runs it (table.js); the others reach that tab through free public relays
// (relay.js). Mr. X's station stays in Mr. X's own browser until it surfaces.
const Secret = {
  // {game, x0, path}: kept across a reload of Mr. X's tab
  load(id) { try { const s = JSON.parse(localStorage.getItem("sy-x")); return s && s.game === id ? s : null; } catch { return null; } },
  save(s) { try { localStorage.setItem("sy-x", JSON.stringify(s)); } catch {} this.now = s; },
  now: null,
  get(g) {
    if (this.now && this.now.game === g.id) return this.now;
    let s = this.load(g.id);
    if (!s && !g.log.length) s = {game: g.id, x0: Table.START_X[Table.rand(Table.START_X.length)], path: []};
    if (s) this.save(s);
    return s;
  },
};

class OnlineSocket {
  constructor() {
    this.readyState = 0; this.me = 0; this.g = null; this.fresh = true; this.link = null; this.room = null; this.sent = "";
    setTimeout(() => { if (this.readyState === 0) { this.readyState = 1; this.onopen(); } }, 0);
  }
  give(m) { if (this.readyState === 1) this.onmessage({data: JSON.stringify(m)}); }
  close() {
    if (this.readyState === 3) return;
    this.readyState = 3; this.drop(); if (this.onclose) this.onclose();
  }
  drop() {
    this.turn = null;
    clearTimeout(this.timer);
    if (this.room) { this.bots.stop(); if (this.relay) this.relay.close(); this.room = this.relay = null; }
    if (this.free) { this.free(); this.free = null; }
    clearTimeout(this.wait);
    if (this.link) { const l = this.link; this.link = null; l.close(); }
  }

  // ---- from the page
  send(text) {
    let m = JSON.parse(text);
    if (m.t === "solo") return this.host({code: "Solo", seats: [], next: 1, wantx: 0, g: null, solo: true}, m);
    if (m.t === "create") return this.create(m);
    if (m.t === "join" || m.t === "watch" || m.t === "resume") {
      let saved = null; try { saved = JSON.parse(localStorage.getItem(m.solo ? "sy-solo" : "sy-table")); } catch {}
      if (m.solo) return saved ? this.host(saved, m) : this.give({t: "gone"});
      if (m.t === "resume" && saved && Line.same(saved.code) === Line.same(m.code)) return this.reopen(saved, m);
      return void this.guest(m);
    }
    if (m.t === "ping" && !this.room && !this.link) return;
    if (m.t === "leave" && this.room) {
      // The game lives in this tab, so it ends for everybody.
      for (const c of this.room.clients.keys()) if (c !== this.self) c.push({t: "gone"});
      try { localStorage.removeItem(this.room.solo ? "sy-solo" : "sy-table"); } catch {}
      if (this.room.solo) return void setTimeout(() => this.close());
      this.self = null; setTimeout(() => this.drop(), 300); return;
    }
    if (m.t === "mv" && this.g && this.g.xseat === this.me) {
      const s = Secret.get(this.g);
      s.path.push(m.to); Secret.save(s);
      m = {t: "mv", k: m.k, d: m.d, at: Table.SURFACE.includes(s.path.length) ? m.to : 0};
    }
    this.pass(m);
    // No answer to a move: ask how things stand. Relays may lose a message.
    if (m.t === "mv" || m.t === "start") { clearTimeout(this.wait); this.wait = setTimeout(() => this.pass({t: "sync"}), 3000); }
    if (m.t === "leave") this.drop();
  }
  pass(m) { if (this.room) this.room.handle(this.self, m); else if (this.link) this.link.send(m); }

  // ---- this tab runs the game
  // The game is saved in this browser, so it survives a reload, a crash or a closed
  // tab. The lock makes sure only one tab runs it, and keeps browsers from freezing it.
  async claim(code) {
    if (!navigator.locks) return true;
    const waitFor = () => new Promise(done => {
      navigator.locks.request("sy-" + Line.same(code), {ifAvailable: true}, lock => {
        if (!lock) return done(false);
        return new Promise(free => { this.free = free; done(true); });
      }).catch(() => done(true));
    });
    for (let i = 0; i < 5; i++) {               // a reloading tab needs a moment to let go
      if (await waitFor()) return true;
      await new Promise(r => setTimeout(r, 200));
    }
    return false;
  }
  async create(m) {
    const turn = this.turn = {}, line = await Line.to(m.code);
    const taken = await Relay.exists({prefix: line.topic, code: "r", line});
    if (this.turn !== turn || this.readyState !== 1) return;
    if (taken) return this.give({t: "err", m: "A lobby with that name is already open. Enter it, or pick another name."});
    this.host(null, m);
  }
  async reopen(saved, first) {
    if (await this.claim(saved.code)) { if (this.readyState === 1) this.host(saved, first); }
    else this.guest(first);
  }
  async host(saved, first) {
    if (!saved) this.drop();
    const solo = saved && saved.solo, line = solo ? null : await Line.to((saved || first).code);
    if (this.readyState !== 1) return;
    const room = this.room = new Table.Room(saved || {code: String(first.code).trim().replace(/\s+/g, " ").slice(0, 24), seats: [], next: 1, wantx: 0, g: null});
    const bots = this.bots = new Bots.Driver(room);
    room.onChange = r => { try { localStorage.setItem(r.solo ? "sy-solo" : "sy-table", JSON.stringify(r.save())); } catch {} bots.poke(); };
    this.self = {push: m => { const copy = JSON.stringify(m); queueMicrotask(() => this.take(JSON.parse(copy))); }};
    if (solo) { if (first.t === "solo") room.startSolo(this.self, first); else room.handle(this.self, first); return; }
    this.relay = Relay.host({
      prefix: line.topic, code: () => "r", line,
      connect: o => {
        const c = {push: o.send};
        return {message: m => {
          const entering = m.t === "join" || m.t === "resume" || m.t === "watch";
          if (!entering && m.t !== "ping" && !room.clients.has(c)) return o.kick();   // knows us from before a reload
          if (m.t !== "create") room.handle(c, m);
        }, close: () => room.gone(c, false)};
      },
    });
    if (!saved) this.claim(room.code);
    room.handle(this.self, first);
    setTimeout(() => { if (this.room === room && !this.relay.up) this.give({t: "err", m: "No relay answers. Others cannot join from here yet."}); }, 8000);
  }
  // ---- the game runs in somebody else's tab
  async guest(first) {
    this.drop();
    const turn = this.turn = {}, line = await Line.to(first.code);
    if (this.turn !== turn || this.readyState !== 1) return;
    const l = this.link = Relay.guest({
      prefix: line.topic, code: "r", line, first,
      deliver: m => { clearTimeout(this.timer); if (this.link === l) this.take(m); },
      closed: () => { if (this.link === l) { this.link = null; this.close(); } },
      onNoRelay: () => this.give({t: "err", m: "No relay answers on this network. Try another one."}),
    });
    // Somebody who already has a seat keeps trying for as long as it takes: the
    // host's phone may be asleep. Everybody else hears soon that nobody answers.
    const keep = first.t === "resume" && !first.soft;
    this.timer = setTimeout(() => {
      if (this.link !== l) return;
      if (keep) return this.close();
      this.drop(); this.give({t: "gone"});
    }, keep ? 20000 : 12000);
  }

  // ---- to the page
  take(m) {
    if (m.t === "you") this.me = m.id;
    else if (m.t === "err") this.fresh = true;
    else if (m.t === "pong") { if (this.v && m.v !== this.v) this.pass({t: "sync"}); }
    else if (m.t === "s") {
      clearTimeout(this.wait); this.v = m.v;
      if (m.sync) this.fresh = true;           // the full truth, asked for after our last move
      this.g = m.g;
      if (m.g && this.me && m.g.xseat === this.me && m.g.turn !== "over" && !this.fill(m.g)) return;
    }
    this.give(m);
  }
  /** The page is back in view: find out at once whether the connection still lives. */
  check() { if (this.relay && this.room) this.relay.check(); if (this.link) { this.link.check(); this.pass({t: "sync"}); } }
  /** Add what only Mr. X knows. False = an old state from before our last move. */
  fill(g) {
    const s = Secret.get(g), n = g.log.length;
    if (s && s.path.length > n) {
      if (!this.fresh) return false;
      s.path.length = n; Secret.save(s);         // that move was refused or never arrived
    }
    this.fresh = false;
    if (!s || s.path.length < n) { this.reveal(g, {t: "reveal", path: null}); g.x = g.x0 = 0; g.turn = "check"; return true; }
    g.x0 = s.x0; g.x = n ? s.path[n - 1] : s.x0;
    g.log.forEach((l, i) => { l[1] = s.path[i]; });
    const busy = g.pawns.map(p => p[1]), free = Table.xCanMove(g.x, busy, g.black > 0);
    if (g.second && !free) this.reveal(g, {t: "stuck"});
    else if (busy.includes(g.x) || g.turn === "check" || g.turn === "x" && !free) {
      this.reveal(g, {t: "reveal", x0: s.x0, path: s.path}); g.turn = "check";
    }
    return true;
  }
  reveal(g, m) {
    const key = [g.id, g.round, g.turn, g.log.length, m.t].join();
    if (this.sent !== key) { this.sent = key; queueMicrotask(() => this.pass(m)); }
  }
}
