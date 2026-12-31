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
    clearInterval(this.wait); clearInterval(this.beat); clearInterval(this.again); clearTimeout(this.heir);
    if (this.link) { const l = this.link; this.link = null; l.close(); }
  }

  /** This lobby is over for us: drop every copy kept in this browser. */
  forget() {
    const solo = this.room && this.room.solo;
    if (this.room) this.room.onChange = () => {};      // and write no new ones
    for (const k of solo ? ["sy-solo"] : ["sy-table", "sy-backup", "sy-seen"]) try { localStorage.removeItem(k); } catch {}
  }

  // ---- from the page
  send(text) {
    let m = JSON.parse(text);
    if (m.t === "solo") return this.host({code: "Solo", seats: [], next: 1, wantx: 0, g: null, solo: true}, m);
    if (m.t === "create") return this.create(m);
    if (m.t === "join" || m.t === "watch" || m.t === "resume") {
      let saved = null; try { saved = JSON.parse(localStorage.getItem(m.solo ? "sy-solo" : "sy-table")); } catch {}
      if (m.solo) return saved ? this.host(saved, m) : this.give({t: "gone"});
      if (m.t === "resume" && saved && Line.same(saved.code) === Line.same(m.code)) return this.reopen(saved, m, true);
      return void this.guest(m);
    }
    if (m.t === "ping" && !this.room && !this.link) return;
    if (m.t === "leave" && !(this.room && !this.room.solo)) this.forget();
    if (m.t === "leave" && this.room) {
      const room = this.room;
      if (room.solo) return void setTimeout(() => this.close());
      room.handle(this.self, m); this.forget();
      // The lobby goes on in the next player's tab. Without one it is over, unless
      // somebody is just reconnecting: then their copy of the table takes over.
      const heir = room.deputy();
      if (heir) heir.push({t: "lead", table: room.save()});
      else if (!room.seats.some(q => !q.bot && !q.left)) for (const c of room.clients.keys()) c.push({t: "gone"});
      this.self = null; setTimeout(() => { if (this.room === room) this.drop(); }, 300); return;
    }
    if (m.t === "mv" && this.g && this.g.xseat === this.me) {
      const s = Secret.get(this.g);
      s.path.push(m.to); Secret.save(s);
      m = {t: "mv", k: m.k, d: m.d, at: Table.SURFACE.includes(s.path.length) ? m.to : 0};
    }
    this.pass(m);
    // No answer to a move: ask how things stand. Relays may lose a message.
    if (m.t === "mv" || m.t === "start") this.ask();
    if (m.t === "leave") this.drop();
  }
  ask() { clearInterval(this.wait); this.wait = setInterval(() => this.pass({t: "sync"}), 1500); }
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
  async reopen(saved, first, unsure) {
    if (Date.now() - saved.active > OnlineSocket.IDLE) { this.forget(); return this.give({t: "gone", why: "idle"}); }
    if (await this.claim(saved.code)) { if (this.readyState === 1) this.host(saved, first, unsure); }
    else this.guest(first);
  }
  /** Run the lobby from here on, from the copy the last host sent. */
  takeOver(table) {
    const first = {t: "resume", token: this.token, code: table.code};
    this.drop(); this.fresh = true;
    this.reopen({...table, epoch: table.epoch + 1}, first, false);
  }
  /** Another tab runs this lobby now, or holds another one with the same name. */
  giveWay(same) {
    this.forget();
    if (same) return this.close();             // the page reconnects, as a player
    this.drop(); this.give({t: "gone"});
  }
  async host(saved, first, unsure) {
    if (!saved) this.drop();
    const solo = saved && saved.solo, line = solo ? null : await Line.to((saved || first).code);
    if (this.readyState !== 1) return;
    const me = String(Math.random()), room = this.room = new Table.Room(saved || {code: String(first.code).trim().replace(/\s+/g, " ").slice(0, 24), seats: [], next: 1, wantx: 0, g: null});
    const bots = this.bots = new Bots.Driver(room);
    room.onChange = r => { try { localStorage.setItem(r.solo ? "sy-solo" : "sy-table", JSON.stringify(r.save())); } catch {} bots.poke(); };
    room.local = this.self = {push: m => { const copy = JSON.stringify(m); queueMicrotask(() => { if (this.room === room && !room.over) this.take(JSON.parse(copy)); }); }};
    if (solo) { if (first.t === "solo") room.startSolo(this.self, first); else room.handle(this.self, first); return; }
    const say = () => this.relay.beacon({u: room.uid, e: room.epoch, id: me, held: this.relay.held});
    this.relay = Relay.host({
      // Away long enough for somebody else to have taken over? Listen before answering.
      onUp: away => { if (away > 10000 && away < 1e11 || unsure) this.relay.hold(1500); unsure = false; setTimeout(say); },
      onBeacon: m => {
        if (m.id === me || this.room !== room) return;
        const same = m.u === room.uid;
        const lose = same ? m.e > room.epoch || m.e === room.epoch && m.id > me : this.relay.held || !m.held && m.id > me;
        if (lose) this.giveWay(same); else say();
      },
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
    clearInterval(this.beat);
    this.beat = setInterval(() => {
      if (this.room !== room) return;
      say();
      if (Date.now() - room.active < OnlineSocket.IDLE || !this.relay.up || this.relay.held) return;
      for (const c of room.clients.keys()) if (c !== this.self) c.push({t: "gone", why: "idle"});
      room.over = true; this.forget(); this.give({t: "gone", why: "idle"}); setTimeout(() => { if (this.room === room) this.drop(); }, 300);
    }, 10000);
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
      deliver: m => { if (m.t === "you" || m.t === "err" || m.t === "gone") clearInterval(this.again); clearTimeout(this.timer); clearTimeout(this.heir); if (this.link === l) this.take(m); },
      closed: () => { if (this.link === l) { this.link = null; this.close(); } },
      onNoRelay: () => this.give({t: "err", m: "No relay answers on this network. Try another one."}),
    });
    clearInterval(this.again);                 // no seat yet? ask again, the relay may have lost it
    this.again = setInterval(() => { if (this.link === l) l.send(first); }, 3000);
    // Somebody who already has a seat keeps trying for as long as it takes: the
    // host's phone may be asleep. Everybody else hears soon that nobody answers.
    const keep = first.t === "resume" && !first.soft, get = k => { try { return JSON.parse(localStorage.getItem(k)); } catch { return null; } };
    if (keep && Date.now() - (get("sy-seen") || Infinity) > OnlineSocket.IDLE) { this.drop(); this.forget(); return this.give({t: "gone", why: "idle"}); }
    // Next in line, and nobody answers although the relay does: the host is gone.
    const copy = keep && get("sy-backup");
    if (copy && Line.same(copy.code) === Line.same(first.code)) this.heir = setTimeout(() => {
      if (this.link === l && l.up) { this.token = first.token; this.takeOver(copy); }
    }, 5000);
    this.timer = setTimeout(() => {
      if (this.link !== l) return;
      if (keep) return this.close();
      this.drop(); this.give({t: "gone"});
    }, keep ? 20000 : 12000);
  }

  // ---- to the page
  take(m) {
    if (m.t === "backup") { try { localStorage.setItem("sy-backup", JSON.stringify(m.table)); } catch {} return; }
    if (m.t === "lead") return this.takeOver(m.table);
    if (m.t === "gone") { this.forget(); if (this.link) this.drop(); }
    if (m.t === "you") { this.me = m.id; this.token = m.token; }
    else if (m.t === "err") this.fresh = true;
    else if (m.t === "pong") {
      try { if (localStorage.getItem("sy-seen")) localStorage.setItem("sy-seen", Date.now()); } catch {}
      if (this.v && m.v !== this.v) this.pass({t: "sync"}); }
    else if (m.t === "s") {
      this.v = m.v;
      try { localStorage.setItem("sy-seen", Date.now()); if (m.seats.find(q => q[0] === m.host) && this.link && !this.next(m)) localStorage.removeItem("sy-backup"); } catch {}
      if (m.sync) this.fresh = true;           // the full truth, asked for after our last move
      this.g = m.g;
      if (m.g && this.me && m.g.xseat === this.me && m.g.turn !== "over" && !this.fill(m.g)) return;     // keep asking
      clearInterval(this.wait);
    }
    this.give(m);
  }
  /** Are we the next in line? Then our copy of the table counts. */
  next(m) { const s = m.seats.find(q => !q[4] && q[3] && q[0] !== m.host); return !!s && s[0] === this.me; }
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
    if (this.sent === key && Date.now() - this.sentAt < 1200) return;
    this.sent = key; this.sentAt = Date.now();
    queueMicrotask(() => { this.pass(m); this.ask(); });         // the answer, or the lack of one, brings us back here
  }
}
OnlineSocket.IDLE = 3 * 3600e3;                // nobody did anything for this long: the lobby closes
