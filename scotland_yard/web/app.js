// Lobby, turns and panel. Legal moves are worked out here so a tap answers at
// once; the server checks every move and has the last word.
const $ = id => document.getElementById(id);
const COLOURS = {red: "#ff6b6b", blue: "#63a8ff", green: "#6fdc8c", yellow: "#ffe45c", violet: "#bb95ff", orange: "#ff9f45"};
const KIND = {t: "Taxi", b: "Bus", u: "Underground", x: "Black", w: "Ferry"};
const SURFACE = [3, 8, 13, 18, 24], ROUNDS = 22, SLOT = {t: 0, b: 1, u: 2};
const store = {
  get(k) { try { return localStorage.getItem("sy-" + k); } catch { return null; } },
  set(k, v) { try { v == null ? localStorage.removeItem("sy-" + k) : localStorage.setItem("sy-" + k, v); } catch {} },
};
/** Tiny element builder; text always goes in as text, never as HTML. */
function h(tag, props, ...kids) {
  const e = document.createElement(tag);
  for (const k in props) k in e && k !== "style" ? e[k] = props[k] : e.setAttribute(k, props[k]);
  e.append(...kids.filter(k => k != null && k !== false));
  return e;
}
/** Rebuild a part of the page only when what it shows has changed. */
const seen = {};
function part(id, key, build) {
  key = JSON.stringify(key);
  if (seen[id] === key) return;
  seen[id] = key; $(id).replaceChildren(...build().filter(Boolean));
}

let S = null, me = 0, sel = null, black = false, dbl = false, busy = false, lastTurn = "";

const ONLINE = typeof Relay !== "undefined", CODE = ONLINE ? 24 : 4;
const fromHash = () => { let t = location.hash.slice(1); try { t = decodeURIComponent(t); } catch {} return ONLINE ? t.slice(0, CODE) : t.slice(0, CODE).toUpperCase(); };
const sameCode = (a, b) => ONLINE ? Line.same(a) === Line.same(b) : a === b;
// ---- connection ----------------------------------------------------------
let ws, retry = 0, pinged = 0, session = null, homeNote = "", tablesTimer = 0;
try { session = JSON.parse(sessionStorage.getItem("sy")); } catch {}
function send(m) { if (ws && ws.readyState === 1) { ws.send(JSON.stringify(m)); return true; } toast("Reconnecting\u2026"); return false; }
function remember(v) {
  session = v; const j = JSON.stringify(v);
  try { v ? sessionStorage.setItem("sy", j) : sessionStorage.removeItem("sy"); } catch {}
  store.set("seat", v && v.token ? j : null);
}
function connect() {
  let old = null; try { old = JSON.parse(store.get("seat")); } catch {}
  // Games against the computer run in this page, with or without a server.
  const solo = pending || (session ? session.solo : old && old.solo && !fromHash());
  ws = ONLINE || solo ? new OnlineSocket() : new WebSocket((location.protocol === "https:" ? "wss://" : "ws://") + location.host + "/ws");
  ws.onopen = () => {
    retry = 0; $("net").textContent = "Connected"; ping();
    const code = fromHash();
    if (pending) { send(pending); pending = null; return; }
    if (session && !S) back();
    if (session) send(session.token ? {t: "resume", ...session} : {t: "watch", code: session.code});
    else if (old && !!old.solo === !!solo && (!code || !old.solo && sameCode(old.code, code))) send({t: "resume", soft: 1, ...old});
  };
  ws.onmessage = e => {
    const m = JSON.parse(e.data);
    if (m.t === "s") { S = m; busy = false; render(); news(); stayAwake(); }
    else if (m.t === "say") heard(m.id, m.e);
    else if (m.t === "you") {
      me = m.id; remember({code: m.code, token: m.token, solo: m.solo}); history.replaceState(null, "", m.solo ? location.pathname : "#" + encodeURIComponent(m.code));
    }
    else if (m.t === "err") { busy = false; toast(m.m); if (!S) { delete seen.card; render(); } }
    else if (m.t === "gone") {
      if (ONLINE && !session && !joining) return store.set("seat", null);   // an old seat nobody answers for; leave the form alone
      if (m.why === "idle") homeNote = "The lobby closed after 3 hours with nobody playing.";
      else if (session) homeNote = ONLINE ? "That lobby has closed." : "That game is no longer on the server.";
      else if (joining) homeNote = ONLINE ? "No open lobby has that name. Check the spelling." : "No game has that code. Check it and try again.";
      quit();
    }
    else if (m.t === "bye") { ws.onclose = null; ws.close(); S = null; stage("home"); part("card", "bye", () => [h("h1", {}, "Opened in another tab"), h("p", {}, "This game carries on there."), h("button", {className: "go", onclick: () => location.reload()}, "Play here instead")]); }
    else if (m.t === "pong") $("net").textContent = Math.max(1, Math.round(performance.now() - pinged)) + " ms";
  };
  ws.onclose = () => { $("net").textContent = ONLINE ? "Looking for the host\u2026" : "Reconnecting\u2026"; busy = false; if (!S && session) back(); setTimeout(connect, Math.min(3000, 150 * 2 ** retry++)); };
}
function ping() { pinged = performance.now(); if (ws.readyState === 1) ws.send(touched ? '{"t":"ping","a":1}' : '{"t":"ping"}'); touched = false; }
// Looking around the map counts as being there, an open page alone does not.
let touched = false;
for (const e of ["pointerdown", "keydown", "wheel"]) addEventListener(e, () => { touched = true; }, {passive: true, capture: true});
setInterval(() => { if (!document.hidden) ping(); }, ONLINE ? 4000 : 15000);   // online it also shows a missed update
let joining = false, draft = "", pending = null;
/** Shown while a seat we already hold is being picked up again. */
function back() {
  part("card", "back", () => [h("h1", {}, "Getting your seat back"), h("p", {}, ONLINE ? `Looking for the lobby \u201c${session.code}\u201d. This keeps trying until the host is there.` : `Reconnecting to game ${session.code}.`),
    h("button", {onclick: () => { ws.onclose = null; ws.close(); quit(); connect(); }}, "Give up this seat")]);
}
// Long games: keep the screen on, and check the line as soon as the page is seen again.
let awake = null;
async function stayAwake() {
  if (document.hidden || !S || !S.g || S.g.turn === "over") return;
  if (awake && !awake.released) return;
  try { awake = await navigator.wakeLock.request("screen"); } catch {}
}
document.addEventListener("visibilitychange", () => { if (document.hidden) return; stayAwake(); if (ONLINE && ws && ws.check) ws.check(); else if (ws) ping(); });
function quit() {
  joining = false; remember(null); S = null; me = 0; sel = null; busy = false;
  history.replaceState(null, "", location.pathname); document.title = "Scotland Yard";
  delete seen.card; render();
}
function leave() {
  const solo = S && S.solo;
  send({t: "leave"}); quit();
  if (solo) { ws.onclose = null; ws.close(); connect(); }     // back from the computer to the server
}
let toastTimer;
function toast(t) { const e = $("toast"); e.textContent = t; e.classList.add("on"); clearTimeout(toastTimer); toastTimer = setTimeout(() => e.classList.remove("on"), 2600); }

// ---- rules the browser needs ----------------------------------------------
const seat = id => S.seats.find(s => s[0] === id);
const myX = () => S.g.xseat === me;
const colourOf = p => p[0] ? COLOURS[(seat(p[0]) || [])[2]] || "#cfd8dc" : "#cfd8dc";
const mayMove = p => { const o = p[0] && seat(p[0]); return me && !myX() && (!o || p[0] === me || !o[3]); };
/** Map of station -> tickets that lead there. */
function movesFrom(from, have, ferry, onlyBlack) {
  const taken = new Set(S.g.pawns.map(p => p[1])), out = new Map(), L = Map2D.LINKS[from];
  for (const k of ferry ? "tbuw" : "tbu") {
    if (k !== "w" && !onlyBlack && !have[SLOT[k]]) continue;
    const ticket = onlyBlack || k === "w" ? "x" : k;
    for (const n of L[k]) if (!taken.has(n)) { const l = out.get(n) || []; if (!l.includes(ticket)) l.push(ticket); out.set(n, l); }
  }
  return out;
}
const pawnMoves = i => { const p = S.g.pawns[i]; return p[3] ? new Map() : movesFrom(p[1], p[2] < 0 ? [1, 1, 1] : S.g.wallets[p[2]]); };
let targets = new Map(), movable = [];
function plan() {
  const g = S.g; targets = new Map(); movable = [];
  if (busy || !me || g.turn === "over" || g.turn === "check") return;
  if (g.turn === "x") { if (myX()) targets = movesFrom(g.x, [1, 1, 1], g.black > 0, black && g.black > 0); return; }
  if (myX()) return;
  movable = g.pawns.map((p, i) => i).filter(i => mayMove(g.pawns[i]) && pawnMoves(i).size);
  if (!movable.includes(sel)) sel = movable.find(i => g.pawns[i][0] === me) ?? movable[0] ?? null;
  if (sel != null) targets = pawnMoves(sel);
}

// ---- moving ------------------------------------------------------------------
function choose(n) {
  const kinds = targets.get(n);
  if (!kinds) return;
  if (kinds.length === 1) return move(n, kinds[0]);
  const box = $("pick"), [x, y] = Map2D.screen(n);
  box.replaceChildren(...kinds.map(k => h("button", {className: "chip " + k, onclick: () => move(n, k)}, Cast.icon(k), KIND[k])));
  box.hidden = false;
  const w = box.offsetWidth / 2 + 6, W = $("map").clientWidth;
  box.style.left = Math.min(W - w, Math.max(w, x)) + "px"; box.style.top = Math.max(110, y) + "px";
  box.firstChild.focus({preventScroll: true});
}
function move(to, k) {
  $("pick").hidden = true;
  const g = S.g;
  if (busy || !targets.has(to)) return;
  if (g.turn === "x") {
    if (!send({t: "mv", to, k, d: dbl ? 1 : 0})) return;
    g.x = to; black = dbl = false;
  } else {
    if (!send({t: "mv", p: sel, to, k})) return;
    g.pawns[sel][1] = to; g.pawns[sel][3] = 1;
  }
  ride[g.turn === "x" ? "x" : sel] = k; Sound.play("tap"); Sound.play(k); try { navigator.vibrate(12); } catch {}
  busy = true; render();       // draw it now, the server confirms a moment later
}
Map2D.onTap = (x, y, type) => {
  $("pick").hidden = true; tip(0);
  if (!S || !S.g) return;
  const n = Map2D.hit(x, y, targets.keys(), 30), own = Map2D.hitPiece(x, y, movable);
  if (n) return choose(n);
  if (own != null) { sel = own; Sound.play("tap"); return render(); }
  const any = Map2D.hit(x, y, Map2D.ALL, 24);          // on a phone a tap explains a station
  if (any && type !== "mouse") { Map2D.look(any); clearTimeout(tipTimer); tipTimer = setTimeout(() => Map2D.look(0), 2600); }
};
Map2D.onMove = (x, y) => S && S.g && (Map2D.hit(x, y, targets.keys(), 30) || Map2D.hitPiece(x, y, movable) != null);
let tipTimer;
Map2D.onHover = n => { if ($("pick").hidden) tip(targets.has(n) ? 0 : n); };      // a reachable station already shows its way
/** What a station offers: where each line goes from here. */
function tip(n) {
  const e = $("tip"); e.hidden = !n || !S || !S.g; if (e.hidden) return;
  const L = Map2D.LINKS[n], ks = targets.get(n), at = S.g.pawns.find(p => p[1] === n);
  e.replaceChildren(h("b", {}, String(n)), h("div", {}, h("p", {}, ks ? "Go here by " + ks.map(k => KIND[k].toLowerCase()).join(" or ") : at ? (at[0] ? (seat(at[0]) || [, "Detective"])[1] : "Police") + " is here" : "Lines from here"),
    h("div", {className: "lines"}, ...[..."tbuw"].filter(k => L[k].length).map(k => h("span", {className: k}, Cast.icon(k === "w" ? "x" : k), String(L[k].length))))));
  const [x, y] = Map2D.screen(n), W = $("map").clientWidth, w = e.offsetWidth / 2 + 8, below = y < 150;
  e.style.left = Math.min(W - w, Math.max(w, x)) + "px"; e.style.top = y + (below ? 34 : -34) + "px"; e.classList.toggle("below", below);
}
addEventListener("keydown", e => { if (e.key === "Escape") $("pick").hidden = true; });

// ---- drawing -------------------------------------------------------------------
const kindOfSeat = s => s && s[4] ? "r" : "d";
const face = (s, x) => x ? Cast.portrait("x", "#ffffff") : Cast.portrait(kindOfSeat(s), s ? COLOURS[s[2]] : "#cfd8ff");
/** Which screen is up. The city lies tilted behind the title and turns flat for the game. */
function stage(v) {
  const was = document.body.dataset.view;
  document.body.dataset.view = v; $("panel").hidden = v !== "game"; $("veil").hidden = v === "game"; Map2D.stage(v !== "game");
  if (v === "game" && was !== "game") { const m = $("map"); m.classList.remove("land"); void m.offsetWidth; m.classList.add("land"); }
}
let ride = {}, before = null, clues = store.get("clues") === "1", chase = null;
/** The ticket behind a move we see, so that the right vehicle drives. */
function via(key, from, to) {
  if (chase) return key === "x" ? chase.kind : null;
  const own = ride[key], g = S.g, L = Map2D.LINKS[from]; delete ride[key];
  if (key === "x") return own || (g.log.length ? g.log[g.log.length - 1][0] : "t");
  if (own) return own;
  const w = g.pawns[key] && g.pawns[key][2], old = before && before.wallets[w];
  return [..."tbu"].find((k, i) => L[k].includes(to) && (!old || old[i] > g.wallets[w][i])) || [..."tbu"].find(k => L[k].includes(to));
}
const piecesOf = g => g.pawns.map((p, i) => {
  const s = p[0] && seat(p[0]);
  return {key: i, at: p[1], type: p[0] ? kindOfSeat(s) : "p", colour: colourOf(p), text: s ? s[1][0].toUpperCase() : "", faded: g.turn === "d" && p[3]};
});
function render() {
  const g = S && S.g;
  $("pick").hidden = true;
  if (!g) {
    lastTurn = ""; sel = null; black = dbl = false; before = null; stopChase(); Map2D.clues(null); tip(0);
    Map2D.show({pieces: [], targets: []}); stage(S ? "lobby" : "home");
    return S ? lobby() : home();
  }
  stage("game");
  delete seen.card; clearInterval(tablesTimer);
  const turn = g.turn + g.round;
  if (turn !== lastTurn) sel = null;       // each round starts with your own piece
  plan();
  const over = g.turn === "over", x = seat(g.xseat), xName = x ? x[1] : "Mr. X";
  if (!over) stopChase();
  let ghost = 0, seenAt = 0;
  if (!over) g.log.forEach((l, i) => { if (SURFACE.includes(i + 1) && l[1]) { ghost = l[1]; seenAt = i + 1; } });
  if (!chase) {
    const pieces = piecesOf(g);
    if (g.x) pieces.push({key: "x", at: g.x, type: "x", colour: "#ffffff", dx: g.pawns.some(p => p[1] === g.x) ? 26 : 0});
    Map2D.show({pieces, targets: [...targets], ghost: ghost === g.x ? 0 : ghost, seen: `Seen after move ${seenAt}`, sel: g.turn === "d" ? sel : g.x && g.turn === "x" ? "x" : null,
      from: targets.size ? g.turn === "x" ? g.x : sel != null && g.pawns[sel][1] : 0, trail: over && g.x0 ? [[g.x0], ...g.log.map(l => [l[1], l[0]])] : null}, via);
  }
  const can = !over && g.log.length > 0 && g.busy && g.busy.length === g.log.length, set = can ? Bots.suspects(g) : null;
  Map2D.clues(clues ? set : null);
  $("clue").hidden = !set; $("clue").setAttribute("aria-pressed", clues);
  $("says").hidden = !me || !!S.solo || S.seats.filter(s => !s[4]).length < 2;

  const mine = targets.size > 0, waiting = g.pawns.filter((p, i) => !p[3] && pawnMoves(i).size);
  const names = [...new Set(waiting.map(p => p[0] ? (seat(p[0]) || [, "?"])[1] : "the police"))];
  let head, sub = "";
  if (over) { head = g.winner === "x" ? (myX() ? "You got away" : "Mr. X got away") : myX() ? "You were caught" : "Mr. X is caught"; sub = g.why; }
  else if (g.turn === "check") { head = "Checking Mr. X\u2019s route"; sub = x && !x[3] ? `${xName} is offline. The game waits.` : ""; }
  else if (g.turn === "x") {
    head = myX() ? (g.second ? "Your second move" : "Your move, Mr. X") : "Mr. X is moving";
    const k = g.log.length + 1, next = SURFACE.find(r => r >= k);
    sub = next === k ? "Mr. X surfaces after this move." : next ? `Mr. X surfaces after move ${next}.` : "";
    if (!myX() && x && !x[3]) sub = `${xName} is offline. The game waits.`;
  } else { head = mine ? "Your move" : myX() ? "Detectives are moving" : "Waiting"; sub = mine ? "Pick one of the glowing stations." : names.length ? "Still to move: " + names.join(", ") : ""; }
  if (!me) sub = (sub ? sub + " " : "") + "You are watching.";
  const xTurn = g.turn === "x" || g.turn === "check" || over && g.winner === "x", actor = !xTurn && (g.pawns[sel != null ? sel : g.pawns.findIndex(p => !p[3])] || g.pawns[0]);
  part("status", [head, sub, g.round, xTurn, actor && actor[0], mine], () => [
    h("div", {className: "who-now" + (mine ? " mine" : "")}, xTurn ? face(null, true) : actor[0] ? face(seat(actor[0])) : Cast.portrait("p", "#cfd8ff")),
    h("div", {}, h("h1", {}, head), sub && h("p", {}, sub)), dial(g.round)]);
  document.title = mine ? "\u25cf Your move \u2013 Scotland Yard" : "Scotland Yard";

  const list = [...targets].sort((a, b) => a[0] - b[0]);
  const host = S.host === me;
  part("act", [over, host, list, movable, sel, black, dbl, g.black, g.double, g.second, g.turn, over && g.log.length], () => {
    if (over) return [g.x0 && g.busy && g.busy.length ? replayBar() : null, host ? h("div", {className: "chips"}, h("button", {className: "go", onclick: () => send({t: "again"})}, "Play again"), !!S.solo && h("button", {onclick: () => { leave(); setup(); }}, "Change setup")) : h("p", {}, "The host can start another game.")];
    if (!mine) return [];
    const out = [];
    if (g.turn === "x") {
      const tog = (on, name, left, set) => h("button", {className: "tog", "aria-pressed": on, disabled: !left, onclick: () => { Sound.play("tap"); set(); }}, name, h("small", {}, left + " left"));
      out.push(h("div", {className: "chips"},
        tog(black, "Black ticket", g.black, () => { black = !black; render(); }),
        !g.second && tog(dbl, "Double move", g.double, () => { dbl = !dbl; render(); })));
    } else if (movable.length > 1) {
      out.push(h("div", {className: "chips pieces"}, ...movable.map(i => {
        const p = g.pawns[i];
        return h("button", {className: "chip", style: "--c:" + colourOf(p), "aria-pressed": i === sel, onclick: () => { sel = i; Sound.play("tap"); render(); Map2D.focus(p[1]); }}, p[0] ? face(seat(p[0])) : Cast.portrait("p", "#cfd8ff"), (p[0] ? p[0] === me ? "You" : seat(p[0])[1] : "Police") + " at " + p[1]);
      })));
    }
    out.push(h("h2", {}, "Tap the map, or go to"));
    out.push(h("div", {className: "chips"}, ...list.flatMap(([n, ks]) => ks.map(k => h("button", {className: "chip stub " + k, title: KIND[k], "aria-label": `${KIND[k]} to ${n}`, onclick: () => { Map2D.look(0); move(n, k); }, onpointerenter: e => e.pointerType === "mouse" && Map2D.look(n), onpointerleave: () => Map2D.look(0)}, Cast.icon(k), String(n))))));
    return out;
  });

  part("log", [g.log, set && set.size], () => {
    const cells = [];
    for (let i = 1; i <= Math.max(24, g.log.length); i++) {
      const l = g.log[i - 1], s = SURFACE.includes(i);
      cells.push(h("li", {className: [s && "s", l && l[0], l && "k-" + l[0], l && !s && !l[1] && "h", l && i === g.log.length && "new", !l && i === g.log.length + 1 && "next"].filter(Boolean).join(" "), title: l ? `Move ${i}: ${KIND[l[0]]}${l[1] ? " to " + l[1] : ""}` : s ? `Mr. X surfaces after move ${i}` : ""},
        h("b", {}, String(i)), l ? h("span", {}, Cast.icon(l[0]), l[1] ? String(l[1]) : "") : s ? Cast.icon("eye") : null, l && l[2] ? h("em", {}, "2\u00d7") : null));
    }
    return [h("h2", {}, "Mr. X\u2019s travel log", set && h("small", {}, set.size === 1 ? "1 possible station" : `${set.size} possible stations`)), h("ol", {}, ...cells)];
  });

  part("team", [S.seats, g.pawns.map(p => [p[0], p[3], p[2]]), g.wallets, g.black, g.double, g.turn], () => {
    const tix = v => h("span", {className: "tix"}, ...v.map(([k, n]) => h("span", {className: (k === "2" ? "x two" : k) + (n ? "" : " zero"), title: k === "2" ? "Double moves" : KIND[k] + " tickets"}, k === "2" ? h("i", {}, "2\u00d7") : Cast.icon(k), String(n))));
    const who = (id, pic, name, note, t, cls) => h("div", {className: "who " + cls, "data-id": id}, pic, h("span", {className: "n"}, name, note && h("small", {}, note)), t);
    const note = (s, base) => s && s[0] === me ? s[1] === "You" ? base : "you" : s && s[4] ? "bot" : s && !s[3] ? s[5] ? "left" : "offline" : base;
    const rows = [who(g.xseat, face(null, true), xName, "Mr. X" + (note(x) ? ", " + note(x) : ""), tix([["x", g.black], ["2", g.double]]), (x && x[3] ? "" : "off ") + (g.turn === "x" ? "now" : ""))];
    for (const s of S.seats) {
      const ps = g.pawns.filter(p => p[0] === s[0]);
      if (ps.length) rows.push(who(s[0], face(s), s[1], note(s, "detective"), tix(["t", "b", "u"].map((k, i) => [k, g.wallets[ps[0][2]][i]])), (s[3] ? "" : "off ") + (g.turn === "d" ? ps.every(p => p[3]) ? "done" : "now" : "")));
    }
    const cops = g.pawns.filter(p => !p[0]);
    if (cops.length) rows.push(who(0, Cast.portrait("p", "#cfd8ff"), cops.length > 1 ? cops.length + " police" : "Police", "no tickets needed", null, g.turn === "d" ? cops.every(p => p[3]) ? "done" : "now" : ""));
    return rows;
  });

  const surfaced = before && g.log.length > before.log && SURFACE.includes(g.log.length) && !myX();
  if (turn !== lastTurn && mine && !surfaced) Map2D.focus(g.turn === "x" ? g.x : g.pawns[sel][1]);
  if (!lastTurn && !mine) Map2D.focus(g.x || (g.pawns.find(p => p[0] === me) || g.pawns[0])[1]);
  if (over && lastTurn !== turn) { Map2D.fit(700); $("panel").scrollTop = 0; }
  lastTurn = turn;
}
$("leave").onclick = () => { leave(); };
/** The rounds as a ring that fills up. */
function dial(n) {
  const c = 2 * Math.PI * 21, e = h("div", {className: "rd", title: `Round ${n} of ${ROUNDS}`});
  e.innerHTML = `<svg viewBox="0 0 50 50" aria-hidden="true"><circle cx="25" cy="25" r="21"/><circle cx="25" cy="25" r="21" class="on" stroke-dasharray="${c * n / ROUNDS} ${c}"/></svg>`;
  e.append(h("span", {}, String(n), h("small", {}, "of " + ROUNDS)));
  return e;
}

// ---- what just happened ----------------------------------------------------------
let ribbonTimer;
function ribbon(kind, big, small) {
  const e = $("ribbon"); e.replaceChildren(h("div", {className: "rib " + kind}, Cast.icon(kind === "eye" ? "eye" : kind), h("div", {}, h("b", {}, big), small && h("span", {}, small))));
  clearTimeout(ribbonTimer); ribbonTimer = setTimeout(() => e.replaceChildren(), 3000);
}
/** Compares the new state with the last one and stages the difference. */
function news() {
  const g = S && S.g;
  if (!g) { before = null; return; }
  const old = before, x = seat(g.xseat), mine = targets.size > 0;
  before = {wallets: JSON.parse(JSON.stringify(g.wallets)), log: g.log.length, turn: g.turn, mine, pos: g.pawns.map(p => p[1])};
  if (!old || g.log.length < old.log) { if (!g.log.length && g.turn === "x") ribbon("x", "The hunt begins", myX() ? "Slip away before they close in." : `${x ? x[1] : "Mr. X"} is somewhere in London.`); return; }
  const over = g.turn === "over" && old.turn !== "over";
  if (g.log.length > old.log) {
    const i = g.log.length, l = g.log[i - 1], how = {t: "a taxi", b: "the bus", u: "the underground", x: "a black ticket"}[l[0]];
    if (over);                               // the ending has its own show
    else if (SURFACE.includes(i) && l[1]) {
      Map2D.effect("spot", {at: l[1]}); Sound.play("seen"); ribbon("eye", myX() ? `You were seen at ${l[1]}` : `Mr. X surfaces at ${l[1]}`, `Arrived by ${l[0] === "x" ? "black ticket" : KIND[l[0]].toLowerCase()}`);
      if (!myX()) { Map2D.focus(l[1]); const p = sel != null && g.pawns[sel]; if (mine && p) setTimeout(() => { if (S && S.g && targets.size) Map2D.focus(S.g.pawns[sel] ? S.g.pawns[sel][1] : 0); }, 2300); }
    } else if (!myX()) { Sound.play(l[0]); ribbon(l[0], `Mr. X took ${how}`, l[2] ? "Double move" : ""); }
  } else if (!over && g.pawns.some((p, i) => p[1] !== old.pos[i])) { const i = g.pawns.findIndex((p, i) => p[1] !== old.pos[i]); if (g.pawns[i][0] !== me) Sound.play("t"); }
  if (mine && !old.mine && !over) setTimeout(() => Sound.play("turn"), 350);
  if (over) {
    $("ribbon").replaceChildren();
    const away = g.winner === "x", e = $("stamp"); e.replaceChildren(h("b", {className: away ? "away" : ""}, away ? "Vanished" : "Caught")); setTimeout(() => e.replaceChildren(), 4200);
    Sound.play(away ? "away" : "caught"); if (!away && g.x) Map2D.effect("siren", {at: g.x});
  }
}
const SAYS = ["\u{1F440}", "\u{1F602}", "\u{1F914}", "\u{1F631}", "\u{1F525}", "\u{1F44B}"];
const sayMenu = on => { $("says").classList.toggle("open", on); $("says").firstChild.setAttribute("aria-expanded", on); };
$("says").append(h("button", {"aria-label": "Send a reaction", "aria-expanded": "false", onclick: () => sayMenu(!$("says").classList.contains("open"))}, "\u{1F642}"),
  ...SAYS.map((t, i) => h("button", {"aria-label": "React with " + t, onclick: () => { send({t: "say", e: i}); sayMenu(false); }}, t)));
function heard(id, e) {
  if (!S || !S.g || !SAYS[e]) return;
  Sound.play("say"); const i = S.g.pawns.findIndex(p => p[0] === id), row = document.querySelector(`.who[data-id="${id}"]`);
  if (i >= 0) Map2D.effect("say", {key: i, text: SAYS[e]}); else if (S.g.x && id === S.g.xseat) Map2D.effect("say", {key: "x", text: SAYS[e]});
  if (row) { const b = h("span", {className: "bub"}, SAYS[e]); row.append(b); setTimeout(() => b.remove(), 3000); }
  if (id === S.g.xseat && id !== me) { const s = seat(id); ribbon("x", `${s ? s[1] : "Mr. X"} ${SAYS[e]}`, "From somewhere in London"); }
}
$("clue").append(Cast.icon("eye")); $("clue").onclick = () => { clues = !clues; store.set("clues", clues ? "1" : "0"); Sound.play("tap"); if (clues) toast("Purple: every station where Mr. X can be"); render(); };
function sound(on) { Sound.on = on; store.set("sound", on ? null : "0"); $("snd").setAttribute("aria-pressed", on); $("snd").textContent = on ? "\u266a" : "\u2715"; $("snd").title = on ? "Sound is on" : "Sound is off"; }
$("snd").onclick = () => { sound(!Sound.on); Sound.play("turn"); }; sound(store.get("sound") !== "0");

// ---- the whole chase once more -----------------------------------------------------
function stopChase() { if (chase) { clearTimeout(chase.timer); chase = null; } }
/** Position i: Mr. X after move i, the others where they stood when Mr. X went on. */
function chaseTo(i, bar) {
  const g = S.g, n = g.log.length, step = Math.max(0, Math.min(n, i)), l = g.log[step - 1];
  chase = {...chase, step, kind: l ? l[0] : "t"};
  const at = step ? l[1] : g.x0, pieces = piecesOf(g).map((p, j) => ({...p, at: step < n ? g.busy[step][j] : g.pawns[j][1]}));
  pieces.push({key: "x", at, type: "x", colour: "#ffffff", dx: pieces.some(p => p.at === at) ? 26 : 0});
  Map2D.show({pieces, targets: [], ghost: 0, sel: null, trail: [[g.x0], ...g.log.slice(0, step).map(l => [l[1], l[0]])]}, via);
  bar.range.value = step; bar.text.textContent = step ? `Move ${step}: ${KIND[l[0]].toLowerCase()} to ${l[1]}` : `Mr. X started at ${g.x0}`;
}
function replayBar() {
  const n = S.g.log.length, range = h("input", {type: "range", min: 0, max: n, value: n, "aria-label": "Move"}), text = h("p", {}, "See every step Mr. X took."), play = h("button", {}, "Replay the chase"), bar = {range, text};
  range.value = n;
  const stop = () => { if (chase) { clearTimeout(chase.timer); chase.playing = false; } play.textContent = "Replay the chase"; };
  const go = () => { chaseTo(chase.step + 1, bar); Sound.play(chase.kind); if (chase.step >= n) return stop(); chase.timer = setTimeout(go, 1250); };
  play.onclick = () => { if (chase && chase.playing) return stop(); $("stamp").replaceChildren(); Map2D.fit(400); chase = {step: 0}; chaseTo(0, bar); chase.playing = true; play.textContent = "Pause"; chase.timer = setTimeout(go, 900); };
  range.oninput = () => { stop(); if (!chase) chase = {step: n}; chaseTo(+range.value, bar); };
  return h("div", {className: "replay"}, play, range, text);
}

// ---- title, set-up and lobby ---------------------------------------------------------
function swatches(current, taken, pick) {
  return h("div", {className: "sws", role: "group", "aria-label": "Colour"}, ...Object.keys(COLOURS).map(c =>
    h("button", {type: "button", style: "--c:" + COLOURS[c], title: c, "aria-label": c, "aria-pressed": c === current, disabled: taken.includes(c) && c !== current, onclick: e => { Sound.play("tap"); pick(c, e.currentTarget); }}, Cast.portrait("d", COLOURS[c]))));
}
/** The line-up on the title screen: your own detective stands in front. */
function lineup(colour) {
  part("cast", colour, () => [["p", "#cfd8ff"], ["d", COLOURS[colour === "blue" ? "green" : "blue"]], ["x", "#ffffff"], ["d", COLOURS[colour] || COLOURS.red], ["r", COLOURS[colour === "violet" ? "yellow" : "violet"]]].map(([t, c]) => Cast.portrait(t, c, true)));
}
addEventListener("pointermove", e => { if (document.body.dataset.view === "game" || e.pointerType !== "mouse") return; const s = document.body.style; s.setProperty("--px", (e.clientX / innerWidth - .5).toFixed(3)); s.setProperty("--py", (e.clientY / innerHeight - .5).toFixed(3)); }, {passive: true});

function home() {
  part("card", "home" + homeNote, () => {
    let colour = store.get("colour") || "red"; lineup(colour);
    const name = h("input", {type: "text", maxLength: 16, value: store.get("name") || "", autocomplete: "nickname"});
    const code = h("input", {type: "text", maxLength: CODE, value: draft || fromHash(), placeholder: ONLINE ? "" : "ABCD", autocapitalize: ONLINE ? "off" : "characters", autocomplete: "off", "aria-label": ONLINE ? "Lobby name" : "Game code"});
    const pub = h("input", {type: "checkbox", checked: true});
    const go = (t, extra) => {
      if (t !== "watch" && !name.value.trim()) { name.focus(); return toast("Please enter your name."); }
      store.set("name", name.value.trim()); store.set("colour", colour); homeNote = ""; joining = true; draft = code.value;
      if (ONLINE) toast(t === "create" ? "Opening the lobby\u2026" : "Looking for the lobby\u2026");
      send({t, name: name.value, colour, ...extra});
    };
    const join = t => (ONLINE ? code.value.trim().length >= 3 : code.value.trim().length === CODE) ? go(t, {code: code.value.trim()}) : (code.focus(), toast(ONLINE ? "The lobby name needs at least 3 letters." : "Enter the four-letter code."));
    code.onkeydown = e => { if (e.key === "Enter") join("join"); };
    const invited = ONLINE ? !!code.value : code.value.length === CODE;
    const list = h("div", {id: "tables"});
    const load = async () => {
      if (document.hidden || ONLINE) return;
      try {
        const t = await (await fetch("tables")).json();
        list.replaceChildren(...t.map(([c, host, n]) => h("div", {className: "who seat"}, h("span", {className: "n"}, `${host}\u2019s game`), h("small", {}, `${n} of 6`), h("button", {onclick: () => go("join", {code: c})}, "Join"))));
      } catch {}
    };
    clearInterval(tablesTimer); tablesTimer = setInterval(load, 4000); load();
    const create = h("button", {className: invited ? "" : "go", onclick: () => go("create", {public: pub.checked})}, "Create a game");
    return [
      homeNote && h("p", {className: "note"}, homeNote),
      h("label", {}, "Your name", name),
      swatches(colour, [], (c, b) => { colour = c; lineup(c); for (const o of b.parentNode.children) o.setAttribute("aria-pressed", o === b); }),
      ONLINE ? h("label", {}, "Lobby name", code) : null,
      ONLINE ? h("div", {className: "row"}, h("button", {className: "grow" + (invited ? "" : " go"), onclick: () => join("create")}, "Create lobby"), h("button", {className: "grow" + (invited ? " go" : ""), onclick: () => join("join")}, "Enter"), h("button", {onclick: () => join("watch")}, "Watch")) :
      h("div", {className: "row"}, code, h("button", {className: invited ? "go" : "", onclick: () => join("join")}, "Join"), h("button", {onclick: () => join("watch")}, "Watch")),
      !ONLINE && h("div", {className: "row"}, create, h("label", {className: "check"}, pub, "List it for others")),
      h("button", {className: "duel", onclick: () => { store.set("name", name.value.trim()); store.set("colour", colour); draft = code.value; setup(); }}, Cast.portrait("r", "#bb95ff"), "Play against the computer"),
      list,
    ];
  });
}

const LEVELS = ["Easy", "Normal", "Hard"];
/** Set up a game against the computer. */
function setup() {
  clearInterval(tablesTimer); delete seen.card;
  let o = {role: "d", detectives: 3, level: "normal"};
  try { o = {...o, ...JSON.parse(store.get("solo"))}; } catch {}
  const name = h("input", {type: "text", maxLength: 16, value: store.get("name") || "", autocomplete: "nickname"});
  const note = h("p", {}), say = () => {
    note.textContent = o.role === "x" ? `You slip through London while ${o.detectives} detective${o.detectives > 1 ? "s hunt" : " hunts"} you.`
      : (o.role === "d" ? "" : "Drawn when you start. As a detective: ") + (o.detectives === 1 ? "You move all four pieces against Mr. X." : `You play one detective${o.detectives < 4 ? " and move the police" : ""}. Bots play the ${o.detectives > 2 ? `other ${o.detectives - 1}` : "other one"} and Mr. X.`);
  };
  const choose = (label, key, list) => h("div", {role: "group", "aria-label": label}, h("h2", {}, label), h("div", {className: "seg " + key}, ...list.map(([v, t]) =>
    h("button", {type: "button", "aria-pressed": o[key] === v, onclick: e => { o[key] = v; for (const b of e.currentTarget.parentNode.children) b.setAttribute("aria-pressed", b === e.currentTarget); Sound.play("tap"); say(); }}, key === "role" && Cast.portrait(v === "d" ? "d" : "x", v === "d" ? COLOURS[store.get("colour")] || COLOURS.red : "#ffffff"), t))));
  const form = h("form", {}, h("h2", {className: "big"}, "Play against the computer"), h("label", {}, "Your name", name),
    choose("You play", "role", [["d", "Detective"], ["x", "Mr. X"], ["any", "Surprise me"]]),
    choose("Detectives", "detectives", [1, 2, 3, 4, 5].map(n => [n, String(n)])),
    choose("Difficulty", "level", LEVELS.map(l => [l.toLowerCase(), l])), note,
    h("div", {className: "row"}, h("button", {className: "go"}, "Start"), h("button", {type: "button", onclick: () => { delete seen.card; render(); }}, "Back")));
  form.onsubmit = e => {
    e.preventDefault();
    store.set("solo", JSON.stringify(o)); store.set("name", name.value.trim());
    pending = {t: "solo", name: name.value.trim() || "You", colour: store.get("colour") || "red", ...o};
    remember(null); ws.onclose = null; ws.close(); connect();
  };
  say(); $("card").replaceChildren(form);
}

function lobby() {
  clearInterval(tablesTimer);
  const host = S.host === me, online = S.seats.filter(s => s[3]).length;
  lineup((seat(me) || [, , "red"])[2]);
  part("card", [S.code, S.seats, S.host, S.wantx, me], () => {
    const mine = seat(me), det = Math.max(1, S.seats.length - 1), police = Math.max(0, 4 - Math.max(2, det));
    const rows = S.seats.map(s => {
      const isX = S.wantx === s[0], can = host || s[0] === me && (isX || !S.wantx);
      return h("div", {className: "who seat" + (s[3] ? "" : " off") + (isX ? " asx" : ""), style: "--c:" + COLOURS[s[2]]}, face(s, isX),
        h("span", {className: "n"}, s[1], h("small", {}, [s[0] === me && "you", s[0] === S.host && "host", s[4] && `bot, ${s[4]}`, !s[3] && "offline"].filter(Boolean).join(", ") || "ready")),
        host && s[4] && h("button", {"aria-label": "Remove " + s[1], onclick: () => send({t: "dropbot", id: s[0]})}, "Remove"),
        can ? h("button", {className: isX ? "isx" : "", "aria-pressed": isX, onclick: () => send({t: "wantx", id: isX ? 0 : s[0]})}, isX ? "Mr. X" : "Make Mr. X") : isX ? h("small", {}, "Mr. X") : null);
    });
    const link = location.origin + location.pathname + "#" + encodeURIComponent(S.code);
    return [
      h("div", {className: "row"}, h("div", {className: "grow"}, h("p", {}, ONLINE ? "Lobby" : "Game code"), h("div", {className: ONLINE ? "code named" : "code"}, S.code)), h("button", {onclick: () => copy(link)}, "Copy invite link")),
      h("div", {className: "seats"}, ...rows, ...Array.from({length: Math.max(0, 6 - S.seats.length)}, () => h("div", {className: "free"}, "Free seat"))),
      ONLINE && host && S.seats.length < 6 && h("div", {className: "row"}, h("p", {className: "grow"}, "Add a bot"), ...LEVELS.map(l => h("button", {onclick: () => send({t: "addbot", level: l.toLowerCase()})}, l))),
      mine && swatches(mine[2], S.seats.map(s => s[2]), c => send({t: "colour", c})),
      h("p", {}, `${S.wantx ? "" : "Mr. X is drawn at random. "}${det === 1 ? "The detective runs two pieces and shares 22 taxi, 16 bus and 8 underground tickets." : "Each detective gets 11 taxi, 8 bus and 4 underground tickets."}${police ? ` ${police} police ${police > 1 ? "pieces help" : "piece helps"} out.` : ""} Mr. X gets 5 black tickets and ${det === 5 ? 3 : 2} double moves.`),
      ONLINE && host && h("p", {}, "The game runs in your tab. If you leave, another player\u2019s takes over."),
      h("div", {className: "row"}, host ? h("button", {className: "go", disabled: online < 2, onclick: () => send({t: "start"})}, online < 2 ? "Waiting for players" : "Start the game") : h("p", {className: "grow"}, me ? "Waiting for the host to start." : "You are watching."), h("button", {onclick: () => { leave(); }}, "Leave")),
    ];
  });
}
async function copy(text) {
  try { await navigator.clipboard.writeText(text); }
  catch {                      // plain http on a home network has no clipboard API
    const t = h("textarea", {value: text}); document.body.append(t); t.select(); document.execCommand("copy"); t.remove();
  }
  toast("Invite link copied");
}

if (ONLINE) for (const k of ["localStorage", "sessionStorage"]) try { window[k].removeItem("sy-vault"); } catch {}
if (ONLINE && !window.isSecureContext) $("card").replaceChildren(h("p", {}, "This page only works over https."));
else { render(); connect(); }
