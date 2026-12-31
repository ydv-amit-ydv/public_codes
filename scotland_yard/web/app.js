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
    if (m.t === "s") { S = m; busy = false; render(); stayAwake(); }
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
    else if (m.t === "bye") { ws.onclose = null; ws.close(); S = null; $("panel").hidden = true; $("veil").hidden = false; part("card", "bye", () => [h("h1", {}, "Opened in another tab"), h("p", {}, "This game carries on there."), h("button", {className: "go", onclick: () => location.reload()}, "Play here instead")]); }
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
  box.replaceChildren(...kinds.map(k => h("button", {className: "chip " + k, onclick: () => move(n, k)}, h("i"), KIND[k])));
  box.hidden = false;
  const w = box.offsetWidth / 2 + 6, W = $("map").clientWidth;
  box.style.left = Math.min(W - w, Math.max(w, x)) + "px"; box.style.top = Math.max(76, y) + "px";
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
  busy = true; render();       // draw it now, the server confirms a moment later
}
Map2D.onTap = (x, y) => {
  $("pick").hidden = true;
  if (!S || !S.g) return;
  const own = Map2D.hit(x, y, movable.map(i => S.g.pawns[i][1])), n = Map2D.hit(x, y, targets.keys(), 34);
  if (n) choose(n);
  else if (own) { sel = movable.find(i => S.g.pawns[i][1] === own); render(); }
};
Map2D.onMove = (x, y) => S && S.g && (Map2D.hit(x, y, targets.keys(), 34) || Map2D.hit(x, y, movable.map(i => S.g.pawns[i][1])));
addEventListener("keydown", e => { if (e.key === "Escape") $("pick").hidden = true; });

// ---- drawing -------------------------------------------------------------------
function render() {
  const g = S && S.g;
  $("panel").hidden = !g; $("veil").hidden = !!g; $("pick").hidden = true;
  if (!g) {
    lastTurn = ""; sel = null; black = dbl = false;
    Map2D.show({pieces: [], targets: []});
    return S ? lobby() : home();
  }
  delete seen.card; clearInterval(tablesTimer);
  const turn = g.turn + g.round;
  if (turn !== lastTurn) sel = null;       // each round starts with your own piece
  plan();
  const over = g.turn === "over", x = seat(g.xseat), xName = x ? x[1] : "Mr. X";
  let ghost = 0;
  if (!over) g.log.forEach((l, i) => { if (SURFACE.includes(i + 1)) ghost = l[1] || ghost; });
  const pieces = g.pawns.map((p, i) => ({key: i, at: p[1], colour: colourOf(p), text: p[0] ? (seat(p[0]) || [, "?"])[1][0].toUpperCase() : "P", faded: g.turn === "d" && p[3]}));
  if (g.x) pieces.push({key: "x", at: g.x, colour: "#f4f7f7", text: "X"});
  Map2D.show({pieces, targets: [...targets], ghost: ghost === g.x ? 0 : ghost, sel: g.turn === "d" ? sel : g.x && g.turn === "x" ? "x" : null, trail: over && g.x0 ? [g.x0, ...g.log.map(l => l[1])] : null});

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
  } else { head = mine ? "Your move" : myX() ? "Detectives are moving" : "Waiting"; sub = mine ? "Pick one of the ringed stations." : names.length ? "Still to move: " + names.join(", ") : ""; }
  if (!me) sub = (sub ? sub + " " : "") + "You are watching.";
  part("status", [head, sub, g.round], () => [h("h1", {}, head), h("div", {className: "rd"}, String(g.round), h("small", {}, " / " + ROUNDS)), sub && h("p", {}, sub)]);
  document.title = mine ? "\u25cf Your move \u2013 Scotland Yard" : "Scotland Yard";

  const list = [...targets].sort((a, b) => a[0] - b[0]);
  const host = S.host === me;
  part("act", [over, host, list, movable, sel, black, dbl, g.black, g.double, g.second, g.turn], () => {
    if (over) return [host ? h("div", {className: "chips"}, h("button", {className: "go", onclick: () => send({t: "again"})}, "Play again"), S.solo && h("button", {onclick: () => { leave(); setup(); }}, "Change setup")) : h("p", {}, "The host can start another game.")];
    if (!mine) return [];
    const out = [];
    if (g.turn === "x") {
      const tog = (on, name, left, set) => h("button", {className: "tog", "aria-pressed": on, disabled: !left, onclick: set}, name, h("small", {}, left + " left"));
      out.push(h("div", {className: "chips"},
        tog(black, "Black ticket", g.black, () => { black = !black; render(); }),
        !g.second && tog(dbl, "Double move", g.double, () => { dbl = !dbl; render(); })));
    } else if (movable.length > 1) {
      out.push(h("div", {className: "chips pieces"}, ...movable.map(i => {
        const p = g.pawns[i];
        return h("button", {className: "chip", style: "--c:" + colourOf(p), "aria-pressed": i === sel, onclick: () => { sel = i; render(); Map2D.focus(p[1]); }}, h("i"), (p[0] ? p[0] === me ? "You" : seat(p[0])[1] : "Police") + " at " + p[1]);
      })));
    }
    out.push(h("h2", {}, "Tap the map, or go to"));
    out.push(h("div", {className: "chips"}, ...list.flatMap(([n, ks]) => ks.map(k => h("button", {className: "chip " + k, title: KIND[k], "aria-label": `${KIND[k]} to ${n}`, onclick: () => move(n, k)}, h("i"), String(n))))));
    return out;
  });

  part("log", g.log, () => {
    const cells = [];
    for (let i = 1; i <= Math.max(24, g.log.length); i++) {
      const l = g.log[i - 1], s = SURFACE.includes(i);
      cells.push(h("li", {className: [s && "s", l && l[0], l && "k-" + l[0], l && !s && "h"].filter(Boolean).join(" "), title: l ? `Move ${i}: ${KIND[l[0]]}${l[1] ? " to " + l[1] : ""}` : s ? `Mr. X surfaces after move ${i}` : ""},
        h("b", {}, String(i)), h("span", {}, l ? l[1] ? String(l[1]) : KIND[l[0]][0] : ""), l && l[2] ? h("em", {}, "2\u00d7") : null));
    }
    return [h("h2", {}, "Mr. X\u2019s travel log"), h("ol", {}, ...cells)];
  });

  part("team", [S.seats, g.pawns.map(p => [p[0], p[3], p[2]]), g.wallets, g.black, g.double, g.turn], () => {
    const tix = v => h("span", {className: "tix"}, ...v.map(([k, n]) => h("span", {className: (k === "2" ? "x two" : k) + (n ? "" : " zero"), title: k === "2" ? "Double moves" : KIND[k] + " tickets"}, k === "2" ? n + " double" : String(n))));
    const who = (c, name, t, cls) => h("div", {className: "who " + cls}, h("span", {className: "dot", style: "--c:" + c}), h("span", {className: "n"}, name), t);
    const rows = [who("#f4f7f7", `Mr. X: ${xName}${myX() ? " (you)" : x && x[4] ? " (bot)" : ""}`, tix([["x", g.black], ["2", g.double]]), x && x[3] ? "" : "off")];
    for (const s of S.seats) {
      const ps = g.pawns.filter(p => p[0] === s[0]);
      if (ps.length) rows.push(who(COLOURS[s[2]], s[1] + (s[0] === me ? " (you)" : s[4] ? " (bot)" : s[3] ? "" : s[5] ? " (left)" : " (offline)"), tix(["t", "b", "u"].map((k, i) => [k, g.wallets[ps[0][2]][i]])), (s[3] ? "" : "off ") + (g.turn === "d" && ps.every(p => p[3]) ? "done" : "")));
    }
    const cops = g.pawns.filter(p => !p[0]);
    if (cops.length) rows.push(who("#cfd8dc", cops.length > 1 ? cops.length + " police" : "Police", h("small", {}, "no tickets needed"), g.turn === "d" && cops.every(p => p[3]) ? "done" : ""));
    return rows;
  });

  if (turn !== lastTurn && mine) Map2D.focus(g.turn === "x" ? g.x : g.pawns[sel][1]);
  if (!lastTurn && !mine) Map2D.focus(g.x || (g.pawns.find(p => p[0] === me) || g.pawns[0])[1]);
  if (over && lastTurn !== turn) { Map2D.fit(); $("panel").scrollTop = 0; }
  lastTurn = turn;
}
$("leave").onclick = () => { leave(); };

function swatches(current, taken, pick) {
  return h("div", {className: "sws", role: "group", "aria-label": "Colour"}, ...Object.keys(COLOURS).map(c =>
    h("button", {type: "button", style: "--c:" + COLOURS[c], title: c, "aria-label": c, "aria-pressed": c === current, disabled: taken.includes(c) && c !== current, onclick: e => pick(c, e.currentTarget)})));
}

function home() {
  part("card", "home" + homeNote, () => {
    let colour = store.get("colour") || "red";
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
      h("div", {}, h("h1", {}, "Scotland Yard"), h("p", {}, homeNote || "One player vanishes into London. Everyone else hunts them down.")),
      h("label", {}, "Your name", name),
      swatches(colour, [], (c, b) => { colour = c; for (const o of b.parentNode.children) o.setAttribute("aria-pressed", o === b); }),
      ONLINE ? h("label", {}, "Lobby name", code) : null,
      ONLINE ? h("div", {className: "row"}, h("button", {className: "grow" + (invited ? "" : " go"), onclick: () => join("create")}, "Create lobby"), h("button", {className: "grow" + (invited ? " go" : ""), onclick: () => join("join")}, "Enter"), h("button", {onclick: () => join("watch")}, "Watch")) :
      h("div", {className: "row"}, code, h("button", {className: invited ? "go" : "", onclick: () => join("join")}, "Join"), h("button", {onclick: () => join("watch")}, "Watch")),
      !ONLINE && h("div", {className: "row"}, create, h("label", {className: "check"}, pub, "List it for others")),
      h("button", {onclick: () => { store.set("name", name.value.trim()); store.set("colour", colour); draft = code.value; setup(); }}, "Play against the computer"),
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
  const choose = (label, key, list) => h("div", {role: "group", "aria-label": label}, h("h2", {}, label), h("div", {className: "seg"}, ...list.map(([v, t]) =>
    h("button", {type: "button", "aria-pressed": o[key] === v, onclick: e => { o[key] = v; for (const b of e.currentTarget.parentNode.children) b.setAttribute("aria-pressed", b === e.currentTarget); say(); }}, t))));
  const form = h("form", {}, h("h1", {}, "Play against the computer"), h("label", {}, "Your name", name),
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
  part("card", [S.code, S.seats, S.host, S.wantx, me], () => {
    const mine = seat(me), det = Math.max(1, S.seats.length - 1), police = Math.max(0, 4 - Math.max(2, det));
    const rows = S.seats.map(s => {
      const isX = S.wantx === s[0], can = host || s[0] === me && (isX || !S.wantx);
      return h("div", {className: "who seat" + (s[3] ? "" : " off")}, h("span", {className: "dot", style: "--c:" + COLOURS[s[2]]}),
        h("span", {className: "n"}, s[1] + (s[0] === me ? " (you)" : "") + (s[0] === S.host ? ", host" : "") + (s[4] ? ` (bot, ${s[4]})` : "")),
        host && s[4] && h("button", {"aria-label": "Remove " + s[1], onclick: () => send({t: "dropbot", id: s[0]})}, "Remove"),
        can ? h("button", {className: isX ? "isx" : "", "aria-pressed": isX, onclick: () => send({t: "wantx", id: isX ? 0 : s[0]})}, isX ? "Mr. X" : "Make Mr. X") : isX ? h("small", {}, "Mr. X") : null);
    });
    const link = location.origin + location.pathname + "#" + encodeURIComponent(S.code);
    return [
      h("div", {className: "row"}, h("div", {className: "grow"}, h("p", {}, ONLINE ? "Lobby" : "Game code"), h("div", {className: ONLINE ? "code named" : "code"}, S.code)), h("button", {onclick: () => copy(link)}, "Copy invite link")),
      h("div", {}, ...rows),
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
