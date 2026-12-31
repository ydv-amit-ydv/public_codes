"use strict";
// The map. Two canvases: streets are repainted only when the view changes,
// pieces only when something moves. When nothing happens, nothing runs.
const Map2D = (() => {
  const P = BOARD.pos, N = P.length - 1;
  const C = {t: "#f2b93b", b: "#2cc3a7", u: "#ff5d73", w: "#b9c9d0", x: "#f4f7f7"};
  const LINKS = Array.from({length: N + 1}, () => ({t: [], b: [], u: [], w: []}));
  const ROUTE = {};
  for (const k of "tbuw") for (const r of BOARD[k]) {
    const a = r[0], b = r[r.length - 1];
    LINKS[a][k].push(b); LINKS[b][k].push(a);
    if (k === "b") ROUTE[a + "-" + b] = r;
  }
  const el = document.getElementById("map");
  const base = document.getElementById("base"), over = document.getElementById("over");
  const cb = base.getContext("2d", {alpha: false}), co = over.getContext("2d");
  const line = (path, pts) => { path.moveTo(...P[pts[0]]); for (let i = 1; i < pts.length; i++) path.lineTo(...P[pts[i]]); };
  const paths = {};
  for (const k of "tbu") { paths[k] = new Path2D(); for (const r of BOARD[k]) line(paths[k], r); }
  const river = new Path2D("M1800 600C1640 640 1560 625 1480 612S1330 575 1230 575S1060 545 1010 640S930 850 925 930S830 1065 720 1095S560 1150 480 1165S440 1240 430 1400");
  const rail = LINKS.map(l => l.u.length > 0), bus = LINKS.map(l => l.b.length > 0);
  const calm = matchMedia("(prefers-reduced-motion:reduce)").matches;

  let W = 0, H = 0, dpr = 1, s = 1, ox = 0, oy = 0;
  let dirtyBase = false, dirtyOver = false, raf = 0;
  let scene = {pieces: [], targets: [], ghost: 0, trail: null, sel: null};
  const anim = new Map();   // piece key -> {from, to, t0}

  function frame(now) {
    raf = 0;
    if (dirtyBase) { dirtyBase = false; paintBase(); dirtyOver = true; }
    if (dirtyOver || anim.size) { dirtyOver = false; paintOver(now); }
    if (anim.size) ask();
  }
  function ask() { if (!raf) raf = requestAnimationFrame(frame); }
  const redraw = () => { dirtyBase = true; ask(); };

  function paintBase() {
    const c = cb;
    c.setTransform(1, 0, 0, 1, 0, 0);
    c.fillStyle = "#0d171c"; c.fillRect(0, 0, base.width, base.height);
    c.setTransform(s * dpr, 0, 0, s * dpr, ox * dpr, oy * dpr);
    c.lineJoin = c.lineCap = "round";
    c.strokeStyle = "#17323f"; c.lineWidth = 58; c.stroke(river);
    c.strokeStyle = "#1f6f66"; c.lineWidth = 9; c.stroke(paths.b);
    c.strokeStyle = "#0d171c"; c.lineWidth = 4.6; c.stroke(paths.t);
    c.strokeStyle = "#c2943a"; c.lineWidth = 2.4; c.stroke(paths.t);
    c.strokeStyle = "#e0506580"; c.lineWidth = 4; c.setLineDash([14, 9]); c.stroke(paths.u);
    c.strokeStyle = "#b9c9d0"; c.lineWidth = 3; c.setLineDash([2, 8]);
    c.beginPath();
    for (const [a, b] of BOARD.w) { c.moveTo(...P[a]); c.lineTo(...P[b]); }
    c.stroke(); c.setLineDash([]);
    // Stations: yellow ring = taxi, thick green ring = bus, solid red = underground.
    const text = s * 11 > 5.5;
    c.textAlign = "center"; c.textBaseline = "middle"; c.font = "600 11.5px system-ui,sans-serif";
    const x0 = -ox / s - 20, x1 = (W - ox) / s + 20, y0 = -oy / s - 20, y1 = (H - oy) / s + 20;
    for (let n = 1; n <= N; n++) {
      const [x, y] = P[n];
      if (x < x0 || x > x1 || y < y0 || y > y1) continue;
      c.beginPath(); c.arc(x, y, bus[n] ? 14 : 12.5, 0, 7);
      c.fillStyle = rail[n] ? "#d9405a" : "#14242c"; c.fill();
      c.lineWidth = bus[n] ? 3.6 : 2; c.strokeStyle = bus[n] ? C.b : C.t; c.stroke();
      if (text) { c.fillStyle = "#fff"; c.fillText(n, x, y + .5); }
    }
  }

  function paintOver(now) {
    const c = co;
    c.setTransform(1, 0, 0, 1, 0, 0); c.clearRect(0, 0, over.width, over.height);
    c.setTransform(s * dpr, 0, 0, s * dpr, ox * dpr, oy * dpr);
    // Rings keep a readable size on screen even when zoomed far out.
    const z = Math.max(1, .52 / s);
    if (scene.trail) {
      c.lineWidth = 5 * z; c.strokeStyle = "#f4f7f7a0"; c.lineJoin = "round";
      c.beginPath(); scene.trail.forEach((n, i) => i ? c.lineTo(...P[n]) : c.moveTo(...P[n])); c.stroke();
    }
    if (scene.ghost) {
      const [x, y] = P[scene.ghost];
      c.lineWidth = 4 * z; c.strokeStyle = "#f4f7f7"; c.setLineDash([7 * z, 5 * z]);
      c.beginPath(); c.arc(x, y, 25 * z, 0, 7); c.stroke(); c.setLineDash([]);
      label(c, x, y - 36 * z, "X seen here", z);
    }
    for (const [n, kinds] of scene.targets) {
      const [x, y] = P[n], step = Math.PI * 2 / kinds.length;
      c.beginPath(); c.arc(x, y, 21 * z, 0, 7); c.fillStyle = "#ffffff26"; c.fill();
      c.lineWidth = 5 * z;
      kinds.forEach((k, i) => { c.beginPath(); c.strokeStyle = C[k]; c.arc(x, y, 20 * z, i * step - 1.57, (i + 1) * step - 1.57); c.stroke(); });
    }
    for (const p of scene.pieces) {
      let [x, y] = P[p.at];
      const a = anim.get(p.key);
      if (a) {
        const f = Math.min(1, (now - a.t0) / 190), e = 1 - (1 - f) ** 3, q = P[a.from];
        x = q[0] + (x - q[0]) * e; y = q[1] + (y - q[1]) * e;
        if (f >= 1) anim.delete(p.key);
      }
      if (p.key === scene.sel) { c.beginPath(); c.arc(x, y, 24 * z, 0, 7); c.lineWidth = 3 * z; c.strokeStyle = "#fff"; c.stroke(); }
      c.beginPath(); c.arc(x, y, 17 * z, 0, 7); c.fillStyle = "#0d171c"; c.fill();
      c.globalAlpha = p.faded ? .5 : 1; c.fillStyle = p.colour; c.fill();
      c.lineWidth = 3 * z; c.strokeStyle = "#0d171c"; c.stroke();
      c.fillStyle = "#0d171c"; c.font = `750 ${(p.text.length > 2 ? 12 : 15) * z}px system-ui,sans-serif`;
      c.textAlign = "center"; c.textBaseline = "middle"; c.fillText(p.text, x, y + z);
      c.globalAlpha = 1;
    }
  }
  function label(c, x, y, t, z) {
    c.font = `650 ${13 * z}px system-ui,sans-serif`; c.textAlign = "center"; c.textBaseline = "middle";
    const w = c.measureText(t).width + 14 * z;
    c.fillStyle = "#f4f7f7"; c.fillRect(x - w / 2, y - 10 * z, w, 20 * z);
    c.fillStyle = "#0d171c"; c.fillText(t, x, y + z);
  }

  // ---- view ----
  const side = () => W > 760 ? 64 : 0;      // room for the zoom buttons
  const fitScale = () => Math.min((W - side()) / 1650, H / 1240);
  function clamp() {
    s = Math.min(3, Math.max(fitScale() * .9, s));
    ox = Math.min(W * .6, Math.max(W * .4 - 1630 * s, ox));
    oy = Math.min(H * .6, Math.max(H * .4 - 1210 * s, oy));
  }
  function fit() { s = fitScale(); ox = (W - side() - 1630 * s) / 2; oy = (H - 1206 * s) / 2; redraw(); }
  function zoom(f, x = W / 2, y = H / 2) {
    const k = Math.min(3, Math.max(fitScale() * .9, s * f)) / s;
    ox = x - (x - ox) * k; oy = y - (y - oy) * k; s *= k; clamp(); redraw();
  }
  /** On small screens bring a station into view at a readable size. */
  function focus(n) {
    if (W > 760 || !n) return;
    s = Math.max(s, .8); ox = W / 2 - P[n][0] * s; oy = H / 2 - P[n][1] * s; clamp(); redraw();
  }
  let fitted = true;
  new ResizeObserver(() => {
    W = el.clientWidth; H = el.clientHeight; dpr = Math.min(2, devicePixelRatio || 1);
    if (!W || !H) return;
    for (const c of [base, over]) { c.width = W * dpr; c.height = H * dpr; }
    if (fitted) fit(); else { clamp(); redraw(); }
  }).observe(el);

  // ---- pointer ----
  const api = {onTap() {}, onMove() {}};
  const down = new Map();
  let travel = 0, gap = 0;
  const at = e => { const r = el.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  /** The station under a point, among those that matter right now. */
  function hit(x, y, wanted, reach = 26) {
    let best = 0, d = reach;
    for (const n of wanted) {
      const q = Math.hypot(P[n][0] * s + ox - x, P[n][1] * s + oy - y);
      if (q < d) { d = q; best = n; }
    }
    return best;
  }
  const canvasEvent = e => e.target === over || e.target === base;
  el.addEventListener("pointerdown", e => {
    if (!canvasEvent(e)) return;
    over.setPointerCapture(e.pointerId); down.set(e.pointerId, at(e)); if (down.size === 1) travel = 0; else travel = 99;
    if (down.size === 2) { const [a, b] = [...down.values()]; gap = Math.hypot(a[0] - b[0], a[1] - b[1]); }
  });
  el.addEventListener("pointermove", e => {
    const p = at(e), q = down.get(e.pointerId);
    if (!q) { if (canvasEvent(e)) el.classList.toggle("hit", !!api.onMove(...p)); return; }
    down.set(e.pointerId, p);
    if (down.size === 1) {
      travel += Math.hypot(p[0] - q[0], p[1] - q[1]);
      if (travel < 6) return;
      el.classList.add("drag"); fitted = false; ox += p[0] - q[0]; oy += p[1] - q[1]; clamp(); redraw();
    } else if (down.size === 2) {
      const [a, b] = [...down.values()], g = Math.hypot(a[0] - b[0], a[1] - b[1]);
      fitted = false; if (gap > 0) zoom(g / gap, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); gap = g;
    }
  });
  const up = e => {
    if (!down.delete(e.pointerId)) return;
    el.classList.remove("drag");
    if (e.type === "pointerup" && !down.size && travel < 6) api.onTap(...at(e));
  };
  el.addEventListener("pointerup", up); el.addEventListener("pointercancel", up);
  el.addEventListener("wheel", e => { e.preventDefault(); fitted = false; zoom(Math.exp(-e.deltaY * (e.ctrlKey ? .01 : .0016)), ...at(e)); }, {passive: false});
  document.getElementById("zin").onclick = () => { fitted = false; zoom(1.4); };
  document.getElementById("zout").onclick = () => { fitted = false; zoom(1 / 1.4); };
  document.getElementById("zfit").onclick = () => { fitted = true; fit(); };

  return Object.assign(api, {
    LINKS, hit, fit, focus,
    screen: n => [P[n][0] * s + ox, P[n][1] * s + oy],
    show(next) {
      const old = {};
      for (const p of scene.pieces) old[p.key] = p.at;
      if (!calm) for (const p of next.pieces)
        if (old[p.key] && old[p.key] !== p.at) anim.set(p.key, {from: old[p.key], t0: performance.now()});
      scene = next; dirtyOver = true; ask();
    },
  });
})();
