"use strict";
// The map. Two canvases: the city and its lines are repainted only when the view
// changes, everything that moves is on the second one. Traffic and the river run
// at a low rate while somebody is playing, and stop when nobody touched the page
// for a while, so a long game does not drain a phone.
const Map2D = (() => {
  const P = BOARD.pos, N = P.length - 1, TAU = Math.PI * 2;
  const C = {t: "#ffc65c", b: "#37e0c2", u: "#ff4d7e", w: "#cfe0ff", x: "#ffffff"};
  const LINKS = Array.from({length: N + 1}, () => ({t: [], b: [], u: [], w: []}));
  const ROUTE = {};
  for (const k of "tbuw") for (const r of BOARD[k]) {
    const a = r[0], b = r[r.length - 1];
    LINKS[a][k].push(b); LINKS[b][k].push(a);
    if (k === "b") { ROUTE[a + "-" + b] = r; ROUTE[b + "-" + a] = [...r].reverse(); }
  }
  const el = document.getElementById("map");
  const base = document.getElementById("base"), over = document.getElementById("over");
  const cb = base.getContext("2d", {alpha: false}), co = over.getContext("2d");
  const paths = {};
  for (const k of "tbuw") { paths[k] = new Path2D(); for (const r of BOARD[k]) r.forEach((n, i) => i ? paths[k].lineTo(...P[n]) : paths[k].moveTo(...P[n])); }
  const river = new Path2D(City.FLOW);
  const rail = LINKS.map(l => l.u.length > 0), bus = LINKS.map(l => l.b.length > 0);
  const calm = matchMedia("(prefers-reduced-motion:reduce)").matches;

  let W = 0, H = 0, dpr = 1, s = 1, ox = 0, oy = 0, home = false;
  let dirtyBase = false, dirtyOver = false, raf = 0, last = 0, awake = 0, glide = null;
  let city = null, quiet = null, cityAt = 0, hover = 0, suspects = null;
  let scene = {pieces: [], targets: [], ghost: 0, trail: null, sel: null};
  const anim = new Map();   // piece key -> its ride
  let fx = [];              // short effects: {type, t0, ms, ...}

  // ---- the loop ----
  function frame(now) {
    raf = 0;
    const busy = anim.size || fx.length || glide || dirtyBase || dirtyOver || city && now - cityAt < 700;
    const ambient = !calm && now < awake && !document.hidden;
    if (!busy && now - last < 31) { if (ambient) ask(); return; }     // about 30 a second is plenty for traffic
    if (glide) {
      const f = Math.min(1, (now - glide.t0) / glide.ms), e = 1 - (1 - f) ** 3, [a, b] = [glide.from, glide.to];
      s = a[0] * (b[0] / a[0]) ** e; const cx = a[1] + (b[1] - a[1]) * e, cy = a[2] + (b[2] - a[2]) * e;
      ox = W / 2 - cx * s; oy = H / 2 - cy * s; dirtyBase = true; if (f >= 1) glide = null;
    }
    if (city && now - cityAt < 700) dirtyBase = true;
    if (dirtyBase) { dirtyBase = false; paintBase(now); }
    dirtyOver = false; paintOver(now, Math.min(60, now - last), ambient); last = now;
    if (anim.size || fx.length || glide || ambient || dirtyBase || city && now - cityAt < 700) ask();
  }
  function ask() { if (!raf) raf = requestAnimationFrame(frame); }
  const redraw = () => { dirtyBase = true; ask(); };
  const wake = () => { awake = performance.now() + 40000; ask(); };
  for (const e of ["pointermove", "pointerdown", "keydown", "focus"]) addEventListener(e, wake, {passive: true});
  document.addEventListener("visibilitychange", () => document.hidden || wake());

  function paintBase(now) {
    const c = cb;
    c.setTransform(1, 0, 0, 1, 0, 0); c.fillStyle = "#090d26"; c.fillRect(0, 0, base.width, base.height);
    c.setTransform(s * dpr, 0, 0, s * dpr, ox * dpr, oy * dpr); c.lineJoin = c.lineCap = "round";
    if (home) {
      const seen = city ? Math.min(1, (now - cityAt) / 700) : 0;
      if (seen < 1) { c.strokeStyle = "#143a78"; c.lineWidth = 80; c.stroke(river); }
      if (city) { c.globalAlpha = seen; c.drawImage(city, City.X0, City.Y0, City.X1 - City.X0, City.Y1 - City.Y0); c.globalAlpha = 1; }
      c.strokeStyle = "#ffc65c80"; c.lineWidth = 2; c.stroke(paths.t); return;
    }
    if (!quiet) quiet = City.board(1);
    c.fillStyle = "#10173a"; c.fillRect(-4000, -4000, 9000, 9000);
    c.drawImage(quiet, City.X0, City.Y0, City.X1 - City.X0, City.Y1 - City.Y0);
    const big = 1 + .3 * Math.min(1, Math.max(0, (1.15 - s) / .5));      // larger stations when seen from afar
    c.setLineDash([12, 10]); c.strokeStyle = "#c8406e"; c.lineWidth = 2.6; c.stroke(paths.u); c.setLineDash([]);
    c.strokeStyle = "#1f8577"; c.lineWidth = 7.5; c.stroke(paths.b);
    c.strokeStyle = "#10173a"; c.lineWidth = 3.8; c.stroke(paths.t);
    c.strokeStyle = "#c9a566"; c.lineWidth = 1.9; c.stroke(paths.t);
    c.setLineDash([1, 9]); c.strokeStyle = "#9db2dd"; c.lineWidth = 3; c.stroke(paths.w); c.setLineDash([]);
    // Stations: amber ring = taxi, outer green ring = bus, filled red = underground.
    const text = s * 11 > 5.2;
    c.textAlign = "center"; c.textBaseline = "middle"; c.font = `${12.5 * big}px SYHead,system-ui,sans-serif`;
    const x0 = -ox / s - 20, x1 = (W - ox) / s + 20, y0 = -oy / s - 20, y1 = (H - oy) / s + 20;
    for (let n = 1; n <= N; n++) { const [x, y] = P[n]; if (x > x0 && x < x1 && y > y0 && y < y1) station(c, n, big, text); }
  }
  function station(c, n, big, text, lit) {
    const [x, y] = P[n], r = (bus[n] || rail[n] ? 14 : 12.5) * big;
    c.beginPath(); c.arc(x, y, r + 2.4 * big, 0, 7); c.fillStyle = "#10173a"; c.fill();
    c.beginPath(); c.arc(x, y, r, 0, 7); c.fillStyle = lit ? "#fff" : rail[n] ? "#c22f5d" : "#1a2250"; c.fill();
    c.lineWidth = (bus[n] ? 3 : 1.8) * big; c.strokeStyle = bus[n] ? "#2fbfa8" : "#c9a566"; c.stroke();
    if (text) { c.fillStyle = lit ? "#10173a" : "#fff"; c.fillText(n, x, y + .8); }
  }

  // ---- life in the streets ----
  const cars = [];
  for (let i = 0; i < 54; i++) { const r = BOARD.t[i * 5 % BOARD.t.length]; cars.push({a: r[0], b: r[1], d: (i * 37) % 60, v: 13 + i * 7 % 15}); }
  const flow = []; { const p = document.createElementNS("http://www.w3.org/2000/svg", "path"); p.setAttribute("d", City.FLOW); const l = p.getTotalLength(); for (let i = 0; i <= 160; i++) { const q = p.getPointAtLength(l * i / 160); flow.push([q.x, q.y]); } }
  const boats = [{d: 30, v: 1.1, o: -13}, {d: 78, v: -.8, o: 14}, {d: 118, v: .9, o: -12}];
  function streets(c, now, dt, moving) {
    for (const o of cars) {
      const [ax, ay] = P[o.a], [bx, by] = P[o.b], len = Math.hypot(bx - ax, by - ay), ux = (bx - ax) / len, uy = (by - ay) / len;
      if (moving) o.d += o.v * dt / 1000;
      if (o.d > 21 && o.d < len - 21) {
      const x = ax + ux * o.d + uy * 4.4, y = ay + uy * o.d - ux * 4.4;       // they drive on the left
      c.fillStyle = "#070a22"; c.save(); c.translate(x, y); c.rotate(Math.atan2(uy, ux)); c.fillRect(-4, -1.9, 8, 3.8);
      c.fillStyle = "#fff3c860"; c.beginPath(); c.moveTo(4, -1); c.lineTo(15, -4.5); c.lineTo(15, 4.5); c.lineTo(4, 1); c.fill();
      c.fillStyle = "#fffbe6"; c.fillRect(3, -1.8, 1.5, 1.2); c.fillRect(3, .6, 1.5, 1.2); c.fillStyle = "#ff4040"; c.fillRect(-4.4, -1.8, 1.2, 1.2); c.fillRect(-4.4, .6, 1.2, 1.2); c.restore();
      }
      if (o.d >= len) { const next = LINKS[o.b].t, i = (now * 7 | 0) % next.length, n = next[i] === o.a && next.length > 1 ? next[(i + 1) % next.length] : next[i]; o.a = o.b; o.b = n; o.d = 0; }
    }
    for (const o of boats) {
      if (moving) o.d = (o.d + o.v * dt / 1000 + 160) % 160;
      const i = o.d | 0, f = o.d - i, a = flow[i], b = flow[Math.min(160, i + 1)], ang = Math.atan2(b[1] - a[1], b[0] - a[0]) + (o.v < 0 ? Math.PI : 0), n = Math.atan2(b[1] - a[1], b[0] - a[0]) + 1.57;
      c.save(); c.translate(a[0] + (b[0] - a[0]) * f + Math.cos(n) * o.o, a[1] + (b[1] - a[1]) * f + Math.sin(n) * o.o); c.rotate(ang);
      c.strokeStyle = "#cfe4ff38"; c.lineWidth = 1.4; c.beginPath(); c.moveTo(-34, -7); c.lineTo(-10, -2); c.moveTo(-34, 7); c.lineTo(-10, 2); c.stroke();
      c.fillStyle = "#e9edff"; c.beginPath(); c.moveTo(-12, -4); c.lineTo(6, -4); c.quadraticCurveTo(13, -2, 15, 0); c.quadraticCurveTo(13, 2, 6, 4); c.lineTo(-12, 4); c.fill();
      c.fillStyle = "#33407c"; c.fillRect(-8, -2.4, 12, 4.8); c.fillStyle = "#ffd98a"; for (let j = 0; j < 4; j++) c.fillRect(-7 + j * 2.9, -1.4, 1.5, 2.8); c.restore();
    }
    // Moonlight on the water
    c.fillStyle = "#cfe4ff"; for (let i = 0; i < 90; i++) { const p = flow[i * 53 % 160], a = Math.sin(now / 620 + i * 2.4); if (a > .25) { c.globalAlpha = (a - .25) * .55; c.fillRect(p[0] + (i * 29 % 60 - 30), p[1] + (i * 17 % 56 - 28), 5 + i % 5, 1.1); } } c.globalAlpha = 1;
  }

  // ---- rides ----
  const plain = (a, b) => [P[a], P[b]];
  /** The way from a to b as points with the distance so far. */
  function way(a, b, k) {
    const pts = k !== "t" && k !== "u" && k !== "w" && ROUTE[a + "-" + b] && (k === "b" || !LINKS[a].t.includes(b)) ? ROUTE[a + "-" + b].map(n => P[n]) : plain(a, b);
    let d = 0; const at = pts.map((p, i) => { if (i) d += Math.hypot(p[0] - pts[i - 1][0], p[1] - pts[i - 1][1]); return d; });
    return {pts, at, len: d};
  }
  function along(w, d) {
    let i = 1; while (i < w.pts.length - 1 && w.at[i] < d) i++;
    const a = w.pts[i - 1], b = w.pts[i], f = Math.min(1, Math.max(0, (d - w.at[i - 1]) / (w.at[i] - w.at[i - 1] || 1)));
    return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, Math.atan2(b[1] - a[1], b[0] - a[0])];
  }
  function vehicle(c, k, x, y, ang, z) {
    c.save(); c.translate(x, y); c.rotate(ang); c.scale(z, z);
    const rr = (x, y, w, h, r, f) => { c.fillStyle = f; c.beginPath(); c.roundRect(x, y, w, h, r); c.fill(); };
    const L = k === "u" ? 34 : k === "b" ? 22 : 15, w = k === "t" ? 7.500 : 8.500;
    const beam = c.createLinearGradient(L, 0, L + 58, 0); beam.addColorStop(0, "#fff2c0a0"); beam.addColorStop(1, "#fff2c000"); c.fillStyle = beam; c.beginPath(); c.moveTo(L - 2, -w + 2); c.lineTo(L + 58, -23); c.lineTo(L + 58, 23); c.lineTo(L - 2, w - 2); c.fill();
    rr(-L + 2, -w + 3, L * 2, w * 2, 5, "#03051870");
    if (k === "t" || k === "x" || k === "w") {
      rr(-L, -w, L * 2, w * 2, 5, k === "x" ? "#05071a" : k === "w" ? "#e9edff" : "#ffc65c"); rr(-L + 5, -w + 1.8, L * 2 - 13, w * 2 - 3.6, 3, k === "x" ? "#2a1a5c" : "#15193f"); rr(-L + 8, -w + 2.600, L * 2 - 20, w * 2 - 5.200, 2, k === "x" ? "#05071a" : "#ffd98a"); if (k === "t") rr(-2, -3, 4, 6, 1, "#fff");
    } else if (k === "b") {
      rr(-L, -w, L * 2, w * 2, 3.5, "#12806f"); rr(-L + 1.5, -w + 1.5, L * 2 - 3, w * 2 - 3, 2.500, "#37e0c2"); for (let i = 0; i < 6; i++) rr(-L + 4 + i * 6.200, -w + 2.200, 4, 2.600, .8, "#0c2f3a"), rr(-L + 4 + i * 6.200, w - 4.800, 4, 2.600, .8, "#0c2f3a"); rr(-L + 6, -1.200, L * 2 - 12, 2.400, 1, "#d8fff6");
    } else for (let i = 0; i < 3; i++) { const q = -L + i * 23; rr(q, -w, 22, w * 2, i === 2 ? 6 : 3, "#ff4d7e"); rr(q + 2, -w + 2, 18, w * 2 - 4, 2, "#ffe1ea"); rr(q + 2, -2.500, 18, 5, 1, "#c21f52"); }
    c.restore();
  }

  // ---- everything that moves or changes ----
  const ease = f => f < .5 ? 4 * f * f * f : 1 - (2 - 2 * f) ** 3 / 2;
  const pieceScale = () => Math.max(1, .74 / s);              // pieces keep a readable size when zoomed far out
  function route(c, w, col, wide, z, now) {
    c.lineJoin = c.lineCap = "round"; const go = () => { c.beginPath(); w.pts.forEach((p, i) => i ? c.lineTo(...p) : c.moveTo(...p)); c.stroke(); };
    c.strokeStyle = col + "55"; c.lineWidth = wide * 2.6 * z; go(); c.strokeStyle = col; c.lineWidth = wide * z; go();
    c.strokeStyle = "#ffffffd0"; c.lineWidth = wide * .4 * z; c.setLineDash([2 * z, 12 * z]); c.lineDashOffset = -now / 28; go(); c.setLineDash([]); c.lineDashOffset = 0;
  }
  function pin(c, p, x, y, z, up, alpha = 1) {
    const r = 19 * z, cy = y - 25 * z - up;
    c.globalAlpha = .5 * alpha; c.fillStyle = "#030518"; c.beginPath(); c.ellipse(x + 3 * z, y + 3 * z, 12 * z, 6 * z, 0, 0, 7); c.fill(); c.globalAlpha = alpha;
    c.fillStyle = p.type === "x" ? "#fff" : p.colour; c.beginPath(); c.moveTo(x - 9 * z, cy + 13 * z); c.lineTo(x, y - 5 * z - up); c.lineTo(x + 9 * z, cy + 13 * z); c.fill();
    c.fillStyle = "#070a22"; c.beginPath(); c.arc(x, cy, r + 2.2 * z, 0, 7); c.fill();
    c.drawImage(Cast.sprite(p.type, p.colour, r * 2 * s * dpr * 1.09), x - r * 1.09, cy - r * 1.09, r * 2.18, r * 2.18);
    if (p.text) { c.fillStyle = "#070a22"; c.beginPath(); c.arc(x + 14 * z, cy + 13 * z, 8 * z, 0, 7); c.fill(); c.fillStyle = p.colour; c.beginPath(); c.arc(x + 14 * z, cy + 13 * z, 6.600 * z, 0, 7); c.fill(); c.fillStyle = "#0b1026"; c.font = `${9.500 * z}px SYHead,system-ui,sans-serif`; c.textAlign = "center"; c.textBaseline = "middle"; c.fillText(p.text, x + 14 * z, cy + 13.600 * z); }
    c.globalAlpha = 1;
  }
  /** Light around a station that leaves its number readable. */
  function halo(c, x, y, r0, r1, col, a) {
    const g = c.createRadialGradient(x, y, r0 * .8, x, y, r1); g.addColorStop(0, col + a); g.addColorStop(1, col + "00");
    c.fillStyle = g; c.beginPath(); c.arc(x, y, r1, 0, TAU); c.arc(x, y, r0, 0, TAU, true); c.fill();
  }
  function label(c, x, y, t, z) {
    c.font = `${13 * z}px SYHead,system-ui,sans-serif`; c.textAlign = "center"; c.textBaseline = "middle";
    const w = c.measureText(t).width + 18 * z;
    c.fillStyle = "#fff"; c.beginPath(); c.roundRect(x - w / 2, y - 11 * z, w, 22 * z, 11 * z); c.fill(); c.fillStyle = "#12163c"; c.fillText(t, x, y + .8 * z);
  }

  function paintOver(now, dt, ambient) {
    const c = co, z = pieceScale(), beat = calm || !ambient ? .5 : (1 + Math.sin(now / 300)) / 2;
    c.setTransform(1, 0, 0, 1, 0, 0); c.clearRect(0, 0, over.width, over.height);
    c.setTransform(s * dpr, 0, 0, s * dpr, ox * dpr, oy * dpr); c.lineCap = "round";
    if (home) { if (city) streets(c, now, dt, ambient); return; }
    fx = fx.filter(f => now - f.t0 < f.ms);
    // Searchlight: the city goes dark around the place where Mr. X shows up
    const spot = fx.find(f => f.type === "spot");
    if (spot) {
      const f = (now - spot.t0) / spot.ms, a = Math.min(1, f * 7, (1 - f) * 5), [x, y] = P[spot.at], in_ = Math.min(1, f * 3.2), wob = (1 - ease(in_)) * 420;
      const tx = x + Math.sin(f * 21) * wob, ty = y + Math.cos(f * 17) * wob * .6, R = (62 + 60 * (1 - in_)) * z, vx = -ox / s, vy = -oy / s, vw = W / s, vh = H / s, foot = y > vy + vh * .55 ? vy : vy + vh;
      c.fillStyle = `rgba(4,6,24,${.8 * a})`; c.fillRect(vx, vy, vw, vh);
      c.globalCompositeOperation = "destination-out"; const g = c.createRadialGradient(tx, ty, R * .55, tx, ty, R * 1.25); g.addColorStop(0, "#000"); g.addColorStop(.75, "#000"); g.addColorStop(1, "#0000"); c.fillStyle = g; c.fillRect(tx - R * 2, ty - R * 2, R * 4, R * 4);
      c.globalCompositeOperation = "lighter"; for (const sx of [vx + vw * .06, vx + vw * .94]) { const b = c.createLinearGradient(sx, foot, tx, ty); b.addColorStop(0, `rgba(190,215,255,${.05 * a})`); b.addColorStop(1, `rgba(255,240,200,${.24 * a})`); c.fillStyle = b; const n = Math.atan2(ty - foot, tx - sx) + 1.57, q = R * .95; c.beginPath(); c.moveTo(sx, foot); c.lineTo(tx + Math.cos(n) * q, ty + Math.sin(n) * q); c.lineTo(tx - Math.cos(n) * q, ty - Math.sin(n) * q); c.fill(); }
      const gl = c.createRadialGradient(tx, ty, 0, tx, ty, R * 1.1); gl.addColorStop(0, `rgba(255,240,200,${.4 * a})`); gl.addColorStop(.86, `rgba(255,240,200,${.3 * a})`); gl.addColorStop(1, "rgba(255,240,200,0)"); c.fillStyle = gl; c.fillRect(tx - R * 2, ty - R * 2, R * 4, R * 4); c.globalCompositeOperation = "source-over";
    }
    const big = 1 + .3 * Math.min(1, Math.max(0, (1.15 - s) / .5)), pen = () => { c.font = `${12.5 * big}px SYHead,system-ui,sans-serif`; c.textAlign = "center"; c.textBaseline = "middle"; };
    // While it is your turn everything you cannot use steps back
    if (scene.from && scene.targets.length && !spot && !anim.has(scene.sel)) {
      c.fillStyle = "#0c123088"; c.fillRect(-ox / s, -oy / s, W / s, H / s);
      pen();
      for (const k of "ubt") { c.strokeStyle = C[k]; c.lineWidth = (k === "b" ? 7 : 3.6) * Math.min(1.3, z); for (const [n, kinds] of scene.targets) if (kinds.includes(k) || kinds.includes("x") && LINKS[scene.from][k].includes(n)) { const w = way(scene.from, n, k); c.beginPath(); w.pts.forEach((p, i) => i ? c.lineTo(...p) : c.moveTo(...p)); c.stroke(); } }
      for (const n of suspects || []) station(c, n, big, true);
      for (const p of scene.pieces) station(c, p.at, big, true);
      for (const [n] of scene.targets) station(c, n, big, true, true);
    }
    if (suspects) for (const n of suspects) {
      const [x, y] = P[n]; halo(c, x, y, 16.5 * Math.min(1.25, z), 40 * z, "#b46cff", "ff");
      c.lineWidth = 3 * z; c.strokeStyle = "#ecd6ff"; c.setLineDash([5, 4]); c.lineDashOffset = ambient ? -now / 60 : 0; c.beginPath(); c.arc(x, y, 20 * z, 0, 7); c.stroke(); c.setLineDash([]);
    }
    if (scene.trail) {
      scene.trail.forEach((q, i) => { if (i) route(c, way(scene.trail[i - 1][0], q[0], q[1]), q[1] === "x" ? "#c9b6ff" : C[q[1]], 5, z, now); });
      scene.trail.forEach((q, i) => { if (!i || scene.trail.length < 2) { c.fillStyle = "#fff"; c.beginPath(); c.arc(...P[q[0]], 7 * z, 0, 7); c.fill(); } });
    }
    const target = scene.targets.find(t => t[0] === hover);
    if (hover && !target) for (const k of "wubt") for (const n of LINKS[hover][k]) route(c, way(hover, n, k), C[k], k === "b" ? 6 : 4, 1, now);
    if (target && scene.from) { const k = target[1][0]; route(c, way(scene.from, hover, k), k === "x" ? "#c9b6ff" : C[k], 6, z, now); }
    if (hover) { pen(); station(c, hover, big, true, !!target); if (target) station(c, scene.from, big, true); c.strokeStyle = "#fff"; c.lineWidth = 2.500 * z; c.beginPath(); c.arc(...P[hover], 20 * z, 0, 7); c.stroke(); }

    if (scene.ghost) {
      const [x, y] = P[scene.ghost];
      c.lineWidth = 3 * z; c.strokeStyle = "#fff"; c.setLineDash([7 * z, 5 * z]); c.lineDashOffset = ambient ? -now / 50 : 0; c.beginPath(); c.arc(x, y, 21 * z, 0, 7); c.stroke(); c.setLineDash([]);
      pin(c, {type: "x", colour: "#ffffff"}, x, y, z, 0, spot ? 1 : .62); label(c, x, y + 32 * z, scene.seen || "Seen here", z * .9);
    }
    const list = scene.pieces.map(p => {
      let [x, y] = P[p.at], up = 0; const a = anim.get(p.key);
      if (a) {
        const f = Math.max(0, Math.min(1, (now - a.t0) / a.ms)), q = along(a.way, a.way.len * ease(f)); [x, y] = q; up = 7 * z * Math.min(1, f * 6, (1 - f) * 6);
        if (f > .02 && f < .98) a.car = [a.kind, x, y, q[2]]; else a.car = null;
        if (f >= 1) { anim.delete(p.key); fx.push({type: "ring", at: p.at, colour: p.colour, t0: now, ms: 520}); up = 0; }
      } else if (p.key === scene.sel && ambient) up = Math.abs(Math.sin(now / 260)) * 5 * z;
      if (p.dx) x += p.dx * z;
      return [p, x, y, up, a];
    }).sort((a, b) => a[2] - b[2]);
    for (const f of fx) if (f.type === "ring") { const q = (now - f.t0) / f.ms; c.globalAlpha = 1 - q; c.strokeStyle = f.colour; c.lineWidth = 5 * z * (1 - q) + 1; c.beginPath(); c.arc(...P[f.at], (16 + 40 * q) * z, 0, 7); c.stroke(); c.globalAlpha = 1; }
      else if (f.type === "siren") for (const [k, col] of [[0, "#ff3b5c"], [1, "#3b8bff"]]) { const q = ((now - f.t0) / 520 + k / 2) % 1, a = Math.min(1, (f.ms - now + f.t0) / 500); c.globalAlpha = (1 - q) * a; const g = c.createRadialGradient(...P[f.at], 0, ...P[f.at], (30 + 120 * q) * z); g.addColorStop(0, col + "00"); g.addColorStop(.7, col + "70"); g.addColorStop(1, col + "00"); c.fillStyle = g; c.beginPath(); c.arc(...P[f.at], (30 + 120 * q) * z, 0, 7); c.fill(); c.globalAlpha = 1; }
    for (const [p, x, y, up, a] of list) {
      if (a && a.car) vehicle(c, a.car[0], a.car[1], a.car[2], a.car[3], z);
      if (p.key === scene.sel && !a) halo(c, x, y, 17 * z, 36 * z, "#ffffff", "b0");
      pin(c, p, x, y, z, up, p.faded && !a ? .55 : 1);
    }
    // Above the pieces, so that nobody stands in front of a station you can go to
    pen();
    for (const [n, kinds] of scene.targets) {
      const [x, y] = P[n], step = TAU / kinds.length, on = n === hover, r = (on ? 24 : 20.500 + 2 * beat) * z;
      halo(c, x, y, r * .9, r * 2.1, kinds[0] === "x" ? "#c9b6ff" : C[kinds[0]], "a0");
      if (!spot) station(c, n, big, true, true);
      c.lineCap = "butt"; c.lineWidth = 7.500 * z; c.strokeStyle = "#0a0d28"; c.beginPath(); c.arc(x, y, r, 0, 7); c.stroke(); c.lineWidth = (on ? 6 : 4.800) * z;
      kinds.forEach((k, i) => { c.beginPath(); c.strokeStyle = C[k]; c.arc(x, y, r, i * step - 1.57, (i + 1) * step - 1.57); c.stroke(); }); c.lineCap = "round";
    }
    for (const f of fx) {
      const q = (now - f.t0) / f.ms;
      if (f.type === "puff") for (let i = 0; i < 9; i++) { const a = i * 2.4, r = q * (18 + i * 5) * z; c.globalAlpha = (1 - q) * .55; c.fillStyle = i % 2 ? "#8f7bd8" : "#2a2358"; c.beginPath(); c.arc(P[f.at][0] + Math.cos(a) * r, P[f.at][1] + Math.sin(a) * r - q * 24 * z, (7 + q * 13) * z, 0, 7); c.fill(); c.globalAlpha = 1; }
      if (f.type === "say") { const it = list.find(l => l[0].key === f.key), [x, y] = it ? [it[1], it[2]] : f.at ? P[f.at] : [0, 0]; if (!x) continue; const e = Math.min(1, q * 9), g = Math.min(1, (1 - q) * 5); c.globalAlpha = g; const by = y - (66 + q * 10) * z; c.fillStyle = "#fff"; c.beginPath(); c.arc(x, by, 17 * z * e, 0, 7); c.fill(); c.beginPath(); c.moveTo(x - 5 * z, by + 14 * z * e); c.lineTo(x, by + 23 * z * e); c.lineTo(x + 5 * z, by + 14 * z * e); c.fill(); c.font = `${20 * z * e}px system-ui,sans-serif`; c.textAlign = "center"; c.textBaseline = "middle"; c.fillStyle = "#12163c"; c.fillText(f.text, x, by + 1.5 * z); c.globalAlpha = 1; }
    }
  }

  // ---- view ----
  const side = () => W > 760 ? 64 : 0;      // room for the buttons
  const fitScale = () => Math.min((W - side()) / 1650, H / 1250);
  function clamp() {
    s = Math.min(3, Math.max(fitScale() * .9, s));
    ox = Math.min(W * .6, Math.max(W * .4 - 1630 * s, ox)); oy = Math.min(H * .6, Math.max(H * .4 - 1210 * s, oy));
  }
  function whole() { const q = fitScale(); return [q, (W / 2 - (W - side() - 1630 * q) / 2) / q, (H / 2 - (H - 1190 * q) / 2) / q]; }
  function turnTo(to, ms) {
    if (calm || !ms) { s = to[0]; ox = W / 2 - to[1] * s; oy = H / 2 - to[2] * s; glide = null; }
    else glide = {from: [s, (W / 2 - ox) / s, (H / 2 - oy) / s], to, t0: performance.now(), ms};
    redraw();
  }
  function fit(ms = 0) {
    fitted = true;
    if (home) { const q = Math.max(W / 1500, H / 1100); return turnTo([q, 860, 610], 0); }
    turnTo(whole(), ms);
  }
  function zoom(f, x = W / 2, y = H / 2) {
    glide = null; const k = Math.min(3, Math.max(fitScale() * .9, s * f)) / s;
    ox = x - (x - ox) * k; oy = y - (y - oy) * k; s *= k; clamp(); redraw();
  }
  /** On small screens bring a station into view at a readable size. */
  function focus(n) {
    if (W > 760 || !n || home) return;
    fitted = false; const q = Math.max(glide ? glide.to[0] : s, .8); turnTo([q, P[n][0], P[n][1]], 480);
  }
  let fitted = true;
  new ResizeObserver(() => {
    if (el.clientWidth === W && el.clientHeight === H) return;
    W = el.clientWidth; H = el.clientHeight; dpr = home ? 1 : Math.min(2, devicePixelRatio || 1);
    if (!W || !H) return;
    for (const c of [base, over]) { c.width = W * dpr; c.height = H * dpr; }
    if (fitted) fit(); else { glide = null; clamp(); redraw(); }
  }).observe(el);
  setTimeout(() => City.build(Math.max(screen.width, screen.height) * (devicePixelRatio || 1) > 1500 ? 1.5 : 1.25, cv => { city = cv; cityAt = calm ? -1e9 : performance.now(); redraw(); }), 30);
  if (document.fonts) document.fonts.load("12px SYHead").then(redraw, () => {});

  // ---- pointer ----
  const api = {onTap() {}, onMove() {}, onHover() {}};
  const down = new Map();
  let travel = 0, gap = 0;
  const at = e => { const r = el.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  /** The station under a point, among those that matter right now. */
  function hit(x, y, wanted, reach = 26) {
    let best = 0, d = reach;
    for (const n of wanted) { const q = Math.hypot(P[n][0] * s + ox - x, P[n][1] * s + oy - y); if (q < d) { d = q; best = n; } }
    return best;
  }
  /** The piece under a point: its portrait stands above the station. */
  function hitPiece(x, y, keys) {
    const z = pieceScale() * s;
    for (const p of scene.pieces) if (keys.includes(p.key) && Math.hypot(P[p.at][0] * s + ox - x, P[p.at][1] * s + oy - 25 * z - y) < Math.max(24, 21 * z)) return p.key;
    return null;
  }
  function look(n) { if (n === hover) return; hover = n; dirtyOver = true; ask(); api.onHover(n); }
  const canvasEvent = e => e.target === over || e.target === base;
  el.addEventListener("pointerdown", e => {
    if (!canvasEvent(e) || home) return;
    over.setPointerCapture(e.pointerId); down.set(e.pointerId, at(e)); if (down.size === 1) travel = 0; else travel = 99;
    if (down.size === 2) { const [a, b] = [...down.values()]; gap = Math.hypot(a[0] - b[0], a[1] - b[1]); }
  });
  el.addEventListener("pointermove", e => {
    if (home) return;
    const p = at(e), q = down.get(e.pointerId);
    if (!q) { if (!canvasEvent(e)) return look(0); el.classList.toggle("hit", !!api.onMove(...p)); if (e.pointerType === "mouse") look(hit(...p, ALL, Math.max(18, 17 * s))); return; }
    down.set(e.pointerId, p);
    if (down.size === 1) {
      travel += Math.hypot(p[0] - q[0], p[1] - q[1]);
      if (travel < 6) return;
      el.classList.add("drag"); look(0); fitted = false; glide = null; ox += p[0] - q[0]; oy += p[1] - q[1]; clamp(); redraw();
    } else if (down.size === 2) {
      const [a, b] = [...down.values()], g = Math.hypot(a[0] - b[0], a[1] - b[1]);
      fitted = false; if (gap > 0) zoom(g / gap, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); gap = g;
    }
  });
  const ALL = P.map((_, i) => i).slice(1);
  const up = e => {
    if (!down.delete(e.pointerId)) return;
    el.classList.remove("drag");
    if (e.type === "pointerup" && !down.size && travel < 6) api.onTap(...at(e), e.pointerType);
  };
  el.addEventListener("pointerup", up); el.addEventListener("pointercancel", up); el.addEventListener("pointerleave", () => look(0));
  el.addEventListener("wheel", e => { e.preventDefault(); if (home) return; fitted = false; look(0); zoom(Math.exp(-e.deltaY * (e.ctrlKey ? .01 : .0016)), ...at(e)); }, {passive: false});
  document.getElementById("zin").onclick = () => { fitted = false; zoom(1.4); };
  document.getElementById("zout").onclick = () => { fitted = false; zoom(1 / 1.4); };
  document.getElementById("zfit").onclick = () => fit(420);

  return Object.assign(api, {
    LINKS, ALL, hit, hitPiece, fit, focus, look,
    screen: n => [P[n][0] * s + ox, P[n][1] * s + oy],
    get riding() { return anim.size > 0; },
    /** The title screens show the city only. */
    stage(on) { if (on === home) return; home = on; W = 0; fitted = true; hover = 0; fx = []; anim.clear(); wake(); redraw(); requestAnimationFrame(() => { if (!W && el.clientWidth) { W = el.clientWidth; H = el.clientHeight; dpr = home ? 1 : Math.min(2, devicePixelRatio || 1); for (const c of [base, over]) { c.width = W * dpr; c.height = H * dpr; } fit(); } }); },
    clues(set) { suspects = set; dirtyOver = true; ask(); },
    effect(type, o) { if (calm && type !== "say") return; fx.push({type, t0: performance.now(), ms: {spot: 3000, siren: 5200, puff: 900, say: 3200}[type], ...o}); wake(); },
    /** via(key, from, to) names the ticket, so the right vehicle turns up. */
    show(next, via) {
      const old = {};
      for (const p of scene.pieces) old[p.key] = p.at;
      if (!calm) for (const p of next.pieces) {
        const from = old[p.key];
        if (!from || from === p.at) continue;
        const kind = via && via(p.key, from, p.at) || "t", w = way(from, p.at, kind);
        if (kind === "x") api.effect("puff", {at: from});
        anim.set(p.key, {way: w, kind, t0: performance.now(), ms: Math.min(950, 380 + w.len * 1.7)});
      }
      for (const k of anim.keys()) if (!next.pieces.some(p => p.key === k)) anim.delete(k);
      if (next.trail) fx = fx.filter(f => f.type !== "spot");
      scene = next; dirtyOver = true; wake();
    },
  });
})();
