// London at night, drawn once into an off-screen picture. Everything here is
// decoration: seeded, so every player sees the same houses, and built in small
// slices after the first paint, so the page answers at once.
const City = (() => {
  const P = BOARD.pos, X0 = -260, Y0 = -220, X1 = 1910, Y1 = 1430, Q = 2;    // Q = world units per mask cell
  const FLOW = "M2000 590C1760 610 1600 625 1480 612S1330 575 1230 575S1060 545 1010 640S930 850 925 930S905 1035 850 1088S770 1186 690 1196S510 1200 476 1262S440 1400 440 1500", RIVER = new Path2D(FLOW);
  let seed = 7; const rnd = () => { seed = seed + 0x6D2B79F5 | 0; let t = Math.imul(seed ^ seed >>> 15, 1 | seed); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 2 ** 32; };
  const pick = a => a[rnd() * a.length | 0];
  // Green places: x, y, radius x, radius y.
  const PARKS = [[250, 560, 150, 95], [520, 95, 95, 60], [1130, 830, 90, 80], [1500, 860, 90, 110], [170, 960, 90, 80], [905, 380, 50, 45], [1370, 235, 75, 50], [640, 760, 60, 50]];
  const inPark = (x, y) => PARKS.some(([a, b, c, d]) => ((x - a) / c) ** 2 + ((y - b) / d) ** 2 < 1);
  const roads = [...BOARD.t.map(r => [r[0], r[1]]), ...BOARD.b.filter(r => r.length === 2)];

  function* paint(k) {
    const cv = document.createElement("canvas"); cv.width = (X1 - X0) * k; cv.height = (Y1 - Y0) * k;
    const c = cv.getContext("2d"); c.setTransform(k, 0, 0, k, -X0 * k, -Y0 * k); c.lineCap = c.lineJoin = "round";
    const street = new Path2D(); for (const [a, b] of roads) { street.moveTo(...P[a]); street.lineTo(...P[b]); }

    // What is taken already: red = streets and stations, blue = water.
    const mw = (X1 - X0) / Q, mh = (Y1 - Y0) / Q, m = document.createElement("canvas"); m.width = mw; m.height = mh;
    const mc = m.getContext("2d", {willReadFrequently: true}); mc.setTransform(1 / Q, 0, 0, 1 / Q, -X0 / Q, -Y0 / Q); mc.lineCap = "round"; mc.globalCompositeOperation = "lighter";
    mc.strokeStyle = "#00f"; mc.lineWidth = 88; mc.stroke(RIVER);
    mc.strokeStyle = "#f00"; mc.lineWidth = 13; mc.stroke(street); mc.fillStyle = "#f00";
    for (let n = 1; n < P.length; n++) { mc.beginPath(); mc.arc(...P[n], 18, 0, 7); mc.fill(); }
    const px = mc.getImageData(0, 0, mw, mh).data, taken = new Uint8Array(mw * mh);
    const water = (x, y) => { const i = ((y - Y0) / Q | 0) * mw + ((x - X0) / Q | 0); return px[i * 4 + 2] > 90; };
    for (let i = 0; i < taken.length; i++) taken[i] = px[i * 4] > 60 || px[i * 4 + 2] > 60 ? 1 : 0;
    /** Claims the cells of a turned rectangle, or reports that they are not free. */
    function claim(cx, cy, w, d, ux, uy) {
      const cells = [];
      for (let a = -w / 2; a <= w / 2 + .1; a += Q * .9) for (let b = -d / 2; b <= d / 2 + .1; b += Q * .9) {
        const x = (cx + a * ux - b * uy - X0) / Q | 0, y = (cy + a * uy + b * ux - Y0) / Q | 0;
        if (x < 0 || y < 0 || x >= mw || y >= mh) return false;
        const i = y * mw + x; if (taken[i]) return false; cells.push(i);
      }
      for (const i of cells) taken[i] = 1;
      return true;
    }
    for (const l of LANDMARKS) claimDisc(l[1], l[2], l[3]);
    function claimDisc(cx, cy, r) { for (let y = -r; y <= r; y += Q) for (let x = -r; x <= r; x += Q) if (x * x + y * y < r * r) taken[((cy + y - Y0) / Q | 0) * mw + ((cx + x - X0) / Q | 0)] = 1; }

    // Ground
    const g = c.createLinearGradient(0, Y0, 0, Y1); g.addColorStop(0, "#141b45"); g.addColorStop(1, "#0c1234");
    c.fillStyle = g; c.fillRect(X0, Y0, X1 - X0, Y1 - Y0);
    for (const [x, y, a, b] of PARKS) {
      c.save(); c.translate(x, y); c.scale(a, b); const r = c.createRadialGradient(0, 0, .55, 0, 0, 1.12);
      r.addColorStop(0, "#123f3a"); r.addColorStop(1, "#123f3a00"); c.fillStyle = r; c.fillRect(-1.2, -1.2, 2.4, 2.4); c.restore();
    }
    // Water, with a stone bank and the lights of the city on it
    c.strokeStyle = "#0a0f2c"; c.lineWidth = 92; c.stroke(RIVER);
    c.strokeStyle = "#4a5590"; c.lineWidth = 86; c.stroke(RIVER);
    for (let i = 0; i <= 16; i++) { const f = i / 16; c.strokeStyle = `rgb(${14 + 12 * f | 0},${36 + 42 * f | 0},${84 + 70 * f | 0})`; c.lineWidth = 80 - 72 * f; c.stroke(RIVER); }
    yield;
    c.lineWidth = 1.1;
    for (let i = 0; i < 9000; i++) {
      const x = X0 + rnd() * (X1 - X0), y = 480 + rnd() * (Y1 - 480), l = 3 + rnd() * 9;
      if (!water(x - 4, y) || !water(x + l + 4, y)) continue;
      c.strokeStyle = pick(["#8fc0ff40", "#8fc0ff28", "#ffd98a3c", "#06102c50", "#06102c50"]); c.beginPath(); c.moveTo(x, y); c.lineTo(x + l, y); c.stroke();
    }
    // Streets: dark asphalt in a pool of lamplight
    c.strokeStyle = "#0a0f2b"; c.lineWidth = 17; c.stroke(street);
    c.strokeStyle = "#262d63"; c.lineWidth = 13; c.stroke(street);
    yield;

    // Houses in rows along the streets
    const homes = [];
    const put = (cx, cy, w, d, ux, uy) => {
      if (inPark(cx, cy) || !claim(cx, cy, w, d, ux, uy)) return false;
      const a = [ux * w / 2, uy * w / 2], b = [-uy * d / 2, ux * d / 2];
      homes.push({y: cy, w, d, h: rnd() < .04 ? 13 + rnd() * 9 : 4 + rnd() * 5, q: [[cx - a[0] - b[0], cy - a[1] - b[1]], [cx + a[0] - b[0], cy + a[1] - b[1]], [cx + a[0] + b[0], cy + a[1] + b[1]], [cx - a[0] + b[0], cy - a[1] + b[1]]]});
      return true;
    };
    for (let row = 0; row < 4; row++) {
      for (const [p, q] of roads) {
        const [ax, ay] = P[p], [bx, by] = P[q], len = Math.hypot(bx - ax, by - ay), ux = (bx - ax) / len, uy = (by - ay) / len;
        for (const side of [-1, 1]) for (let t = -row * 6; t < len + row * 6;) {
          const w = 9 + rnd() * 13, d = 10 + rnd() * 8, o = side * (8.5 + row * 19.5 + d / 2);
          put(ax + ux * (t + w / 2) - uy * o, ay + uy * (t + w / 2) + ux * o, w, d, ux, uy) ? t += w + (rnd() < .15 ? 5 : 1.2) : t += 5;
        }
      }
      yield;
    }
    for (let y = Y0 + 10; y < Y1; y += 15) for (let x = X0 + 10; x < X1; x += 17) {      // back streets and suburbs
      const a = Math.sin(x / 390) * .5 + Math.cos(y / 310) * .4; if (rnd() < .9) put(x + rnd() * 5, y + rnd() * 4, 10 + rnd() * 6, 9 + rnd() * 4, Math.cos(a), Math.sin(a));
    }
    yield;
    const poly = q => { c.beginPath(); c.moveTo(...q[0]); c.lineTo(...q[1]); c.lineTo(...q[2]); c.lineTo(...q[3]); c.closePath(); };
    homes.sort((a, b) => a.y - b.y);
    c.fillStyle = "#04071c70"; c.beginPath();
    for (const {q, h} of homes) { const s = 2 + h * .45; c.moveTo(q[0][0] + s, q[0][1] + s * .6); for (const i of [1, 2, 3]) c.lineTo(q[i][0] + s, q[i][1] + s * .6); }
    c.fill();
    const ROOF = ["#2a3270", "#303a7c", "#262d66", "#363f85", "#3a3a80", "#2c3a78", "#433f86", "#2b4180"], LIT = ["#ffd98a", "#ffc56a", "#ffe9b8", "#ffd98a", "#9fd8ff"];
    let n = 0;
    for (const {q, w, d, h} of homes) {
      for (let i = 0; i < 4; i++) {
        const a = q[i], b = q[(i + 1) % 4], ex = b[0] - a[0], ey = b[1] - a[1];
        if (ex >= 0) continue;                       // only walls that face us
        c.fillStyle = ey > 0 ? "#171d4a" : "#1d2456"; poly([a, b, [b[0], b[1] - h], [a[0], a[1] - h]]); c.fill();
        const l = Math.hypot(ex, ey), cols = l / 3.4 | 0, floors = Math.max(1, h / 3.6 | 0);
        for (let f = 0; f < floors; f++) for (let j = 0; j < cols; j++) if (rnd() < .42) {
          const s = (j + .5) / cols; c.fillStyle = pick(LIT); c.globalAlpha = .55 + rnd() * .45;
          c.fillRect(a[0] + ex * s - .75, a[1] + ey * s - h + 1.2 + f * 3.4, 1.5, 1.8);
        }
        c.globalAlpha = 1;
      }
      const t = q.map(([x, y]) => [x, y - h]); c.fillStyle = pick(ROOF); poly(t); c.fill();
      c.strokeStyle = "#5a66b84d"; c.lineWidth = .6; c.stroke();
      const mid = (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
      if (h < 10 && rnd() < .72) {                   // a pitched roof: one side in the moonlight
        const e = w > d ? [mid(t[0], t[3]), mid(t[1], t[2])] : [mid(t[0], t[1]), mid(t[3], t[2])];
        c.fillStyle = "#8b9bf02b"; poly(w > d ? [t[0], t[1], e[1], e[0]] : [t[0], e[0], e[1], t[3]]); c.fill();
        c.fillStyle = "#11163c"; const s = mid(e[0], t[0]); c.fillRect(s[0], s[1] - 2, 1.8, 2.6);
      } else if (h >= 10) { c.fillStyle = "#ff6b6b"; c.beginPath(); c.arc(t[0][0] + 2, t[0][1] + 2, .9, 0, 7); c.fill(); }
      if (!(++n % 900)) yield;
    }
    // Trees wherever there is room left, thick in the parks
    const leaf = [[], [], []];
    for (let i = 0; i < 26000; i++) {
      const x = X0 + 6 + rnd() * (X1 - X0 - 12), y = Y0 + 6 + rnd() * (Y1 - Y0 - 12), park = inPark(x, y), r = park ? 2.6 + rnd() * 3 : 1.8 + rnd() * 1.6;
      if (!park && rnd() < .5 || !claim(x, y, r * 1.5, r * 1.5, 1, 0)) continue;
      pick(leaf).push([x, y, r]);
    }
    const dots = (list, dx, dy, f, col) => { c.fillStyle = col; c.beginPath(); for (const [x, y, r] of list) { c.moveTo(x + dx + r * f, y + dy); c.arc(x + dx, y + dy, r * f, 0, 7); } c.fill(); };
    dots(leaf.flat(), 1.6, 1.4, 1, "#04071c80");
    leaf.forEach((l, i) => { dots(l, 0, 0, 1, ["#17504a", "#1b5c4e", "#164557"][i]); dots(l, -.6, -.9, .6, ["#24776a", "#2b8670", "#226678"][i]); });
    yield;

    // Bridges: wherever a street crosses the water
    for (const [a, b] of roads) {
      const [ax, ay] = P[a], [bx, by] = P[b], len = Math.hypot(bx - ax, by - ay); let s = -1, e = 0;
      for (let t = 0; t < len; t += 3) if (water(ax + (bx - ax) * t / len, ay + (by - ay) * t / len)) { if (s < 0) s = t; e = t; }
      if (s < 0 || e - s < 40 || s < 2 && e > len - 6) continue;
      const at = (t, o = 0) => [ax + (bx - ax) * t / len - (by - ay) / len * o, ay + (by - ay) * t / len + (bx - ax) / len * o];
      const bar = (o, w, col, dx = 0) => { c.strokeStyle = col; c.lineWidth = w; c.beginPath(); const p = at(s - 8, o), q = at(e + 8, o); c.moveTo(p[0] + dx, p[1] + dx); c.lineTo(q[0] + dx, q[1] + dx); c.stroke(); };
      c.lineCap = "butt"; bar(0, 20, "#03061a90", 7); bar(0, 19, "#6a74b4"); bar(0, 15.5, "#2b3270"); c.lineCap = "round";
      for (const o of [-8.7, 8.7]) for (let t = s; t <= e; t += 11) { const p = at(t, o); c.fillStyle = "#ffe2a0"; c.beginPath(); c.arc(...p, 1.2, 0, 7); c.fill(); }
    }
    // Lamplight. "lighter" adds up like real light does.
    c.globalCompositeOperation = "lighter";
    c.strokeStyle = "#ff9d3c0d"; c.lineWidth = 34; c.stroke(street); c.strokeStyle = "#ffab4a1a"; c.lineWidth = 15; c.stroke(street);
    const glow = document.createElement("canvas"); glow.width = glow.height = 48; const gc = glow.getContext("2d"), gg = gc.createRadialGradient(24, 24, 0, 24, 24, 24);
    gg.addColorStop(0, "#ffd58a"); gg.addColorStop(.12, "#ffb54e90"); gg.addColorStop(.4, "#ff9a3c26"); gg.addColorStop(1, "#ff9a3c00"); gc.fillStyle = gg; gc.fillRect(0, 0, 48, 48);
    for (const [a, b] of roads) {
      const [ax, ay] = P[a], [bx, by] = P[b], len = Math.hypot(bx - ax, by - ay);
      for (let t = 24, j = 0; t < len - 18; t += 27, j++) { const o = j % 2 ? 6.5 : -6.5; c.drawImage(glow, ax + (bx - ax) * t / len - (by - ay) / len * o - 11, ay + (by - ay) * t / len + (bx - ax) / len * o - 11, 22, 22); }
    }
    for (const [x, y, r, col] of [[800, 520, 520, "#ff8a4a"], [1290, 420, 380, "#a04cff"], [330, 300, 380, "#3c7bff"], [700, 1000, 420, "#ff4d8f"], [1420, 1010, 400, "#2ad0c0"]]) {
      const r1 = c.createRadialGradient(x, y, 0, x, y, r); r1.addColorStop(0, col + "26"); r1.addColorStop(1, col + "00"); c.fillStyle = r1; c.fillRect(x - r, y - r, 2 * r, 2 * r);
    }
    c.globalCompositeOperation = "source-over";
    yield;
    for (const [kind, x, y, , s] of LANDMARKS) { c.save(); c.translate(x, y); c.scale(s, s); SIGHTS[kind](c); c.restore(); yield; }
    // The edges sink into the dark
    for (const [x, y, w, h, gx, gy] of [[X0, Y0, 230, Y1 - Y0, 1, 0], [X1, Y0, -230, Y1 - Y0, 1, 0], [X0, Y0, X1 - X0, 200, 0, 1], [X0, Y1, X1 - X0, -200, 0, 1]]) {
      const e = c.createLinearGradient(x, y, x + w * gx, y + h * gy); e.addColorStop(0, "#090d26"); e.addColorStop(1, "#090d2600"); c.fillStyle = e; c.fillRect(x, y, w, h);
    }
    return cv;
  }

  /** The board itself: only ground, parks, river and a few landmarks, so that lines and stations stand out. */
  function board(k) {
    const cv = document.createElement("canvas"); cv.width = (X1 - X0) * k; cv.height = (Y1 - Y0) * k;
    const c = cv.getContext("2d"); c.setTransform(k, 0, 0, k, -X0 * k, -Y0 * k); c.lineCap = c.lineJoin = "round";
    c.fillStyle = "#10173a"; c.fillRect(X0, Y0, X1 - X0, Y1 - Y0);
    for (const [x, y, a, b] of PARKS) { c.fillStyle = "#14332f"; c.beginPath(); c.ellipse(x, y, a * .95, b * .95, 0, 0, 7); c.fill(); }
    c.strokeStyle = "#1a3263"; c.lineWidth = 84; c.stroke(RIVER); c.strokeStyle = "#1d3b75"; c.lineWidth = 60; c.stroke(RIVER);
    c.globalAlpha = .5; for (const [kind, x, y, , z] of LANDMARKS) { c.save(); c.translate(x, y); c.scale(z, z); SIGHTS[kind](c); c.restore(); }
    return cv;
  }

  // Landmarks: kind, x, y of the foot, room to keep free, size.
  const LANDMARKS = [["hall", 128, 398, 34, 1], ["palace", 345, 700, 46, 1.05], ["dome", 1045, 520, 36, 1.05], ["clock", 806, 862, 26, 1.05], ["wheel", 1012, 975, 38, 1.08], ["spire", 1222, 792, 26, 1.05], ["power", 990, 1180, 40, 1],
    ["tower", 1400, 566, 0, .8], ["tower", 1430, 570, 0, .8], ["tower", 1386, 626, 0, .8], ["tower", 1416, 630, 0, .8]];
  const box = (c, x, y, w, h, col) => { c.fillStyle = col; c.fillRect(x, y, w, h); };
  const shape = (c, col, d) => { c.fillStyle = col; c.fill(new Path2D(d)); };
  const line = (c, col, w, d) => { c.strokeStyle = col; c.lineWidth = w; c.stroke(new Path2D(d)); };
  const panes = (c, x, y, w, h, dx, dy, pw, ph, odds) => { for (let j = 0; j < h; j += dy) for (let i = 0; i < w; i += dx) if (rnd() < odds) box(c, x + i, y + j, pw, ph, rnd() < .8 ? "#ffd98a" : "#ffedc4"); };
  const halo = (c, x, y, r, col) => { const g = c.createRadialGradient(x, y, 0, x, y, r); g.addColorStop(0, col); g.addColorStop(1, col.slice(0, 7) + "00"); c.globalCompositeOperation = "lighter"; c.fillStyle = g; c.fillRect(x - r, y - r, 2 * r, 2 * r); c.globalCompositeOperation = "source-over"; };
  const ground = (c, w, d) => { c.fillStyle = "#04071c80"; c.beginPath(); c.ellipse(5, 1, w, d, 0, 0, 7); c.fill(); };
  const SIGHTS = {
    clock(c) {
      ground(c, 26, 9); halo(c, 0, -45, 42, "#ffb95a70");
      box(c, -28, -16, 20, 18, "#8a6a3e"); shape(c, "#5c4a55", "M-30 -16L-18 -24L-6 -16Z"); panes(c, -26, -12, 17, 12, 3.6, 5, 1.7, 3, .8);
      box(c, -8, -44, 16, 46, "#b98d4b"); box(c, 3, -44, 5, 46, "#8f6a3a");
      for (const x of [-5, -1.6, 1.8]) box(c, x, -40, 1.1, 38, "#6e5130");
      box(c, -10, -62, 20, 19, "#cfa055"); box(c, 5, -62, 5, 19, "#a37a40");
      c.fillStyle = "#fff6d8"; c.beginPath(); c.arc(-1, -52.5, 6.6, 0, 7); c.fill(); line(c, "#3b2c1c", 1.2, "M-1 -52.5V-57M-1 -52.5L2.4 -50.8"); c.strokeStyle = "#5c4527"; c.lineWidth = 1; c.beginPath(); c.arc(-1, -52.5, 6.6, 0, 7); c.stroke();
      shape(c, "#39507e", "M-11 -62L-5 -74H5L11 -62Z"); box(c, -4, -79, 8, 5, "#ffd98a"); shape(c, "#4a639a", "M-5 -79L0 -94L5 -79Z"); line(c, "#ffd98a", 1, "M0 -94V-99");
    },
    dome(c) {
      ground(c, 36, 11); halo(c, 0, -30, 50, "#ffd08a50");
      box(c, -30, -20, 60, 22, "#a9a7c9"); box(c, 14, -20, 16, 22, "#8381aa"); panes(c, -27, -15, 54, 12, 6, 8, 2.2, 5, .85);
      for (const x of [-29, 21]) { box(c, x, -34, 8, 15, "#bdbbdc"); shape(c, "#5f79b0", `M${x} -34L${x + 4} -43L${x + 8} -34Z`); }
      box(c, -15, -34, 30, 15, "#c4c2e2"); for (let x = -13; x < 14; x += 4.4) box(c, x, -33, 1.8, 12, "#6f6d9b");
      shape(c, "#6d8cc9", "M-17 -34C-17 -60 17 -60 17 -34Z"); shape(c, "#8fb0ec", "M-14 -35C-14 -53 -4 -55 -2 -54C-9 -50 -9 -40 -9 -35Z");
      box(c, -3, -60, 6, 7, "#e9e7ff"); line(c, "#ffd98a", 1.4, "M0 -60V-69M-3 -65.500H3");
    },
    palace(c) {
      ground(c, 48, 9); halo(c, 0, -10, 56, "#ffc06a48");
      box(c, -44, -24, 88, 26, "#b7a487"); box(c, -44, -27, 88, 3.5, "#d8c6a4"); panes(c, -41, -21, 82, 18, 5.4, 6.6, 2.4, 4, .82);
      box(c, -11, -31, 22, 33, "#cbb794"); shape(c, "#e2d0ad", "M-13 -31L0 -39L13 -31Z"); for (const x of [-9, -4, 2, 7]) box(c, x, -29, 2, 30, "#efdfbf"); box(c, -2, -9, 4, 11, "#ffe9b0");
      line(c, "#dfe6ff", 1, "M0 -39V-56"); shape(c, "#ff4d7e", "M0 -56H13L10 -52L13 -48H0Z");
      box(c, -34, 7, 68, 2, "#33406f"); for (let x = -34; x <= 34; x += 8.5) { c.fillStyle = "#ffe2a0"; c.beginPath(); c.arc(x, 6, 1.4, 0, 7); c.fill(); }
    },
    hall(c) {
      ground(c, 32, 13); halo(c, 0, -10, 42, "#ff9a5a50");
      shape(c, "#8e4a48", "M-29 -14V-2C-29 10 29 10 29 -2V-14Z"); for (let i = 0; i < 13; i++) { const a = Math.PI * (i + .5) / 13, x = -29 * Math.cos(a), y = -12 + 9 * Math.sin(a); box(c, x - 1.2, y, 2.6, 7, "#ffd98a"); }
      c.fillStyle = "#c98a6a"; c.beginPath(); c.ellipse(0, -14, 29, 9, 0, 0, 7); c.fill(); shape(c, "#5a6fb8", "M-26 -15C-22 -34 22 -34 26 -15C18 -8 -18 -8 -26 -15Z"); line(c, "#9fb4f2", .9, "M0 -29V-9.500M-13 -26Q-15 -17 -13 -10.500M13 -26Q15 -17 13 -10.500");
    },
    wheel(c) {
      ground(c, 30, 8); halo(c, 0, -42, 62, "#5ad8ff48"); line(c, "#9fb6ea", 2.4, "M-17 2L0 -42L17 2");
      c.lineWidth = .7; c.strokeStyle = "#bfe8ff90"; c.beginPath(); for (let i = 0; i < 24; i++) { const a = i * Math.PI / 12; c.moveTo(0, -42); c.lineTo(36 * Math.cos(a), -42 + 36 * Math.sin(a)); } c.stroke();
      c.strokeStyle = "#7fe3ff"; c.lineWidth = 2.6; c.beginPath(); c.arc(0, -42, 36, 0, 7); c.stroke(); c.strokeStyle = "#e6fbff"; c.lineWidth = .9; c.beginPath(); c.arc(0, -42, 33, 0, 7); c.stroke();
      for (let i = 0; i < 16; i++) { const a = i * Math.PI / 8; c.fillStyle = i % 2 ? "#ff7fb0" : "#ffe9b0"; c.beginPath(); c.arc(39 * Math.cos(a), -42 + 39 * Math.sin(a), 2.5, 0, 7); c.fill(); }
      c.fillStyle = "#fff"; c.beginPath(); c.arc(0, -42, 3, 0, 7); c.fill(); box(c, -20, 1, 40, 4, "#46548f");
    },
    spire(c) {
      ground(c, 20, 7); halo(c, 0, -50, 46, "#7fd0ff3c");
      shape(c, "#5d86cf", "M-16 2L-2 -88L3 2Z"); shape(c, "#38579c", "M3 2L-2 -88L2 -84L16 2Z"); shape(c, "#a9d4ff60", "M-16 2L-2 -88L-6 2Z");
      for (let y = -4; y > -74; y -= 5) { const w = 16 * (1 + y / 90); for (let x = -w + 1.5; x < w - 1; x += 3.4) if (rnd() < .5) box(c, x, y, 1.7, 1.9, "#ffe2a0"); }
      c.fillStyle = "#ff5d73"; c.beginPath(); c.arc(-2, -89, 1.7, 0, 7); c.fill();
    },
    power(c) {
      ground(c, 42, 10); halo(c, 0, -20, 52, "#ff8a4a40");
      for (const x of [-34, 24]) { box(c, x, -46, 9, 30, "#e5dccb"); box(c, x + 6, -46, 3, 30, "#b3a999"); box(c, x - .6, -48, 10.200, 3, "#ff8a6a"); }
      box(c, -38, -26, 76, 28, "#7d4148"); box(c, -38, -26, 76, 3, "#a5595a"); panes(c, -34, -19, 70, 16, 5, 7.500, 1.8, 5, .6);
      for (const x of [-38, 28]) { box(c, x, -40, 10, 42, "#93505a"); box(c, x + 7, -40, 3, 42, "#6b363f"); }
      for (const x of [-35, 27]) for (let i = 0; i < 4; i++) { c.fillStyle = "#cfd6ff" + ["30", "24", "1a", "10"][i]; c.beginPath(); c.arc(x + 3 + i * 7, -54 - i * 8, 5 + i * 3, 0, 7); c.fill(); }
    },
    tower(c) {
      halo(c, 0, -16, 24, "#9fc4ff50"); box(c, -7, -30, 14, 33, "#a8b0d6"); box(c, 3, -30, 4, 33, "#7c85b3"); panes(c, -4.500, -26, 8, 22, 4, 7, 1.8, 4, .95);
      shape(c, "#4c6bb5", "M-8 -30L0 -46L8 -30Z"); for (const x of [-7, 7]) shape(c, "#5d7dca", `M${x - 2.500} -29L${x} -38L${x + 2.500} -29Z`); c.fillStyle = "#ffd98a"; c.beginPath(); c.arc(0, -47, 1.3, 0, 7); c.fill();
    },
  };
  /** Build it bit by bit, then hand over the picture. */
  function build(k, done) {
    const job = paint(k), step = () => {
      const end = performance.now() + 12; let r;
      do r = job.next(); while (!r.done && performance.now() < end);
      r.done ? done(r.value) : setTimeout(step);
    };
    step();
  }
  return {build, board, X0, Y0, X1, Y1, FLOW};
})();
