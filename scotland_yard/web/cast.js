// The characters, as plain shapes in a 100 x 100 box. The same shapes are
// painted on the map and used as pictures in the panel and the lobby.
// Fill letters: C own colour, L light tint of it, D dark tint, others as given.
const Cast = (() => {
  const COAT = "M10 96C11 72 28 66 50 66S89 72 90 96Z", FACE = "M33 40C33 30 67 30 67 40V52C67 64 58 71 50 71S33 64 33 52Z";
  const SHAPES = {
    d: [["#1a2050", COAT], ["#2b3374", "M50 96L31 68L40 63L50 78L60 63L69 68Z"], ["L", "M44 66H56L50 79Z"], ["C", "M48 76H52L55 92L50 97L45 92Z"],
      ["L", FACE], ["D", "M38 56C42 52 47 53 50 55C53 53 58 52 62 56C58 60 53 60 50 58C47 60 42 60 38 56Z"], ["#141a40", "M40 44.500a2.600 2.600 0 1 0 5.200 0a2.600 2.600 0 1 0-5.200 0M54.800 44.500a2.600 2.600 0 1 0 5.200 0a2.600 2.600 0 1 0-5.200 0"],
      ["#141a40", "M29 35C27 8 73 8 71 35Z"], ["C", "M29.500 29H70.500L71 36H29Z"], ["#141a40", "M18 35.500C18 32.500 82 32.500 82 35.500C82 41 18 41 18 35.500Z"], ["#ffffff30", "M35 27C35 18 41 15.500 46 15C40 18 39 22 38.500 27Z"]],
    x: [["#05071a", "M6 98C6 70 24 62 50 62S94 70 94 98Z"], ["#10143a", "M33 38C33 30 67 30 67 38V56L50 68L33 56Z"],
      ["#ffe9a8", "M37 45.500L47 48.500C46 52 39 51.500 37 45.500ZM63 45.500L53 48.500C54 52 61 51.500 63 45.500Z"],
      ["#0a0d28", "M50 97L20 74L27 50L46 66ZM50 97L80 74L73 50L54 66Z"], ["#C", "M50 97L27 50L46 66Z"], ["#2a316e", "M27 50L46 66L50 97L43 70ZM73 50L54 66L50 97L57 70Z"],
      ["#070a22", "M31 33C31 12 39 9 46 14C50 17 52 16 56 13C64 9 69 14 69 33Z"], ["#ff4d7e", "M31 27.500C42 32 58 32 69 27.500V34H31Z"], ["#070a22", "M9 39C16 31 34 33 50 33S84 29 92 33C84 45 66 43 50 43S18 47 9 39Z"], ["#ffffff24", "M36 26C36 17 40 15 44 16C40 19 40 22 39 27Z"]],
    p: [["#141a44", COAT], ["#2a3270", "M31 69L50 81L69 69L66 65H34Z"], ["#cfd8ff", "M48.500 84a1.800 1.800 0 1 0 3 0a1.800 1.800 0 1 0-3 0M48.500 91a1.800 1.800 0 1 0 3 0a1.800 1.800 0 1 0-3 0"], ["L", FACE], ["#141a40", "M40 48a2.400 2.400 0 1 0 4.800 0a2.400 2.400 0 1 0-4.800 0M55.200 48a2.400 2.400 0 1 0 4.800 0a2.400 2.400 0 1 0-4.800 0"], ["D", "M44 60C47 62.500 53 62.500 56 60L55 62C52 64 48 64 45 62Z"],
      ["#1b2360", "M28 40C28 2 72 2 72 40Z"], ["#141a48", "M22 40C24 35 76 35 78 40C76 46 24 46 22 40Z"], ["#dfe6ff", "M50 16L52.600 22L59 22.600L54.200 26.800L55.700 33L50 29.700L44.300 33L45.800 26.800L41 22.600L47.400 22Z"], ["#dfe6ff", "M47 6H53V11H47Z"]],
    r: [["#1a2050", COAT], ["#2b3374", "M50 96L31 68L40 63L50 78L60 63L69 68Z"], ["C", "M43 80H57V88H43Z"], ["#8d9bd6", "M44 62H56V72H44Z"], ["#cdd6ff", "M30 38C30 34 34 32 38 32H62C66 32 70 34 70 38V58C70 63 66 65 62 65H38C34 65 30 63 30 58Z"], ["#10163c", "M35 41H65V53H35Z"], ["C", "M39 47a3.400 3.400 0 1 0 6.800 0a3.400 3.400 0 1 0-6.800 0M54.200 47a3.400 3.400 0 1 0 6.800 0a3.400 3.400 0 1 0-6.800 0"], ["#6b78b8", "M41 57.500H59V60H41Z"],
      ["#141a40", "M31 33C31 11 69 11 69 33Z"], ["C", "M31 28H69V34H31Z"], ["#141a40", "M20 34C20 31.500 80 31.500 80 34C80 39 20 39 20 34Z"], ["C", "M49 5H51V14H49ZM46.500 4a3.500 3.500 0 1 0 7 0a3.500 3.500 0 1 0-7 0"]],
  };
  const mix = (hex, to, f) => "#" + [1, 3, 5].map(i => Math.round(parseInt(hex.slice(i, i + 2), 16) * (1 - f) + to[(i - 1) / 2] * f).toString(16).padStart(2, "0")).join("");
  const fill = (f, col) => f === "C" ? col : f === "L" ? mix(col, [255, 246, 232], .72) : f === "D" ? mix(col, [20, 22, 60], .62) : f === "#C" ? "#171c4c" : f;
  const back = (type, col) => type === "x" ? ["#7a2b8f", "#1a1147"] : [mix(col, [255, 255, 255], .18), mix(col, [22, 26, 80], .5)];
  const cache = new Map();
  /** A round portrait as a canvas, px wide. */
  function sprite(type, col, px) {
    px = Math.ceil(px / 8) * 8; const key = type + col + px; let cv = cache.get(key);
    if (cv) return cv;
    if (cache.size > 90) cache.clear();
    cv = document.createElement("canvas"); cv.width = cv.height = px; const c = cv.getContext("2d"); c.scale(px / 100, px / 100);
    c.save(); c.beginPath(); c.arc(50, 50, 46, 0, 7); c.clip();
    const g = c.createRadialGradient(40, 24, 4, 50, 50, 56), [a, b] = back(type, col); g.addColorStop(0, a); g.addColorStop(1, b); c.fillStyle = g; c.fillRect(0, 0, 100, 100);
    for (const [f, d] of SHAPES[type]) { c.fillStyle = fill(f, col); c.fill(new Path2D(d)); }
    c.restore(); c.beginPath(); c.arc(50, 50, 46, 0, 7); c.lineWidth = 7; c.strokeStyle = type === "x" ? "#fff" : col; c.stroke();
    cache.set(key, cv); return cv;
  }
  const NS = "http://www.w3.org/2000/svg";
  function svg(tag, props, ...kids) { const e = document.createElementNS(NS, tag); for (const k in props) e.setAttribute(k, props[k]); e.append(...kids); return e; }
  let uid = 0;
  /** The same portrait for the page. bare = without the round frame. */
  function portrait(type, col, bare) {
    const id = "cg" + ++uid, [a, b] = back(type, col), parts = SHAPES[type].map(([f, d]) => svg("path", {fill: fill(f, col), d}));
    if (bare) return svg("svg", {viewBox: "0 0 100 100", class: "face bare", "aria-hidden": "true"}, ...parts);
    return svg("svg", {viewBox: "0 0 100 100", class: "face", "aria-hidden": "true"},
      svg("defs", {}, svg("radialGradient", {id, cx: ".4", cy: ".24", r: ".62"}, svg("stop", {offset: 0, "stop-color": a}), svg("stop", {offset: 1, "stop-color": b})), svg("clipPath", {id: id + "c"}, svg("circle", {cx: 50, cy: 50, r: 46}))),
      svg("circle", {cx: 50, cy: 50, r: 46, fill: `url(#${id})`}), svg("g", {"clip-path": `url(#${id}c)`}, ...parts), svg("circle", {cx: 50, cy: 50, r: 46, fill: "none", stroke: type === "x" ? "#fff" : col, "stroke-width": 6}));
  }
  // Ticket pictures, 24 x 24, one colour.
  const ICON = {
    t: "M7.500 6 9 3.500H15L16.500 6M4 17V12.500L6.500 7H17.500L20 12.500V17A1 1 0 0 1 19 18H18V19.500H15V18H9V19.500H6V18H5A1 1 0 0 1 4 17ZM7 12H17L15.800 9H8.200ZM6.500 14V16H9V14ZM15 14V16H17.500V14Z",
    b: "M6 3H18A1.500 1.500 0 0 1 19.500 4.500V18.500H18V20.500H15.500V18.500H8.500V20.500H6V18.500H4.500V4.500A1.500 1.500 0 0 1 6 3ZM6.500 5V8.500H17.500V5ZM6.500 11V14.500H17.500V11ZM6.500 16V17.300H8.500V16ZM15.500 16V17.300H17.500V16Z",
    u: "M8 3H16A3 3 0 0 1 19 6V15A2.500 2.500 0 0 1 16.500 17.500L18.500 20.500H16.200L14.500 18H9.500L7.800 20.500H5.500L7.500 17.500A2.500 2.500 0 0 1 5 15V6A3 3 0 0 1 8 3ZM7.500 6V11H16.500V6ZM7.500 13V15H10V13ZM14 13V15H16.500V13Z",
    x: "M3 11.500C6 10 9 10.200 12 10.200S18 9.500 21 10C19 12.500 16 12.700 12 12.700S5 13 3 11.500ZM7.200 9C7.200 4.500 9 3.500 10.800 4.700 11.800 5.300 12.600 5.200 13.700 4.500 15.500 3.500 16.800 5 16.800 9 14 9.900 10 9.900 7.200 9ZM8 14 11 15C10.500 16.600 8.500 16.500 8 14ZM16 14 13 15C13.500 16.600 15.500 16.500 16 14ZM7 17.500 12 21.500 17 17.500 16 21.500H8Z",
    eye: "M12 6C17 6 20.500 10 22 12 20.500 14 17 18 12 18S3.500 14 2 12C3.500 10 7 6 12 6ZM12 8.500A3.500 3.500 0 1 0 12 15.500 3.500 3.500 0 0 0 12 8.500Z",
  };
  const icon = k => svg("svg", {viewBox: "0 0 24 24", class: "ico", "aria-hidden": "true"}, svg("path", {d: ICON[k], "fill-rule": "evenodd"}));
  return {sprite, portrait, icon};
})();
