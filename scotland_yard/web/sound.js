// Small sounds, made on the spot: nothing to download.
const Sound = (() => {
  let ac = null, out, on = true, noise;
  function ready() {
    if (!on) return false;
    if (!ac) {
      const A = window.AudioContext || window.webkitAudioContext; if (!A) return false;
      ac = new A(); out = ac.createGain(); out.gain.value = .32; const c = ac.createDynamicsCompressor(); out.connect(c); c.connect(ac.destination);
      noise = ac.createBuffer(1, ac.sampleRate, ac.sampleRate); const d = noise.getChannelData(0); for (let i = 0; i < d.length; i++) d[i] = Math.random() * 2 - 1;
    }
    if (ac.state === "suspended") ac.resume();
    return ac.state !== "closed";
  }
  function tone(f, at, len, vol = .3, type = "sine", to = f) {
    const o = ac.createOscillator(), g = ac.createGain(), t = ac.currentTime + at; o.type = type; o.frequency.setValueAtTime(f, t); o.frequency.exponentialRampToValueAtTime(to, t + len);
    g.gain.setValueAtTime(0, t); g.gain.linearRampToValueAtTime(vol, t + .012); g.gain.exponentialRampToValueAtTime(.0008, t + len); o.connect(g); g.connect(out); o.start(t); o.stop(t + len + .02);
  }
  function hiss(at, len, vol, f, to = f, q = 1) {
    const s = ac.createBufferSource(), b = ac.createBiquadFilter(), g = ac.createGain(), t = ac.currentTime + at; s.buffer = noise; s.loop = true; b.type = "bandpass"; b.Q.value = q;
    b.frequency.setValueAtTime(f, t); b.frequency.exponentialRampToValueAtTime(to, t + len); g.gain.setValueAtTime(0, t); g.gain.linearRampToValueAtTime(vol, t + len * .25); g.gain.exponentialRampToValueAtTime(.0008, t + len); s.connect(b); b.connect(g); g.connect(out); s.start(t); s.stop(t + len);
  }
  const PLAY = {
    tap() { hiss(0, .04, .5, 3200, 1800, 2); tone(190, 0, .06, .3, "triangle", 90); },
    t() { hiss(0, .55, .3, 500, 1100); tone(92, 0, .5, .2, "sawtooth", 150); },
    b() { hiss(0, .7, .35, 300, 700); tone(64, 0, .65, .26, "sawtooth", 98); },
    u() { hiss(0, .8, .45, 260, 1500, .7); for (let i = 0; i < 4; i++) hiss(.12 + i * .15, .05, .5, 900, 700, 3); },
    x() { hiss(0, .8, .4, 1800, 240, .8); tone(330, 0, .7, .14, "sine", 110); },
    turn() { tone(660, 0, .35, .22); tone(880, .11, .5, .22); },
    seen() { tone(82, 0, 1.6, .5, "triangle"); tone(311, .05, 1.5, .16, "sawtooth"); tone(370, .05, 1.5, .13, "sawtooth"); hiss(0, 1.1, .3, 200, 2600); },
    caught() { for (let i = 0; i < 6; i++) tone(i % 2 ? 620 : 830, i * .28, .27, .16, "square"); [392, 523, 659, 784].forEach((f, i) => tone(f, 1.750 + i * .11, .8, .22, "triangle")); },
    away() { [440, 415, 392, 330].forEach((f, i) => tone(f, i * .22, .6, .22, "triangle")); tone(110, .9, 1.6, .3, "sine", 55); },
    say() { tone(520, 0, .12, .2, "sine", 880); },
  };
  return {play(k) { try { if (ready()) PLAY[k](); } catch {} }, get on() { return on; }, set on(v) { on = v; if (!v && ac) ac.suspend(); }};
})();
