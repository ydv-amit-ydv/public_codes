// Online version only: the lock. This page is public, so it holds no key, no
// callsign and nothing short enough to guess. VAULT has one sealed slot per
// player; only the right callsign + 100-bit entry key opens it. Inside is the
// group secret, which names the meeting place on the relays and encrypts every
// message sent through them. make_keys.py fills the vault.
const Private = (() => {
  const VAULT = /*VAULT*/;
  const enc = new TextEncoder(), dec = new TextDecoder(), sub = crypto.subtle;
  const hex = b => [...new Uint8Array(b)].map(v => v.toString(16).padStart(2, "0")).join("");
  const unhex = s => Uint8Array.from(s.match(/../g) || [], v => parseInt(v, 16));
  const sha = async t => hex(await sub.digest("SHA-256", enc.encode(t)));
  const aes = raw => sub.importKey("raw", raw, "AES-GCM", false, ["encrypt", "decrypt"]);
  const cleanName = t => t.toUpperCase().replace(/[^A-Z0-9]/g, "");
  const cleanKey = t => t.toUpperCase().replace(/O/g, "0").replace(/[IL]/g, "1").replace(/[^A-Z0-9]/g, "");
  const api = {ready: false, max: VAULT.slots.length, name: "", pass: "", topic: ""};
  let key = null, roster = {};
  const mine = hex(crypto.getRandomValues(new Uint8Array(8))), seen = new Map();
  let count = 0;

  async function use(p) {
    key = await aes(unhex(p.group)); roster = p.roster;
    api.topic = "g" + (await sha("topic:" + p.group)).slice(0, 32);
    api.name = p.callsign; api.pass = p.pass; api.ready = true;
  }
  const put = (s, v) => { try { v ? s.setItem("sy-vault", v) : s.removeItem("sy-vault"); } catch {} };
  /** Callsign and entry key -> true if they open a slot. Slow on purpose. */
  api.unlock = async (callsign, entry, remember) => {
    const base = await sub.importKey("raw", enc.encode(cleanName(callsign) + "\n" + cleanKey(entry)), "PBKDF2", false, ["deriveBits"]);
    const bits = hex(await sub.deriveBits({name: "PBKDF2", hash: "SHA-256", salt: unhex(VAULT.salt), iterations: VAULT.iterations}, base, 256));
    const id = (await sha("id:" + bits)).slice(0, 16), slot = VAULT.slots.find(s => s[0] === id);
    if (!slot) return false;
    let text;
    try { text = dec.decode(await sub.decrypt({name: "AES-GCM", iv: unhex(slot[1])}, await aes(unhex(await sha("key:" + bits))), unhex(slot[2]))); } catch { return false; }
    await use(JSON.parse(text));
    put(sessionStorage, text); put(localStorage, remember ? text : null);
    return true;
  };
  api.restore = async () => {
    for (const s of [sessionStorage, localStorage]) try {
      const t = s.getItem("sy-vault"); if (!t) continue;
      const p = JSON.parse(t);
      // Keys that have been replaced stop working on remembered devices too.
      if (VAULT.group !== (await sha("check:" + p.group)).slice(0, 32)) { put(s, null); continue; }
      await use(p); return true;
    } catch {}
    return false;
  };
  api.lock = () => { put(sessionStorage, null); put(localStorage, null); };
  /** Which callsign does this pass belong to? */
  api.who = async pass => roster[await sha("pass:" + String(pass))] || "";

  // ---- relay messages: AES-GCM, tied to their topic, each accepted only once
  api.seal = async (topic, text) => {
    const iv = crypto.getRandomValues(new Uint8Array(12));
    const body = await sub.encrypt({name: "AES-GCM", iv, additionalData: enc.encode(topic)}, key, enc.encode(JSON.stringify([mine, ++count, text])));
    let s = ""; for (const b of iv) s += String.fromCharCode(b);
    for (const b of new Uint8Array(body)) s += String.fromCharCode(b);
    return btoa(s);
  };
  api.open = async (topic, data) => {
    const raw = Uint8Array.from(atob(data), c => c.charCodeAt(0));
    const [from, n, text] = JSON.parse(dec.decode(await sub.decrypt({name: "AES-GCM", iv: raw.subarray(0, 12), additionalData: enc.encode(topic)}, key, raw.subarray(12))));
    if (n <= (seen.get(from) || 0)) throw Error("replayed");
    seen.set(from, n);
    return text;
  };
  return api;
})();
