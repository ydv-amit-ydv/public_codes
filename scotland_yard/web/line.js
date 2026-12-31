// Online version only: the private line of one lobby. The lobby's name is all it
// takes to enter, and it never travels: it is turned, slowly, into the meeting
// place on the public relays and the key that encrypts everything sent there.
const Line = (() => {
  const enc = new TextEncoder(), dec = new TextDecoder(), sub = crypto.subtle;
  const hex = b => [...new Uint8Array(b)].map(v => v.toString(16).padStart(2, "0")).join("");
  const mine = hex(crypto.getRandomValues(new Uint8Array(8))), seen = new Map(), known = new Map();
  let count = 0;
  const api = {
    /** "  Friday  Night " and "friday night" are the same lobby. */
    same: t => String(t || "").normalize("NFKC").toLowerCase().trim().replace(/\s+/g, " "),
    /** Lobby name -> {topic, seal, open}. */
    to(name) {
      const id = api.same(name);
      if (!known.has(id)) known.set(id, make(id));
      return known.get(id);
    },
  };
  async function make(id) {
    const base = await sub.importKey("raw", enc.encode(id), "PBKDF2", false, ["deriveBits"]);
    const bits = new Uint8Array(await sub.deriveBits({name: "PBKDF2", hash: "SHA-512", salt: enc.encode("ydv-scotland-yard/v2"), iterations: 200000}, base, 512));
    const key = await sub.importKey("raw", bits.slice(0, 32), "AES-GCM", false, ["encrypt", "decrypt"]);
    return {
      topic: "g" + hex(bits.slice(32, 48)),
      // tied to their topic, and each message is accepted only once
      async seal(topic, text) {
        const iv = crypto.getRandomValues(new Uint8Array(12));
        const body = await sub.encrypt({name: "AES-GCM", iv, additionalData: enc.encode(topic)}, key, enc.encode(JSON.stringify([mine, ++count, text])));
        let s = ""; for (const b of iv) s += String.fromCharCode(b);
        for (const b of new Uint8Array(body)) s += String.fromCharCode(b);
        return btoa(s);
      },
      async open(topic, data) {
        const raw = Uint8Array.from(atob(data), c => c.charCodeAt(0));
        const [from, n, text] = JSON.parse(dec.decode(await sub.decrypt({name: "AES-GCM", iv: raw.subarray(0, 12), additionalData: enc.encode(topic)}, key, raw.subarray(12))));
        if (n <= (seen.get(from) || 0)) throw Error("replayed");
        seen.set(from, n);
        return text;
      },
    };
  }
  return api;
})();
