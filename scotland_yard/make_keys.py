#!/usr/bin/env python3
"""Make new secret callsigns and entry keys for the online version.

    pip install cryptography
    python make_keys.py --players 6
    python page.py            # then commit private_vault.json and online/index.html

The keys are printed once and stored nowhere. private_vault.json is safe to
publish: opening it means guessing a random 100-bit key. Old keys stop working
as soon as the new page is online.
"""
import argparse
import hashlib
import json
import secrets
from pathlib import Path

from cryptography.hazmat.primitives.ciphers.aead import AESGCM

VAULT = Path(__file__).parent / "private_vault.json"
ITERATIONS = 600_000
ALPHABET = "0123456789ABCDEFGHJKMNPQRSTVWXYZ"  # no I, L, O, U
FIRST = "AMBER ASHEN BRASS COBALT CRIMSON DUSTY EMBER FROSTED GILDED HOLLOW IVORY JADE LUNAR MARBLE MIDNIGHT ONYX PEWTER QUIET RUSTY SABLE SCARLET SILENT SILVER VELVET".split()
SECOND = "ANCHOR BADGER BISHOP CIPHER COMET FALCON FERRY HERON LANTERN MAGPIE MERLIN OTTER PIPER RAVEN ROOK SEXTANT SPARROW STAG THISTLE TIDE VIPER WALNUT WARDEN WREN".split()


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def make(players):
    rng = secrets.SystemRandom()
    names = [f"{a} {b}" for a, b in zip(rng.sample(FIRST, players), rng.sample(SECOND, players))]
    keys = ["-".join("".join(secrets.choice(ALPHABET) for _ in range(5)) for _ in range(4)) for _ in names]
    passes = [secrets.token_hex(16) for _ in names]
    group, salt = secrets.token_hex(32), secrets.token_hex(16)
    roster = {sha("pass:" + p): n for p, n in zip(passes, names)}
    slots = []
    for name, key, pass_ in zip(names, keys, passes):
        secret = f"{name.replace(' ', '')}\n{key.replace('-', '')}".encode()
        bits = hashlib.pbkdf2_hmac("sha256", secret, bytes.fromhex(salt), ITERATIONS).hex()
        iv = secrets.token_bytes(12)
        body = json.dumps({"callsign": name, "pass": pass_, "group": group, "roster": roster}).encode()
        slots.append([sha("id:" + bits)[:16], iv.hex(), AESGCM(bytes.fromhex(sha("key:" + bits))).encrypt(iv, body, None).hex()])
    rng.shuffle(slots)
    return {"salt": salt, "iterations": ITERATIONS, "group": sha("check:" + group)[:32], "slots": slots}, list(zip(names, keys))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--players", type=int, default=6, choices=range(2, 7))
    vault, people = make(ap.parse_args().players)
    VAULT.write_text(json.dumps(vault, indent=1) + "\n")
    for name, key in people:
        print(f"{name:<20} {key}")
