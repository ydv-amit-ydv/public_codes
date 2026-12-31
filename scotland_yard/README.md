# Scotland Yard online

One player is Mr. X and moves in secret. The others are detectives and hunt them
across London. Up to 6 people play in the browser, on computers or phones; a small
Python Flask server runs the game.

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git
cd public_codes/scotland_yard && bash start.sh      # Windows: start.bat
```

It opens <http://127.0.0.1:5050> and prints a second address to give to players on
the same network. By hand: `pip install -r requirements.txt && python server.py`.

## Playing

1. Enter your name, pick a colour and create a game. Others join with the four-letter
   code, the invite link, or the list of open games on the first page.
2. The host chooses who is Mr. X, or leaves it to chance, and starts.
3. Tap a ringed station to move, or use the buttons in the side panel. The ring colour
   is the ticket it costs.

The server deals the start stations and tickets, checks every move, and keeps
Mr. X's travel log. Mr. X is shown only after moves 3, 8, 13, 18 and 24. Until then the
station is never sent to the other browsers, so there is nothing to find by peeking.
At the end everybody sees the whole route.

| | |
|---|---|
| Detectives | 11 taxi, 8 bus, 4 underground tickets each |
| Mr. X | unlimited normal tickets, 5 black tickets (any transport and the ferry), 2 double moves (3 against five detectives) |
| Police | fill up to four pursuers, need no tickets, any detective may move them |
| One detective | runs two pieces with a shared 22 / 16 / 8 tickets, plus two police |
| Mr. X wins | after 22 rounds, or when no detective can move |
| Detectives win | by landing on Mr. X, or leaving Mr. X no free station |

If somebody loses their connection the page reconnects and gives them their seat back.
Meanwhile the other detectives can move that player's piece. Games live in memory, so
stopping the server ends them.

## Private online version, no server needed

`online/index.html` is the whole game in one file for any static https host. It opens only
with a secret callsign and its entry key.

- One callsign per player, six in all. Callsigns replace names, and each can sit at the
  table once.
- The page is public but contains no callsign and no key, only six sealed slots
  (AES-GCM, opened with PBKDF2 from a random 100-bit key).
- Messages travel through free public MQTT relays, as in
  [Bumblebloom and The Last Garden](https://github.com/ydv-amit-ydv/games). They are
  encrypted, so the relays and anybody listening see only noise.
- Mr. X's station stays in Mr. X's browser, hidden even from the host's tab, until it
  surfaces. At the end the route is revealed and checked against the log.

New keys, for example when one got out, or for fewer players:

```bash
pip install cryptography
python make_keys.py --players 6     # prints the keys once; do not commit them
python page.py                      # then publish online/index.html
```

**Long games.** The player who creates the game runs it in their own tab. It is saved in that
browser after every move, so a reload, a crash or a closed tab only pauses the game until
the page is opened again. Players keep trying to get back for as long as it takes, lost
messages are asked for again, and the screen is kept on during play. Mr. X has to stay on
one device, because only that browser knows the route.

## Speed

Measured on a 4-core Linux machine, server and players on the same machine:

| | |
|---|---|
| Page | one request, about 16 KB, map visible in under 50 ms |
| A move reaching every player | 0.2 to 0.3 ms median, under 1 ms for 99 % |
| Load tested | 300 games with 1200 players at once, about 11 % of one core |

Over a real network, add its delay. Your own move is drawn immediately, before the
server answers. Check it yourself with `python tests/bench.py` against a running server.

Where that comes from: one WebSocket per player, board tables prepared at start, each
update encoded once and shared, and a map that is only repainted when something changes.

Run one server process. The games are in its memory, so several workers would not see
each other's tables.

## Files

- `engine.py`: the rules, with no networking
- `rooms.py`: lobby, seats, and who gets sent what
- `server.py`: Flask and the WebSocket
- `board.py`, `data/`: the 199 stations and their links
- `web/`: the page (`private.js`, `relay.js`, `table.js`, `online.js` are for the online version only)
- `make_keys.py`, `private_vault.json`: callsigns and keys, sealed
- `page.py`: folds `web/` into one file; writes `online/index.html`
- `tests/`: `python -m pytest tests` (needs pytest) and the speed check

Station positions and links come from
[AlexElvers/scotland-yard-data](https://github.com/AlexElvers/scotland-yard-data).
The map is drawn from that data; no artwork from the board game is used. This is an
unofficial fan project, not connected with Ravensburger.
