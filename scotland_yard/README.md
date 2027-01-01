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
3. Tap a glowing station to move, or use the buttons in the side panel. The ring colour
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
Meanwhile the other detectives can move that player's piece. A table closes when every
player has left, or after 3 hours in which nobody did anything. Games live in memory, so
stopping the server ends them.

On your turn the map steps back and only the ways you can go light up. Point at (or tap) a station to see its lines, press the eye to light up every
station where Mr. X can be going by the travel log, and use the note to switch the sounds
off. With several people in a game, the smiley opens a few quick reactions. When the game is over, "Replay the
chase" runs through every move, and the slider jumps to any of them.

## Against the computer

**Play against the computer** on the first page: choose detective or Mr. X, one to five
detectives, and easy, normal or hard. It runs in your own browser, in both versions, and
is still there after a reload. In the online version the host can also add bots to a lobby,
so friends and bots play together.

Detective bots see only what a person would: they work out where Mr. X can be from the
travel log. Bots against bots with four detectives, Mr. X gets away in about 3 of 10 games
on easy, 8 on normal and 6 on hard (`tests/bots.test.js`).

## Online version, no server needed

`online/index.html` is the whole game in one file for any static https host. It is live at
<https://ydv-amit-ydv.github.io/games/scotland-yard/>.

- One player types a lobby name and creates the lobby. The others type the same lobby name
  and their own name, and enter. The invite link fills in the lobby name.
- Anybody who knows or guesses the lobby name can enter until the game starts, and watch
  after that. Pick an unusual name if you want to be alone.
- Messages travel through free public MQTT relays, as in
  [Bumblebloom and The Last Garden](https://github.com/ydv-amit-ydv/games). They are
  encrypted with a key made from the lobby name.
- Mr. X's station stays in Mr. X's browser, hidden even from the host's tab, until it
  surfaces. At the end the route is revealed and checked against the log.

After changing anything in `web/`, refresh it with `python page.py`.

**How long a lobby lives.** Until every player has pressed Leave, or nobody has done
anything for 3 hours. Bots do not count. Reloading, sleeping or losing the connection is
not leaving, and players keep trying to get back.

One player's tab runs the lobby. If that player leaves, the next player's tab takes over
at once; if the tab just disappears, that takes about 25 seconds, and its player can
come back later. This works as long as at least one other player was connected. Lost
messages are asked for again, and the screen is kept on during play. Mr. X has to stay
in one browser, because only that one knows the route; if Mr. X leaves, the detectives win.

## Speed

Measured on a 4-core Linux machine, server and players on the same machine:

| | |
|---|---|
| Page | one request, about 60 KB with artwork, sounds and typeface; first picture after about 0.1 s, the city fades in right after |
| A move reaching every player | 0.2 to 0.3 ms median, under 1 ms for 99 % |
| Load tested | 300 games with 1200 players at once, about 11 % of one core |

Over a real network, add its delay. Your own move is drawn immediately, before the
server answers. Check it yourself with `python tests/bench.py` against a running server.

Where that comes from: one WebSocket per player, board tables prepared at start, each
update encoded once and shared, and streets that are
only repainted when the view changes. Traffic and water take well under 1 ms of script per
frame and stop 40 seconds after the last touch.

Run one server process. The games are in its memory, so several workers would not see
each other's tables.

## Files

- `engine.py`: the rules, with no networking
- `rooms.py`: lobby, seats, and who gets sent what
- `server.py`: Flask and the WebSocket
- `board.py`, `data/`: the 199 stations and their links
- `web/`: the page (`city.js`: London at night, `map.js`: lines, pieces and effects, `cast.js`: characters and
  tickets, `sound.js`: sounds, `bots.js`: the computer players; `line.js`, `relay.js`: the online version only)
- `page.py`: folds `web/` into one file; writes `online/index.html`
- `tests/`: `python -m pytest tests` (needs pytest) and the speed check

Station positions and links come from
[AlexElvers/scotland-yard-data](https://github.com/AlexElvers/scotland-yard-data).
The map is drawn from that data; no artwork from the board game is used. The city, the characters
and the sounds are all made in code. The headings use a renamed subset of Hammersmith One by Sorkin Type Co
(SIL Open Font License 1.1). This is an
unofficial fan project, not connected with Ravensburger.
