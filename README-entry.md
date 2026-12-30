# Beat the slime mould — entry

`entry.py` designs a railway from population alone. Run it the way the kit's scorer does:

    python entry.py city.json network.json

## Practice score: 76.8 (average over the 5 practice cities, real railway = 100, lowest wins)

| city | score | track | real | people near | detour | cut off |
|---|---|---|---|---|---|---|
| Berlin | 49.8 | 460 km | 922 | 0.751 | 1.222 | 0.000 |
| Madrid | 74.0 | 526 km | 710 | 0.751 | 1.266 | 0.008 |
| Seoul | 56.9 | 627 km | 1101 | 0.750 | 1.273 | 0.005 |
| Vienna | 78.0 | 475 km | 609 | 0.750 | 1.199 | 0.012 |
| Warsaw | 125.2 | 527 km | 421 | 0.751 | 1.233 | 0.006 |

It also beats the real railway on a city the kit did not ship with: Munich, 514.8 km
against 621.5 km, score 82.8, all three tests passed.

## How it works, in two sentences

It grows a minimum spanning tree over the 50 population peaks, then makes the core
almost bridge-free (a few bridges are allowed, because the real railway has them too)
and closes the longest detours, before hanging spurs off that core into the densest
unserved population cells. Each spur stops 1 km short of its target cell, since a cell
is served once the track comes within 1 km of it, and spurs may chain off earlier spurs
so they do not all reach back to the core.

## The change that saved the most track

Stopping each spur 1 km short of the cell it serves. A cell only needs the track within
1 km, so the last kilometre of every spur is track nobody needs: that alone took the
average score from 82.6 to 76.8 and cut about 20 km from every city.

## Where I think it will fail

Cities where the real railway covers a large share of the population with very little
track — Warsaw is already the worst of the practice cities at 125.2, and a city with a
tight central core and dense suburbs at the rim is the case the spur budget runs out on.
A city whose real railway has a much higher `people near` than 0.75 would also beat the
coverage threshold, since the entry stops adding spurs there.

## Reproduce

    pip install -r requirements.txt        (numpy 2.2.6, scipy 1.15.3, networkx 3.4.2, pillow 11.3.0)
    python score.py --run entry.py

Deterministic: no random numbers, no clock, no files — the same city gives byte-identical
output every run. Longest practice city takes about 25 s on one core.

## Where this came from

The kit is https://github.com/LordSecretive/beat-the-slime-mould (model in `blob.py`
after Tero et al., *Science* 327, 2010; people from WorldPop 2020, CC BY 4.0; railways
© OpenStreetMap contributors, ODbL). This repository holds only my entry and this note.
