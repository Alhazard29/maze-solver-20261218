# maze-solver-20261218

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Alhazard29/maze-solver-20261218/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Alhazard29/maze-solver-20261218/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Fastest Python 3.13 maze shortest-path solver: bidirectional level BFS with an adaptive frontier and a gated bitset switch for mostly-open mazes. Entry for the make.fun competition `u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447`.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single `<id>.in` file from `/input` (or
`$MAKEFUN_INPUT_DIR` when set) and writes `/output/<id>.out` (or
`$MAKEFUN_OUTPUT_DIR/<id>.out`), one integer answer per maze: the
fewest 4-directional moves from `S` to `E`, or `-1` if unreachable.
Python 3.13 standard library only; stdin is not read.

## Algorithm

Bidirectional level BFS expanding the smaller frontier, on a flat
wall-padded grid so the inner loop needs no bounds checks and never
wraps around an edge. Cell state is one list of ints encoding both
visited-ness and distance from either side, so a meeting with the
other side yields the exact path length in one list access.

The frontier representation adapts to its size:

- **Size 1** — walk the corridor directly with no per-step list
  churn (long serpentine and perfect-maze corridors).
- **Small** — one flat list of cell indices, four neighbour checks.
- **Large** — four lists grouped by the direction each cell was
  reached from, so the parent neighbour is never re-checked (three
  checks per cell; open grids, rooms, lattices).

If a maze is mostly open and both frontiers grow large quickly
(open grids, rooms, lattices, light random walls), the search
switches to a bitset BFS where the whole frontier is one big int and
each level is a few C-speed shifts and ANDs. The switch is capped
near the Manhattan distance and aborts on a long tiny-frontier
stretch; on abort the bidirectional search resumes, so corridor,
perfect-maze and dense-wall mazes never pay for it.

## Correctness

Validated against the public examples and against a naive BFS oracle
on exhaustive small grids (all wall subsets and `S`/`E` placements
up to 3x3 / 2x4), thousands of random mazes across shapes and wall
densities, and structured cases: 1xN / Nx1, `S`/`E` on edges and
corners, wrap traps, unreachable wall lines and diagonal walls,
open grids (Manhattan distance), perfect and looped mazes, and long
serpentines. Each frontier representation and the bitset path were
also forced on individually and re-validated against the oracle.

---

<sub>Entered on [make.fun](https://make.fun/?ref=4zhb3zrh&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
