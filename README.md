# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/nindafahila/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/nindafahila/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)


Exact solver for the 4x4 sliding 15-puzzle: given one or more solvable
boards (4 lines of 4 space-separated integers each, 0 is the blank), it
outputs, one per line, the minimum number of single-tile slides needed to
reach the solved board.

## Method

A* search with a bucket queue (smallest f first, deepest node first among
equal f) and an admissible heuristic from additive (disjoint) pattern
databases:

- Three partitions of the 15 tiles into three groups of five. For each
  group, a pattern-database table gives the fewest moves of that group's
  tiles needed to bring them home, for every placement of the group.
  Summing one partition's three groups is a lower bound on the true
  distance, since every slide moves a tile of exactly one group.
- Each partition is also read on the board transposed across the main
  diagonal, giving six lower bounds; the heuristic is their maximum.
- The first partition is maintained incrementally for every child; the
  others are evaluated lazily when a node reaches the front of the queue
  (or eagerly for children already close to the front), re-queueing the
  node at its full bound when that bound is higher. The search ends only
  when the solved board is taken from the front of the queue, so the
  answer is proven minimal by the search itself.

`table.txt` holds the nine group tables as residuals over the Manhattan
distance of each group's tiles, zlib-compressed and base64-encoded as
text. The board's Manhattan total is maintained incrementally, so a
division's bound is the Manhattan total plus its three residuals.

## Run

In the grader, boards are read from the single file in `/input` and
answers written to the matching file in `/output`. Locally, with no
`/input` file, it reads standard input and writes standard output:

```sh
python3 main.py < sample.txt
```
