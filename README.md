# 64-Maze Blitz: bidirectional bitboard BFS + lazy corridor, v2

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## Method

Two bidirectional breadth-first searches share one layout: the maze slice of the input, R rows of C cells each followed by its LF, so the stride is C + 1 and the newline column is a wall that stops steps wrapping between rows.

Wide mazes run on a packed bitboard, one bit per cell in a Python big integer built by translating the slice to `0`/`1` bytes and parsing it in base 2. Dilating a frontier is four shifts and three ORs; a shared remaining mask records every cell either side has claimed, so each expansion is a dilation, a contact test against the other frontier, and one AND/XOR pair. The sides expand alternately and the first dilation that touches the other frontier crosses an edge of a shortest path, which fixes the answer; an empty frontier proves there is no path. No frontier size is measured per level, because the two depths sum to the answer however they are split, and `bit_count` on a 14k-bit frontier costs more than the dilation it would steer.

Narrow mazes (perfect, serpentine and spiral corridors, where the answer can run to thousands of levels and a bitboard pays full width for a one-cell frontier) run on cells: one bytearray holds walls, open cells and both sides' visited marks, the smaller frontier expands a level at a time, and a one-cell frontier walks its corridor lazily until a branch, a dead end or contact. Straight runs are jumped in one go with C-speed regex scans that find the end of the run and the first side opening, so a 117-cell serpentine row costs a few scans instead of 117 Python steps.

The switch is measured per maze: over 52% open goes to the bitboard, and so does a sparser maze whose cycle count (edges minus open cells, counted on the bitboard) exceeds 1% of its open cells, which separates braided mazes from perfect ones of the same density. Everything else stays on cells.

## Measured speed

Local timings, best of 5 runs of 3, solve time only, v2 against v1 (bidirectional cell BFS over a padded flat grid):

- Practice test (40 mazes, about 212,000 cells): 7.7 ms vs 28.5 ms, 0.27x
- Edge examples (15 mazes): 0.09 ms vs 0.38 ms, 0.25x
- Open 120 by 120 grids, 17 mazes: 4.9 ms vs 40.0 ms, 0.12x
- Random walls 60 by 60, 64 mazes: 4.1 ms vs 33.9 ms, 0.12x
- Dense random walls 100 by 100, 25 mazes: 5.6 ms vs 14.9 ms, 0.37x
- Serpentine corridors 117 by 117, 18 mazes: 10.9 ms vs 101.6 ms, 0.11x
- Spiral corridors 117 by 117, 18 mazes: 15.3 ms vs 103.4 ms, 0.15x
- Perfect mazes 119 by 119, 17 mazes: 39.9 ms vs 47.7 ms, 0.84x
- Braided mazes 119 by 119, 17 mazes: 21.6 ms vs 51.5 ms, 0.42x
- Rooms with doors 119 by 119, 17 mazes: 8.2 ms vs 31.6 ms, 0.26x
- Pocket mazes with E shut inside, 25 mazes: 1.2 ms vs 2.4 ms, 0.48x

Correctness was checked against a plain reference BFS on 1,200 generated mazes of seven kinds (random, perfect, braided, serpentine both orientations, spiral, pocket, rooms) with 0 mismatches, so every answer is the optimal distance; all three public examples pass end to end through the input/output directories.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
