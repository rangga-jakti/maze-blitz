# 64-Maze Blitz: monotone fast exit + bipartite bitboard + lazy corridor, v3

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## Method

Adjacent S and E answer 1 at once, and an isolated S or E answers -1, both before any search. Next a monotone fast exit: if a path using only steps toward E exists, found by a row or column bitset DP whose horizontal smear is one carry trick, the answer is the Manhattan distance, the lower bound, so it is exact and no search runs. It is tried when a 512-byte head sample or the exact density says the maze is over 65% open, where monotone paths actually occur.

Wide mazes run on a bipartite bitboard. The stride is made odd (padding one wall column when C is odd), so index parity is checker parity and the maze splits into two half-size big integers, one per colour, parsed from the even and odd bytes of the translated slice. Dilating a frontier crosses to the other colour with three shifts and three ORs; a shared remaining mask per colour records every cell either side has claimed. The two sides expand alternately and the first dilation that touches the other frontier crosses an edge of a shortest path, which fixes the answer; contact can only happen on one side's expansions, fixed by the parity of S against E, so the other side skips the test. An empty frontier proves there is no path. Small mazes under 800 cells keep the plain full-width bitboard, where its single parse beats splitting.

Narrow mazes (perfect, serpentine and spiral corridors, where the answer can run to thousands of levels and a bitboard pays full width for a one-cell frontier) run on cells: one bytearray holds walls, open cells and both sides' visited marks, the smaller frontier expands a level at a time, and a one-cell frontier walks its corridor lazily until a branch, a dead end or contact. Straight runs are jumped in one go with C-speed regex scans that find the end of the run and the first side opening, so a 117-cell serpentine row costs a few scans instead of 117 Python steps.

The switch is measured per maze from the bipartite boards: over 52% open goes to the bitboard, and so does a sparser maze whose cycle count (edges minus open cells, counted on the boards) exceeds 1% of its open cells, which separates braided mazes from perfect ones of the same density. Everything else stays on cells.

## Measured speed

Local timings, best of interleaved runs, solve time only, v3 against v2 (bidirectional full bitboard + lazy corridor). The host is noisy, so treat the second digit as soft:

- Practice test (40 mazes, about 212,000 cells): 5.4 ms vs 7.6 ms, 0.71x
- Edge examples (15 mazes): 0.09 ms vs 0.09 ms, about even
- Open 120 by 120 grids, 17 mazes: 0.62 ms vs 5.4 ms, 0.12x
- Random walls 30% 60 by 60, 64 mazes: 3.6 ms vs 4.0 ms, 0.91x
- Braided mazes 119 by 119, 17 mazes: 3.4 ms vs 5.9 ms, 0.59x
- Rooms with doors 119 by 119, 17 mazes: 2.3 ms vs 6.4 ms, 0.35x
- Pocket mazes with E shut inside, 25 mazes: 0.06 ms vs 0.63 ms, 0.09x
- Perfect, serpentine and spiral corridors: about even, within noise, the cell solver is unchanged
- Small 20 by 20 and thin 2 by 120 / 120 by 2 batches: about 1.05x, a few microseconds of extra checks per maze

Correctness was checked against a plain reference BFS on 1,600 generated mazes of ten kinds (open, random at three densities, perfect, braided, serpentine, spiral, pocket, rooms) at sizes 2 to 60 with both parities of C, 0 mismatches, so every answer is the optimal distance; all three public examples pass end to end through the input/output directories.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
