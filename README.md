# 64-Maze Blitz: Fastest Python Solver Wins

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## Method

Bidirectional breadth-first search over a flat grid padded with walls, so a step is one index addition and no bounds check is ever needed. One level at a time is expanded from the side with the smaller frontier, inlined so there is no call per level. A meeting of the two searches gives a candidate answer, and the search stops once the depths already expanded prove no shorter path can still be undiscovered, or as soon as one side's component is fully explored, which proves there is no path. Each cell is visited at most once from each side, so the answer is exact.

Two details keep it fast: the queues are plain lists with a head index (no deque), and only `os` is imported, so interpreter startup stays short.

## Measured speed

Local timings, best of 5 runs, solve time only, against a plain single-ended BFS over the same padded flat grid (the shape of the reference program):

- Practice test (40 mazes, about 212,000 cells): 29.6 ms vs 60.1 ms, 0.49x
- Open 120 by 120 grids, 19 mazes: 60.6 ms vs 82.3 ms, 0.74x
- Random walls 60 by 60, 64 mazes: 27.3 ms vs 50.8 ms, 0.54x
- Dense random walls 120 by 120, 37 mazes: 8.6 ms vs 11.9 ms, 0.73x
- Serpentine corridors 117 by 117, 10 mazes: 26.0 ms vs 19.0 ms, 1.36x (the one shape where two frontiers cost more than one)
- Pocket mazes with E shut inside, 26 mazes: 3.1 ms vs 221.8 ms, 0.01x

End to end on the practice test, interpreter start and file I/O included: 68 to 74 ms.

Correctness was checked against a plain reference BFS on 3,000 random mazes of four kinds with 0 mismatches, and all three public examples pass.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
