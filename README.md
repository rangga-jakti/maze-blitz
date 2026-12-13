# 64-Maze Blitz: no-regex bipartite bitboard + lazy corridor, v4, 17493 bytes

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## What changed in v4

The timed run counts interpreter start and source compile, net of a null entry, so v4 attacks fixed costs first. It drops the `re` import entirely: measured on the build host, importing `re` alone costs about 7 ms of CPU, more than solving the whole practice batch. Corridor scans that used regex now use `bytes.find` over the run and its two side lines, the same C-speed scanning with no import. The source is also slimmer (17,493 bytes against 19,277), so it compiles faster.

The bipartite bitboard BFS is unrolled two rounds at a time, with the contact test kept only on the side whose parity can touch the other frontier. The cell BFS caches frontier lengths instead of calling `len` millions of times in corridor suites. Algorithms and route thresholds are unchanged from v3: monotone bitset DP proving the Manhattan bound, bipartite bitboard for wide mazes (over 52% open, or cycles over 1% of open cells), lazy corridor cell BFS for narrow ones.

## Measured speed

Local host, medians of interleaved runs, v4 against v3. The host is noisy, so treat the second digit as soft:

- Practice solve only (40 mazes, about 212,000 cells): 5.57 ms vs 6.06 ms, 0.92x
- Practice end to end, process CPU net of a null entry: 13.7 ms vs 21.2 ms, 0.65x, about 35% less CPU
- Synthetic suites mimicking the hidden tests (random, dense, open, pocket, serpentine, perfect, braided, rooms): solve ratios 0.84x to 1.01x, before the fixed-cost saving that applies to every test

Correctness: all 3 public examples match exactly, and 1,600 generated mazes of ten kinds (open, random at three densities, perfect, braided, serpentine, spiral, pocket, rooms) at sizes 9 to 120 with both parities of C match a plain reference BFS, 0 mismatches.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
