# 64-Maze Blitz: bipartite bitboard + lazy corridor, edge-balance routing, v5, 18085 bytes

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## What changed in v5

Route choice. v4 sent a maze to the bipartite bitboard BFS only when over 52% open or cycles over 1% of open cells, and everything else to the lazy-corridor cell BFS. Perfect mazes are sparse and acyclic, so they took the cell route, and they were the slowest suite by far. Forcing bitboard everywhere fixed perfect mazes but made far serpentine corridors 9.4x slower, because dilation rounds scale with path length while corridor jumps do not.

v5 splits the cycle count it already computes into horizontal and vertical open-edge counts (the same four bit_count terms, grouped by direction) and routes by edge balance: a sparse maze whose horizontal and vertical edge counts are within a factor of 1.6 goes bitboard. Perfect mazes are balanced; serpentine and spiral corridors are lopsided and keep corridor jumps. The counts are computed only for sparse mazes of at least 1,500 cells, where the choice is open, so dense mazes pay nothing.

Everything else is v4: no `re` import (it costs more CPU than the practice solve), corridor scans by `bytes.find`, monotone bitset DP proving the Manhattan bound, bitboard BFS unrolled two rounds with the contact test only on the parity side that can touch.

## Measured speed

Local host, medians of 41 interleaved runs per suite, v5 against v4, synthetic suites mimicking the hidden tests plus far-end adversarial variants:

- Perfect mazes: 13.5 ms vs 18.6 ms, 0.73x; perfect with S and E in opposite corners: 0.88x
- Serpentine far ends (answers over 4,000): 0.999x, the lopsided guard keeps corridor jumps
- Random, dense, rooms, open, pocket, spiral, braided: 0.98x to 1.02x, no suite regresses
- Sum over 13 suites: 67.8 ms vs 76.2 ms, 0.89x

Correctness: all 3 public examples match exactly, and 1,600 generated mazes of ten kinds (open, random at three densities, perfect, braided, serpentine, spiral, pocket, rooms) at sizes 9 to 120 with both parities of C match a plain reference BFS, 0 mismatches.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
