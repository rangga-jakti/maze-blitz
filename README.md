# 64-Maze Blitz: bipartite bitboard + lazy corridor, 2-tier lazy compile, v6, 16721 bytes

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rangga-jakti/maze-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142): for each maze in a batch, the fewest steps from S to E, or -1.

## What changed in v6

Compile diet only. The algorithms and routing are v5 unchanged: bipartite bitboard BFS, lazy corridor cell BFS, monotone bitset DP, edge-balance routing. The corridor tier, the monotone tier and the small-maze tier ship as string literals and compile on first use, so a run whose mazes never take those routes never pays their compile time. Module compile measured locally: 4.94 ms for v5, 2.22 ms for v6, medians of 50.

## Measured speed

Local host, end-to-end subprocess medians of 11 interleaved runs per suite, 31 mazes of 60 to 120 rows and columns per suite, v6 against v5:

- Open 0.907x, random 30% walls 0.902x, random 45% walls 0.917x
- Perfect 0.936x, rooms 0.921x, pocket 0.914x
- Serpentine 1.003x: the corridor tier compiles there, as designed
- Public practice batch 1.015x: small mazes trigger the lazy tiers

Correctness: 700 generated mazes of seven kinds at sizes 2 to 120 match a plain reference BFS, 0 mismatches, same as v5 on the same corpus.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. For local tests, point the directories elsewhere with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`.

## License

MIT. See [LICENSE](LICENSE).
