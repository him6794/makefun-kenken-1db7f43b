# KenKen Blitz: Fastest Exact Solver in Python 3.13

My entry for make.fun's
[KenKen Blitz: Fastest Exact Solver in Python 3.13](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)
($19.69 pool, top 5).

[![make.fun · u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)
[![rank](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b/him6794/makefun-kenken-1db7f43b/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)
[![reward](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b/him6794/makefun-kenken-1db7f43b/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)

## Approach

`main.py` solves each KenKen puzzle with MRV backtracking:
single-cell cages are pre-filled, row and column occupancy is
tracked in bitmasks, and every candidate digit is checked
against its cage's partial state (sum/product bounds for `+`
and `*`, partner feasibility for `-` and `/`) before it is
tried, so dead branches die at the cell that causes them. It
reads each `/input/<id>.in` and writes `/output/<id>.out`,
honouring `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`.
Verified against all 3 public examples; the practice batches
solve in ~350–400 ms. License: MIT — see `LICENSE`.
