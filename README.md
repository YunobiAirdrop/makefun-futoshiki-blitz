# Futoshiki Blitz — Fastest Inequality Grid Solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/YunobiAirdrop/makefun-futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/YunobiAirdrop/makefun-futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Pure-Python Futoshiki solver for batches of 4x4–8x8 puzzles. Each cell keeps a
bitmask domain; a work queue propagates singleton row/column elimination and
inequality bounds through empty cells (chain bounds emerge from the queue),
with each deduction announced only once. Hidden singles are scanned only in
rows/columns touched since the last scan. Search branches on the
minimum-remaining-values cell (inequality degree breaks ties), with impact
value ordering near the root: each candidate value is propagated first and the
most constrained child is searched first.

Reads the batch from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes the
solved grids to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`); with no input
file it reads stdin and writes stdout for local checks.
