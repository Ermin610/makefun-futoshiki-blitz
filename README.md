# makefun-futoshiki-blitz

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Ermin610/makefun-futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Ermin610/makefun-futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

High-speed pure-Python 3.13 Futoshiki solver (`4 <= N <= 8`) built for minimal net CPU time:
- **O(1) 8-bit Bitmask Lookup Tables**: Precomputed `TRIM_LT`, `TRIM_GT`, `END_BITS`, `PC`, `LSB_IDX`, and `BITS` tables eliminate bit-twiddling loops inside AC-3 inequality propagation.
- **Dirty-Unit Bitwise Hidden Singles & Coverage Pruning**: Unrolled `N=7/8` slice unpacking detects row/column hidden singles and missing-digit contradictions in linear bitwise ops, cutting `ex2-edges` search from `921` nodes down to `34` nodes (`8.82 ms → 1.07 ms`, **8.3x faster**).
- **Split Queues + Packed State + Zero-Copy Tail Branch**: Packs `[dom | row_fixed | col_fixed]` into one list for single-slice copies, mutates the final DFS branch in-place (`-50%` list allocations), includes a dedicated zero-inequality fast path, and imports only `os` and `sys`.
- **Verification**: Exact match on all 3 public suites (`ex1-brief: 0.024 ms`, `ex2-edges: 1.066 ms`, `p1-practice: 4.080 ms` — **5.17 ms total pure solve time**), `2.94 ms` on 20 hard minimal 7x7/8x8 puzzles, and 100/100 adversarial fuzz cases byte-deterministic.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=x7221t2g&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>
