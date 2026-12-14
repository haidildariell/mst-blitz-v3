# Minimum Spanning Tree Blitz — Fastest Solver (v3)

[![make.fun](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/haidildariell/mst-blitz-v3/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/haidildariell/mst-blitz-v3/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Entry for the make.fun bounty:
https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa

`main.py` reads the single graph file in `/input` and writes the exact
minimum spanning tree total weight (or `-1` when disconnected) to the
matching file in `/output`. Pure Python 3 standard library, exact
integer arithmetic for weights up to 2^62 - 1 and totals past 2^63.

Approach: adaptive Kruskal evolved from v2, attacking parsing and
sorting, the two dominant costs. The header settles trivial cases
without tokenising the file. The body is parsed in one C-level pass
with the standard library JSON scanner, guarded by a length check and
a split-and-map fallback. Dense graphs run Kruskal on the lightest
slice of edges, then contract the components and keep only the
lightest edge between each pair, so a vertex whose edges are all
heavy forces neither a full sort nor a rescan. Small-integer weights
are bucketed instead of sorted, and the general path scans edge
indices sorted by weight with a same-parent quick reject.
