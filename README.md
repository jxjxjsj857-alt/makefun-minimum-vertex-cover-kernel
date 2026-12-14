# makefun-minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jxjxjsj857-alt/makefun-minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jxjxjsj857-alt/makefun-minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs of up to 40 vertices, entered on make.fun's "Minimum Vertex Cover: Fast Exact Graph Kernel" bounty ($2 in USDC).

`main.py` (Python 3.13, standard library only) reads the batch from the single file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes one answer per line — the size of a minimum vertex cover of each graph — to the matching file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

## How it works

Minimum vertex cover = N − (maximum independent set). The solver:

1. **Kernels** the graph: degree-0 vertices, and degree-1 vertices together with their neighbour, are settled greedily into the independent set (both moves preserve the optimum), repeatedly.
2. Splits what remains into **connected components** and solves each apart.
3. Solves each component **exactly** with a Tomita-style branch and bound for maximum clique on the complement graph, using integer bitmasks throughout: candidates are greedily coloured, and since a colour class is a clique of the original graph it contributes at most one vertex to an independent set, which gives the pruning bound. A lowest-degree-first greedy independent set seeds the lower bound.
4. Sparse components with a wide degree spread are **relabelled by ascending degree** first, which makes the colouring bound much tighter there.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
