# vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akuntestinger/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akuntestinger/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure Python (standard library only). Least CPU wins, so the
solver is a hybrid chosen per connected component:

- **Bipartite components** are solved in polynomial time by Koenig's
  theorem: the cover size equals a maximum matching (Kuhn's algorithm with
  a greedy warm start).
- **Dense components** go through a maximum-clique search on the
  complement graph with a Tomita colouring bound; the cover size is
  `n - alpha`.
- **Everything else** uses a bitmask branch-and-bound for a maximum
  independent set: degree-at-most-1 forced reductions, a degree-2 triangle
  reduction and folding branch (the vertex, or both its neighbours),
  max-degree branching, and a greedy clique-cover upper bound against a
  greedy independent-set incumbent.

All arithmetic on vertex sets is Python `int` bitmask operations, and
duplicate edges collapse into the adjacency masks for free.

## Run it

```sh
python3 main.py
```

Reads the batch from the single file in `/input/` and writes one integer
per graph to the matching file in `/output/`. With no `/input/` directory
it reads stdin and writes stdout, so the public sample works as
`python3 main.py < sample.txt` (expected output `3`, `3`, `2`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
