# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/itzalisha99/minimum-vertex-cover-dec14/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/itzalisha99/minimum-vertex-cover-dec14/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only), built for
least CPU time.

The solver splits each graph into connected components. Sparse components
that turn out bipartite are answered by Koenig's theorem with a
Hopcroft-Karp maximum matching. Other components are solved as a maximum
independent set (cover = vertices minus that set) with leaf reduction, a
minimum-degree greedy lower bound, and a Tomita-style branch and bound
whose colour-sort bound is computed with bitmask intersections; vertices
are relabelled by increasing degree so the colour-sort starts from
low-degree vertices, and colouring stops once colours pass the value
that could still prune.

## Run it

```sh
python3 main.py
```

In grading it reads the batch from `/input/<id>.in` and writes one integer
per graph to `/output/<id>.out`. With no `/input` file it reads standard
input and writes standard output, so the public sample can be checked
directly.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
