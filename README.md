# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![prize](https://img.shields.io/badge/prize-%242.00%20USDC-green)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![deadline](https://img.shields.io/badge/deadline-2026--12--18-orange)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python 3.13, standard library only) reads a batch of up to 64
undirected graphs of up to 40 vertices from `/input/<id>.in` and writes the
exact minimum vertex cover size of each graph, one integer per line, to
`/output/<id>.out`. Duplicate and reversed edge lines collapse into
adjacency bitmasks.

Per connected component it picks the exact kernel that fits the shape:

- **Bipartite** components (including every tree and forest): Koenig's
  theorem — cover size equals a maximum matching (Hopcroft–Karp).
- **Sparse or leafy** non-bipartite components: branch-and-reduce maximum
  independent set search over bitmasks — isolated vertices and leaves are
  taken at once, otherwise it branches on a vertex of most neighbours,
  memoised on the remaining-vertex mask.
- **Denser** components: maximum clique on the complement graph with a
  greedy-colouring bound (Tomita MCS over bitmasks), since the complement
  of a minimum cover is a maximum independent set.

Local checks: all three public examples pass (practice batch of 38 random
regular graphs of 40 vertices in about 42 ms locally), plus brute-force
agreement on thousands of small random graphs including duplicate edges.
