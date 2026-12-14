# mkfn-vertex_cover

[![bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/aditisstillalive/mkfn-vertex_cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/aditisstillalive/mkfn-vertex_cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty **Minimum Vertex Cover: Fast Exact Graph Kernel**:
for each graph of a batch (up to 64 graphs, N ≤ 40), print the exact size of a
minimum vertex cover, using as little CPU as possible.

`main.py` (Python 3.13, standard library only, no imports beyond `os`) reads
`$MAKEFUN_INPUT_DIR/<id>.in` (default `/input`) and writes one answer per graph
to `$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output`).

## Method

The cover size is `N − α(G)`, where `α(G)` is the size of a maximum independent set.

| stage | what it does | why it is cheap |
|---|---|---|
| parse | each edge line `"u v"` is looked up whole in a 1,560-entry table and sets one bit of a 64×64 bit matrix held in one Python int; the matrix is symmetrised by OR-ing its transpose (6 delta swaps) | no per-token `int()`; repeated edges, in either order, collapse for free |
| relabel | vertices renumbered by ascending degree with a second transpose (skipped for N < 20 or dense graphs) | cost independent of the edge count |
| kernel | a vertex with ≤ 1 neighbour left joins the independent set, repeated to a fixpoint | solves trees and forests outright, trims pendant paths |
| split | connected components are solved apart | unions of odd cycles and cliques stay linear |
| search | `α` of a component = maximum clique of its complement, found by branch and bound whose bound is a greedy colouring of the complement (MCQ-style); each colour class is a clique of `G`, grown as one bitmask; only classes able to beat the incumbent are branched on | ~100 nodes per random 40-vertex regular graph |

A tolerant whitespace parser takes over if the input ever departs from the
brief's exact format (CRs, stray spaces, blank lines, self-loops).

## Verification

* the three public examples (kit `grade-local`, docker driver): 3/3 passed;
* thousands of generated graphs modelled on every hidden-test family
  (random regular 3–13, G(n,p) 20–95 %, sparse, planted covers, hard cores with
  pendant paths, crowns, bipartite, trees, circulants and complements, Kneser,
  Paley, Mycielski, unions of odd cycles and cliques, wheels, complete
  multipartite, triangle-free, repeated edges) checked against an independent
  max-clique search on the complement, and against brute force for N ≤ 14.

## Run

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

MIT licensed.
