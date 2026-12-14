# mkfn-vertex_cover

[![bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/aditisstillalive/mkfn-vertex_cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/aditisstillalive/mkfn-vertex_cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty **Minimum Vertex Cover: Fast Exact Graph Kernel**.

`main.py` (Python 3.13, standard library only) reads the batch from
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes one minimum vertex cover
size per graph to `$MAKEFUN_OUTPUT_DIR` (default `/output`).

The answer is `N - α(G)`, where the maximum independent set `α(G)` is found by an
exact search over bitmasks of the vertices.

## Run

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

MIT licensed.
