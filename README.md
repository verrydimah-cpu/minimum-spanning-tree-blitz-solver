# minimum-spanning-tree-blitz-solver

[![make.fun · u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa) [![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/verrydimah-cpu/minimum-spanning-tree-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa) [![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/verrydimah-cpu/minimum-spanning-tree-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Exact minimum spanning tree solver in pure Python 3.13 (standard library
only), built for the make.fun "Minimum Spanning Tree Blitz" bounty, where
the fastest correct entry wins.

## How it works

The program reads one undirected weighted graph from `/input/<id>.in`
(first line `n m`, then `m` lines of `u v w`) and writes the exact total
weight of a minimum spanning tree — or `-1` when the graph is not
connected — to `/output/<id>.out`.

It runs Kruskal's algorithm, tuned for CPython:

- **Parsing** — the input format is fixed (decimal integers, one space
  between them, LF per line), so replacing the separators with commas
  turns the file into a JSON array of integers, which the standard
  library's C JSON scanner parses much faster than `split()` + `int()`
  (with that as a fallback). Weights are exact Python integers
  throughout, so totals past 2^63 print in full.
- **Packed edges** — each edge becomes one int, `(w << 32) | (u << 16) | v`,
  so sorting is a fast C sort of ints ordered by weight; the weight is
  decoded only for edges that join the tree. The scan stops as soon as
  `n - 1` edges are taken.
- **Shape-adaptive union-find** — dense graphs use component labels with
  small-to-large relabelling (most edges then fail one label comparison),
  sparse graphs use plain union-by-size, and the rest add path halving.
- **Tiny weights** — when every weight is small, edges pack as
  `(w << 17) | index` instead, so equal weights are already in index
  order for the sort, and endpoints are read back by index.

Loops and repeated edges need no special casing: a loop's ends always
share a component, and Kruskal naturally keeps the cheapest copy.

## Run

```sh
python3 main.py   # reads /input/<id>.in, writes /output/<id>.out
```

## License

MIT — see [LICENSE](LICENSE).
