# vertex-cover-kernel-b785c0fd

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/amjoice/vertex-cover-kernel-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/amjoice/vertex-cover-kernel-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of undirected graphs (up to 64 graphs, up to 40 vertices each), written for make.fun's [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) bounty.

Minimum vertex cover = N − maximum independent set, and a maximum independent set is a maximum clique in the complement graph. Each connected component is solved with a bitmask branch-and-bound maximum-clique search (greedy colouring bound, vertices as bits of a Python int). Sparse, irregular components are first relabelled by increasing degree, which makes the colouring bound much tighter there; dense or regular components keep their labels.

## Run it

In grading the program reads the batch from `/input/<id>.in` and writes answers to `/output/<id>.out`, one integer per graph. Locally, with no `/input` directory, it reads standard input and writes standard output:

```sh
python3 main.py < sample.txt
```

Python 3 standard library only, no network.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
