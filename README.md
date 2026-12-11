# Chromatic Blitz solver

[![Chromatic Blitz on make.fun](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/subandihadi03-boop/chromatic-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/subandihadi03-boop/chromatic-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

Entry for [Chromatic Blitz: Fastest Graph Coloring Solver](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639) on [make.fun](https://make.fun).

`main.py` computes the exact chromatic number of every graph in a batch (up to 64 graphs, N <= 32).
Python 3.13, standard library only.

## I/O

Reads the single batch file `<id>.in` from `$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes
`<id>.out` to `$MAKEFUN_OUTPUT_DIR` (fallback `/output`), one answer per line, LF endings.
Only when the input directory does not exist does it read stdin and print to stdout.

## Algorithm

Bitset adjacency (one int per vertex). Per graph: split into connected components (answer = max,
skipping parts too small to matter), drop dominated vertices, DSATUR upper bound, exact maximum
clique lower bound (Tomita-style colour bound), then for k = lower bound .. upper bound - 1 decide
k-colourability with DSATUR backtracking, forward checking, degree < k peeling, clique
pre-colouring and colour-symmetry breaking.

## License

MIT
