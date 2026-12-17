# FutoshikiBlitz

[![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/nonicon/FutoshikiBlitz/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/nonicon/FutoshikiBlitz/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast batch solver for Futoshiki puzzles: fill each N by N grid (N from 4
to 8) with the numbers 1 to N so that every row and column holds each
number once, every given number is kept, and every inequality between
cells holds. A batch holds up to 32 puzzles, each with exactly one
solution.

## How it works

Every cell keeps a bitmask of its possible values. A work queue propagates
three rules to a fixed point:

- a cell reduced to one value removes that value from its row and column;
- an inequality `a < b` trims `a` below the largest value left for `b` and
  `b` above the smallest value left for `a`, so bounds travel through
  empty cells and chains of inequalities prune hard;
- a value that fits in only one cell of a row or column is placed there
  (a hidden single), which restarts the queue.

Search then branches on the cell with the fewest remaining values (most
constrained first, inequality degree as tie-break), copying the small mask
list for each guess. Propagation does nearly all of the work: on the
public practice file (31 mixed puzzles) the solver itself takes roughly
17 ms, and 32 generated minimal 8 by 8 puzzles take roughly 20 ms, far
inside the 1.9 second per-test cap.

## Running it

The program is `main.py`, standard library only, Python 3.13. Each run
reads the single `.in` file in the input directory (`MAKEFUN_INPUT_DIR`,
falling back to `/input`) and writes the solved grids, one puzzle after
another in input order, to the matching `.out` file in the output
directory (`MAKEFUN_OUTPUT_DIR`, falling back to `/output`). With no
input file mounted it reads standard input and writes standard output,
which makes local checks easy:

```sh
python3 main.py < sample.txt
```

## Input and output format

Line 1 is `T`, the number of puzzles. Each puzzle starts with `N K` (grid
size and inequality count), then N lines of N integers (0 for empty, 1 to
N for a given), then K lines `r1 c1 r2 c2` (0-based) meaning the cell at
row `r1`, column `c1` is less than the cell at row `r2`, column `c2`.
The output is each solved grid as N lines of N space-separated numbers,
in the input's order.

## License

MIT. See [LICENSE](LICENSE).
