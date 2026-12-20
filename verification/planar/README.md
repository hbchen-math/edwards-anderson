# Gaussian squares at zero temperature

The [planar reflection tests](../../latex/papers/EA_reflection_tests.tex) compare reversible moves and measure the response to Gaussian perturbations on free squares. At $c=3/4$ the paired experiment separates two move families on full squares of sides 6, 8, 10 and 12. In the [paired results](results/dual_stats.txt), the upper bound for midpoint reflections is below $1/2$ and the lower bound for quantile moves is above $1/2$ at every tested size. These bounds concern the restricted families. The [direct response brackets](results/bracket_stats.txt) come from a separate experiment. Neither experiment determines a limiting exponent.

## Reproduce the results

Run from the repository root on 64-bit Linux with Python 3, NumPy, Bash and a GNU C++17 compiler. The checks use a temporary directory and leave the repository unchanged. Allow at least 250 MiB of temporary space.

```sh
python3 verification/planar/check.py
```

To run just one part, add `tables` or `tests` to the command.

- `tables` checks the 276 archived batches against [trials.tsv](trials.tsv), recomputes all eight [summaries](results/) and compares all four tables with the LaTeX source.
- `tests` compares two low-energy cut enumerations on 1,440 matched disorders through side 16. It also runs small-square checks, tests 10,000 scalar quantile calculations, checks selected reversals on 600 disorders and exercises the paired sampler.

The summaries are compared byte for byte. The reference environment used Python 3.12, NumPy 2.3.5 and GCC 14.2. Floating-point differences can affect the last displayed digits.

## Saved trials

Each row of [trials.tsv](trials.tsv) gives a relative path, a trial count, the program and its positional arguments, including the seed. The [ZIP files](records/) preserve those paths. For `sector` and `normal`, the small archive covers sides through 8 and the large archive covers larger squares.

| Program | Batches | Trials | Observations |
| --- | ---: | ---: | --- |
| `sector` | 22 | 1,343,000 | Two-sector optima and their stability |
| `normal` | 17 | 582,000 | Low-energy cuts by word enumeration |
| `cycles` | 80 | 25,340 | Low-energy cuts by dual cycles |
| `rays` | 20 | 76,200 | Restricted ray moves |
| `oblique` | 111 | 227,000 | Oblique choices |
| `quant` | 14 | 39,600 | Quantile moves |
| `dual` | 4 | 36,500 | Normal degree and paired quantile masses |
| `response` | 8 | 81,650 | Spin dot products at eight noise levels in two windows |

Keep the counts separate across programs. In the two cut enumerations, each `S` line starts a trial and `E` lines describe accepted moves. In the response data, both windows and all noise levels share Gaussian vectors within each trial. The simultaneous 95% response brackets allow for 128 comparisons. The paired experiment has its own joint 95% guarantee across four prespecified sizes. Other comparisons are exploratory.

## Run the simulations from scratch

The full replay is computationally expensive, especially for the larger squares. Begin in the repository root and use an empty directory because the replay skips existing batches.

```sh
work=$(mktemp -d)
src=verification/planar/src
cp "$src"/*.cpp "$src"/*.py "$src"/*.sh "$work/"
cp verification/planar/trials.tsv latex/papers/EA_reflection_tests.tex "$work/"
cd "$work"
bash rebuild.sh sample
```

The replay generates new batches, writes the summaries and updates the tables in the copied paper. Seeds are fixed, but random distribution libraries, rounding and numerical tolerances can affect exact replication.
