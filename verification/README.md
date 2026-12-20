# Finite calculations and numerical experiments

The [diagonal-star paper](../latex/papers/EA_diagonal_stars.tex) bounds the half-overlap level for a square window of side $r$ at zero temperature. Its Sections 3 and 4 reduce the estimates to finitely many inequalities. The programs below check those inequalities and related estimates. The arguments that reduce the spin-glass problem to these calculations still require separate review.

## A first check

From the repository root, run the following with Python 3.10 or later and its standard library.

```sh
python3 verification/verify_all.py --quick
```

The first program enumerates all excitation patterns on chains of one to five stars. The second uses integer interval arithmetic to evaluate the 65,536 terms in the angular upper sum at $0.5635$. Both endpoints of its interval, scaled by $10^{36}$, should begin with `499982360420362467`. This checks the final summation using the supplied coefficients. The validity of the coefficients is a separate step in the full calculation.

## Planar experiments and graph examples

The [planar experiments](planar/README.md) reproduce the tables in [XXIX.2](../volumes/EA_planar_transport.pdf#page=6) from 276 saved batches, then test the samplers. This requires NumPy and a C++17 compiler. The [graph checks](graph/check_examples.py) use only the Python standard library. They check five examples of the matching and distance bounds in [XXXIII.1](../volumes/EA_graph_noise.pdf#page=5) and numerical inequalities for the [single-edge comparison](../volumes/EA_graph_noise.pdf#page=13).

```sh
python3 verification/planar/check.py
python3 verification/graph/check_examples.py
```

These commands are separate from the computer-assisted proof calculations. The graph proofs do not depend on running the examples.

## Computer-assisted estimates

The default run uses 11 programs. In a Python 3.12 environment, install mpmath and keep assertions enabled. The two degree-129 calculations can take several minutes each and require several gigabytes of free memory. The [driver](verify_all.py) runs them in sequence, generates temporary data in a fresh directory for each group and stops if a program fails.

```sh
python3 -m pip install mpmath==1.3.0
python3 verification/verify_all.py --list
python3 verification/verify_all.py
```

To check only the most recent bound, use `python3 verification/verify_all.py --only diagonal angle reverse`. The reverse calculation recomputes moments with a different recurrence order and precision. It shares the trial polynomials and coefficient table with the first calculation. Run the two programs in this group together through the driver so that the second reads only the newly computed caches.

| Group | Mathematical input | Programs |
|---|---|---|
| `cut` | [Arcsine comparison, Section 3](../latex/papers/EA_cut_transfer.tex). The comparison root lies between 0.575456 and 0.575457. | [verify_cut.py](checks/verify_cut.py) |
| `star` | [Four-bond test](../latex/papers/EA_terminal_scores_v1.tex) and [gradient projection](../latex/papers/EA_projected_star.tex). The successive upper sums use 0.5739, 0.5734 and 0.5715. | [check_star.py](checks/check_star.py), [verify_terminal_refinement.py](checks/verify_terminal_refinement.py), [verify_star_gradient.py](checks/verify_star_gradient.py) |
| `overlap` | [Overlapping stars](../latex/papers/EA_overlapping_stars.tex). The Hermite cutoff is 1.0539 times the graph distance. The angular sum uses 0.5672. | [verify_overlap.py](checks/verify_overlap.py), [stars_check_angular.py](checks/stars_check_angular.py) |
| `chains` | [Diagonal cuts, Section 2](../latex/papers/EA_diagonal_stars.tex). Finite examples of the allocation of excess degrees. | [diag_chains.py](checks/diag_chains.py) |
| `diagonal` | [Diagonal cuts, Sections 3 and 4](../latex/papers/EA_diagonal_stars.tex). The two polynomial tests, 115 parameter intervals and angular sum enter the cutoff 1.066 and the half-level bound 0.5635. | [verify_diagonal_stars.py](checks/verify_diagonal_stars.py) |
| `angle` | Independent integer evaluation of the diagonal-star angular sum using the same parameter table. | [diagonal_check.py](checks/diagonal_check.py) |
| `reverse` | Reverse-order Hermite transforms followed by a comparison of all 64 penalties in each parameter interval. | [independent_diag.py](checks/independent_diag.py), [diagonal_recheck.py](checks/diagonal_recheck.py) |

## Numerical diagnostics and data

Use the [recorded package versions](requirements.txt) with Python 3.12 to run the optional diagnostics or reproduce the experimental tables.

```sh
python3 -m pip install -r verification/requirements.txt
python3 verification/verify_all.py --diagnostics
python3 verification/verify_all.py --tables
```

The five optional programs include floating-point diagnostics. Some report discrepancies for inspection. A successful run alone does not certify these inequalities.

- The `graphs` group checks the [two-by-three rectangle](checks/round2_check_small_graph.py) and [finite cuts, correction costs and cycle reconstructions](checks/r14_checks.py).
- The `pressure` group examines [single-bond and plaquette expansions](checks/cycle_sanity.py), [the coupled trial](checks/check_coupled_trial.py) and [tilted identities for two spins](checks/check_tilted_identities.py). See the [coupled recursions](../latex/papers/EA_coupled_trial.tex) and [finite Parisi upper bound](../latex/papers/EA_finite_Parisi_upper.tex).

The last command reads the four compressed datasets in a temporary copy and compares five CSV tables and nine LaTeX inputs byte for byte. Numerical library versions and platform differences can affect the last digits. The [experimental report](../volumes/EA_window_experiment.pdf) explains the sampling scheme and statistical bounds. See the [data dictionary and build instructions](experiment/README.md) for the C++ solver, independent checks on small squares and commands to regenerate samples. The experiment concerns finite sizes only.


## Checks for this edition

All 11 default programs and the five optional diagnostics ran to completion. The four data archives reproduced the five CSV tables and nine LaTeX inputs exactly. The solver passed 17,560 small instances. The all-pairs verifier reproduced 1,090 stored Gaussian pairs across seven sizes, covering 15,260 optimizations. The full Monte Carlo samples were taken from the archived runs. These checks cover the calculations described above. Independent review of the mathematical reductions is still needed.
