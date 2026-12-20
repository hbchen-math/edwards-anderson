# The Edwards–Anderson Spin Glass

The goal of this repository is to build a library of mathematical results and proofs on the Edwards–Anderson spin glass. Two questions guide the collection. When does a short-range spin glass have the same overlap array as the Sherrington–Kirkpatrick model? How much must we perturb the bonds of a two-dimensional spin glass to change the ground state on a macroscopic scale?

The [overview paper](volumes/EA_overview.pdf) states selected results and points to their proofs in the [33 volumes](#finding-a-proof). The [paper index](INDEX.md) links each paper to its first page and LaTeX source.

The development of this library involved extensive use of AI. The papers are research drafts and their proofs still need independent human verification. Readers are welcome to check the arguments, develop them further and write self-contained accounts. Please report errors or gaps through GitHub Issues, giving the volume, paper and theorem or equation number.

If you draw on a result, argument or program from this library, a citation to *The Edwards–Anderson Spin Glass* would be appreciated. Please include a link to the version used and cite the original sources where appropriate.

## Where to start

The [last five sections of the overview](volumes/EA_overview.pdf#page=8) describe Volumes XXIII–XXXIII. The earlier volumes retain their numbering. Three questions give a short route through the new papers.

- **How large can a torus be?** The [gradient estimate](volumes/EA_spatial_gradients.pdf#page=3) gives the SK overlap array for maximum side length $O(d^{3/2-\epsilon})$ in the Gaussian field regime below. On [sufficiently elongated tori](volumes/EA_mean_field.pdf#page=77), the volume overlap can concentrate even when the local overlap has a nonconstant limit.
- **How much can a few spins tell us?** At zero field [one well-chosen spin](volumes/EA_pinning.pdf#page=2) selects the local overlap sign. At low temperature, [a sparse deterministic set of spins](volumes/EA_pinning.pdf#page=49) gives conditional means satisfying the Thouless–Anderson–Palmer (TAP) equations in spatial mean square.
- **Does a small change of geometry matter?** A [free strip of fixed width](volumes/EA_planar_interfaces.pdf#page=2) has a half level of order inverse length squared. On an $N$ by $N$ square one can [delete a matching of at most $4N$ bonds](volumes/EA_graph_noise.pdf#page=5) and get an upper bound of order $\log^2 N/N^2$. Whether the half level is $o(1/N)$ on the **intact Gaussian square** remains open here.

## Selected results

The numbers in the middle column refer to the [overview](volumes/EA_overview.pdf). The last column links to the corresponding papers. **CA** marks a result that uses computer-assisted inequalities. The numerical experiments are separate from the proofs.

### High dimension and general graphs

On a product of $d$ cycles of lengths $L_i\ge 3$, the centered Gaussian coefficients of the edge products in the Gibbs exponent have variance $\beta^2/(2d)$. The site fields have law $N(h,v)$. All inputs are independent. In the first three rows $\beta,v>0$ are fixed, $\lvert h\rvert\le 4\sqrt v/3$ and $\epsilon>0$ is fixed. The earlier equal-side results in Sections 1 and 2 use $h^2\le v$ and an exponent $\kappa>0$ depending on the parameters.

| Result | Overview | Proof |
|---|---|---|
| If $\max_i L_i=O(d^{3/2-\epsilon})$, the full overlap array converges to the SK cascade, jointly with spin and field observations at finitely many prescribed sites. | [Theorem 8.1](volumes/EA_overview.pdf#page=8) | [XXIII.1](volumes/EA_spatial_gradients.pdf#page=3), [XXV.1](volumes/EA_spatial_estimates.pdf#page=2) |
| On longer tori, the same limit holds for deterministic diffuse weights in windows of maximum circular coordinate diameter $d^{3/2-\epsilon}$. For equal sides, circular Euclidean diameter $d^{2-\epsilon}$ suffices. | [Theorem 8.1](volumes/EA_overview.pdf#page=8) | [XXIII.1](volumes/EA_spatial_gradients.pdf#page=5) |
| If one side is sufficiently long compared with its cross section, the volume overlap concentrates at the mean of the Parisi measure. | [Section 8](volumes/EA_overview.pdf#page=8) | [XXIV.13](volumes/EA_mean_field.pdf#page=77) |
| For equal sides $3\le L\le d^\kappa$, the full overlap array of ordinary Gibbs replicas converges as $d\to\infty$ to the SK Ruelle probability cascade. | [Theorem 1.1](volumes/EA_overview.pdf#page=1) | [I.1](volumes/EA_torus_overlaps.pdf#page=3) |
| For arbitrary equal sides and $h^2\le v$, the same limit holds for deterministic probability weights supported in a ball of graph radius $d^{1+\kappa}$ if the largest weight tends to zero. | [Theorem 1.1](volumes/EA_overview.pdf#page=1) | [I.2](volumes/EA_torus_overlaps.pdf#page=8) |
| For $3\le L\le d^\kappa$ and $h^2\le v$, bond resampling and Gaussian rotation have the same squared-overlap response at correlation deficit $t/(\beta^2 L^d)$. Its integrated excess depends only on the mass of the lowest Parisi atom. | [Theorem 2.1](volumes/EA_overview.pdf#page=2) | [I.1](volumes/EA_torus_overlaps.pdf#page=6), [II.2](volumes/EA_cascade_response.pdf#page=10) |
| For Gaussian interactions with mean incident variance tending to one before temperature scaling, one pressure test at a small nonzero constant field characterizes convergence to the SK pressure at all temperatures and fields. | [Theorem 3.1](volumes/EA_overview.pdf#page=3) | [IV.1](volumes/EA_local_cascade.pdf#page=2), [VI.2](volumes/EA_activation_pressure.pdf#page=7) |
| On every simple $D$-regular graph with edge variance $1/D$ before temperature scaling, the pressure error is $O(D^{-1/5})$ on bounded parameter sets. | [Theorem 3.2](volumes/EA_overview.pdf#page=3) | [V.8](volumes/EA_signed_arrays.pdf#page=54) |
| Under the row variance and Lindeberg hypotheses, the neighborhood overlap array converges to the SK cascade in a nonzero field. At zero field the limit has one independent fair sign per replica. | [Theorem 4.1](volumes/EA_overview.pdf#page=4) | [IV.2](volumes/EA_local_cascade.pdf#page=9), [V.1](volumes/EA_signed_arrays.pdf#page=2), [V.2](volumes/EA_signed_arrays.pdf#page=12) |
| At zero field, signed neighborhood overlaps agree in mean square over graph distances $d^{o(1)}$. One disorder-dependent pin selects the nonnegative local cascade. | [Section 9](volumes/EA_overview.pdf#page=9) | [XXVII.1](volumes/EA_zero_field.pdf#page=2), [XXVIII.1](volumes/EA_pinning.pdf#page=2) |
| At zero field and $\beta>1$, observing at most $n e^{-c_0 d}$ spins in a sample of size $n$ suffices for the TAP law and optimal prediction among observations of sublinear conditional mutual information. | [Theorem 9.2](volumes/EA_overview.pdf#page=9) | [XXVIII.7](volumes/EA_pinning.pdf#page=49), [XXVIII.8](volumes/EA_pinning.pdf#page=58) |
| On diffuse Gaussian variance graphs in a nonzero field, the de Almeida–Thouless condition characterizes concentration of the neighborhood overlap, including equality. | [Theorem 4.2](volumes/EA_overview.pdf#page=4) | [VII.1](volumes/EA_local_AT_transition.pdf#page=4) |
| The centered log partition functions of finitely many systems in Gaussian random fields have a joint Gaussian limit on the square-root volume scale, including at common disorder. | [Theorem 5.1](volumes/EA_overview.pdf#page=5) | [XI.1](volumes/EA_overlap_and_fluctuations.pdf#page=3) |
| In zero-field free boxes with $D=2d$ and $\beta^2=1+3/D+t/D^2$, the susceptibility regimes separate at $t=43/3$ as $d\to\infty$. | [Theorem 5.2](volumes/EA_overview.pdf#page=5) | [XIV.1](volumes/EA_high_dimension.pdf#page=9), [XIV.5](volumes/EA_high_dimension.pdf#page=76) |
| For fixed $T=t-43/3>0$, the first box side with susceptibility at least $D^2$ is asymptotic to $\pi D/\sqrt{2T}$. | [Corollary 5.3](volumes/EA_overview.pdf#page=5) | [XIV.8](volumes/EA_high_dimension.pdf#page=115) |

The local and global laws have different hypotheses. The zero-field local argument uses an SK support result cited in [V.1](volumes/EA_signed_arrays.pdf#page=3). At low temperature the ordinary global overlap law on homogeneous tori remains open here at zero field, in a deterministic field and for unrestricted growth of the side length. The susceptibility estimates leave the transition at fixed lattice dimension open.

### Two dimensions

In a free square at zero temperature and zero field, let $Q_W$ be the site overlap of ground states in a window of side $r$ for two Gaussian bond arrays of correlation $1-p$. The level $p_a$ is defined by

$$
\frac{\mathbb E Q_W^2-r^{-2}}{1-r^{-2}}=a,\qquad 0<a<1.
$$

| Result | Overview | Proof |
|---|---|---|
| For standard Gaussian bonds, the limsup of $r p_{1/2}$ is strictly below $0.5635$, uniformly in the ambient square and the placement of the window. **CA** | [Theorem 6.1](volumes/EA_overview.pdf#page=6) | [XVI.2](volumes/EA_square_paths.pdf#page=9) |
| On the infinite square lattice, stationary joint laws of Gaussian bonds and a ground-state bond field share a conditional kernel supported on at most three bond configurations. | [Theorem 6.2](volumes/EA_overview.pdf#page=6) | [XVII.2](volumes/EA_square_and_strips.pdf#page=12) |
| When $rp^{7/2}/(1+\log r)^4\to\infty$, a statistic of the overlap field gives a conditional central limit theorem at any common temperature, including zero. | [Theorem 6.3](volumes/EA_overview.pdf#page=6) | [XXII.1](volumes/EA_planar_studies.pdf#page=3) |
| Counts of weak bonds whose individual sign reversal changes a spin product give a sufficient condition for $rp_{1/2}\to0$. The required bound on these counts remains open. | [Theorem 7.1](volumes/EA_overview.pdf#page=7) | [XV.2](volumes/EA_planar_couplings.pdf#page=18) |
| For two families of bond distributions that vary with the window size, $rp_a\to0$ at every fixed level. | [Theorem 7.2](volumes/EA_overview.pdf#page=7) | [XV.5](volumes/EA_planar_couplings.pdf#page=43), [XV.6](volumes/EA_planar_couplings.pdf#page=49) |
| On a prescribed connected network with a growing number of bonds, the expected maximum fraction of changed bond products among all competitors of bounded loss tends to zero. | [Theorem 10.1](volumes/EA_overview.pdf#page=10) | [XXX.2](volumes/EA_network_stability.pdf#page=10) |
| A coupling on the cone of nonnegative cut sums gives a necessary and sufficient condition for $rp_a\to0$. Existence at the required distance is open. | [Theorem 10.2](volumes/EA_overview.pdf#page=10) | [XXIX.5](volumes/EA_planar_transport.pdf#page=24) |

For **ordinary Gaussian bonds**, the question whether $rp_{1/2}\to0$ remains open. The stationary result concerns a joint law and leaves uniqueness of a ground-state pair open.

### Strips and other graphs

Here the bonds are independent standard Gaussians. The averaged level is defined by first averaging the spin-product correlation over uniform distinct probes and then solving for the level.

| Result | Overview | Proof |
|---|---|---|
| On a free $N$ by $w$ strip with $1\le w\le N$, the averaged half level is at most $Ce^{Cw}/N^2$. Under a stronger width restriction, the limiting response for a pair under rescaled angular noise is $e^{-t}$. | [Section 11](volumes/EA_overview.pdf#page=11) | [XXXI.1](volumes/EA_planar_interfaces.pdf#page=2), [XXXI.2](volumes/EA_planar_interfaces.pdf#page=8) |
| Two walls with staggered openings give an averaged half level $O(\log^2 N/N^2)$ while changing every distance in the square by at most $O(N/\log N)$. Adding one bond can move the half level of a prescribed pair in either direction. | [Theorem 12.1](volumes/EA_overview.pdf#page=12) | [XXXIII.1](volumes/EA_graph_noise.pdf#page=5), [XXXIII.3](volumes/EA_graph_noise.pdf#page=13) |
| On hierarchical diamonds, each pair at graph distance $\ell$ has half level at most $C\ell^{-\alpha}$ for a universal $\alpha>1$. | [Section 12](volumes/EA_overview.pdf#page=12) | [XXXIII.5](volumes/EA_graph_noise.pdf#page=27) |

## Finding a proof

The [paper index](INDEX.md) covers 315 distinct papers in 2,400 volume pages. Twelve papers appear in two volumes to keep the arguments together. For example, I.11 and IV.4 share the source [EA_local_RPC.tex](latex/papers/EA_local_RPC.tex). Numbers printed inside a paper are local to that paper. The tables of contents and links in the index use PDF page numbers.

For the spatial range, read [XXIII.1](volumes/EA_spatial_gradients.pdf#page=2) through [XXIII.4](volumes/EA_spatial_gradients.pdf#page=22). The first paper derives the displacement estimate. The next three explain the gradient bound, the frequency of rare profiles and the order of two profiles that share a replica.

Keep the overview and all volumes together for the links between PDFs to work. Some browser viewers disable these links. The printed references and the index give the same locations.

<details>
<summary>Contents of the 33 volumes</summary>

| Volume | Subject | Pages |
|---|---|---:|
| I | [The SK array on product tori](volumes/EA_torus_overlaps.pdf) | 72 |
| II | [Disorder chaos at inverse volume](volumes/EA_cascade_response.pdf) | 32 |
| III | [Variance profiles and overlap signs](volumes/EA_variance_and_signs.pdf) | 22 |
| IV | [Local overlap arrays and mean-field behavior](volumes/EA_local_cascade.pdf) | 62 |
| V | [The signed overlap array at zero field](volumes/EA_signed_arrays.pdf) | 61 |
| VI | [The SK pressure on general graphs](volumes/EA_activation_pressure.pdf) | 55 |
| VII | [The local AT transition](volumes/EA_local_AT_transition.pdf) | 100 |
| VIII | [The scale and profile of disorder chaos](volumes/EA_disorder_chaos.pdf) | 44 |
| IX | [Temperature chaos and spatial correlations](volumes/EA_temperature_chaos.pdf) | 75 |
| X | [Global overlaps and replica coupling](volumes/EA_overlap_selection.pdf) | 62 |
| XI | [Overlaps and fluctuations on diffuse graphs](volumes/EA_overlap_and_fluctuations.pdf) | 119 |
| XII | [Predicting spins from the disorder](volumes/EA_tree_prediction.pdf) | 26 |
| XIII | [Tests of mean-field behavior in growing dimension](volumes/EA_mean_field_tests.pdf) | 111 |
| XIV | [Susceptibility and critical length in growing dimension](volumes/EA_high_dimension.pdf) | 159 |
| XV | [Couplings and planar obstructions](volumes/EA_planar_couplings.pdf) | 53 |
| XVI | [Free planar squares](volumes/EA_square_paths.pdf) | 32 |
| XVII | [Gaussian perturbations in squares and strips](volumes/EA_square_and_strips.pdf) | 43 |
| XVIII | [Planar excitations and Gaussian perturbations](volumes/EA_planar_excitations.pdf) | 36 |
| XIX | [Ground-state overlap thresholds in the plane](volumes/EA_planar_cuts.pdf) | 15 |
| XX | [Ground-state chaos in a square](volumes/EA_square_crossover.pdf) | 61 |
| XXI | [Placement of windows in the planar model](volumes/EA_planar_window_scans.pdf) | 54 |
| XXII | [Overlap and interfaces in free squares](volumes/EA_planar_studies.pdf) | 247 |
| XXIII | [Spatial gradients and the mean-field range](volumes/EA_spatial_gradients.pdf) | 71 |
| XXIV | [Mean-field behavior beyond linear side length](volumes/EA_mean_field.pdf) | 80 |
| XXV | [Path estimates and Gaussian fields](volumes/EA_spatial_estimates.pdf) | 88 |
| XXVI | [Marked overlap arrays](volumes/EA_marked_arrays.pdf) | 97 |
| XXVII | [Signed overlaps at zero field](volumes/EA_zero_field.pdf) | 78 |
| XXVIII | [Conditioning, reconstruction and the TAP law](volumes/EA_pinning.pdf) | 91 |
| XXIX | [Planar ground states and short couplings](volumes/EA_planar_transport.pdf) | 56 |
| XXX | [Stability on a prescribed network](volumes/EA_network_stability.pdf) | 68 |
| XXXI | [Strips, planar interfaces and critical cuts](volumes/EA_planar_interfaces.pdf) | 79 |
| XXXII | [What a boundary score must retain](volumes/EA_planar_information.pdf) | 83 |
| XXXIII | [Disorder chaos beyond square boxes](volumes/EA_graph_noise.pdf) | 68 |

</details>

## LaTeX sources and computations

The [build guide](latex/README.md) explains how to compile the [overview](latex/overview/EA_overview.tex), the [papers](latex/papers) and the [supplementary sources](latex/inputs). The [notes on planar ground states](latex/PLANAR_NOTES.md) identify earlier inputs, including statements for which the complete proof was unavailable.

The [verification guide](verification/README.md) links the finite calculations to the proofs. To check the short chains and the angular sum in the planar half-overlap estimate, run the following from the repository root with Python 3.10 or later.

```sh
python3 verification/verify_all.py --quick
```

The [experiment report](volumes/EA_window_experiment.pdf) describes the free-square simulations. The [experiment directory](verification/experiment) contains the C++ solver, the four compressed datasets and the scripts for regenerating the tables. The [reflection tests](verification/planar/README.md) include 276 archived batches and a check of the four tables in [XXIX.2](volumes/EA_planar_transport.pdf#page=6). The [graph examples](verification/graph/check_examples.py) check five finite geometries and the inequalities used in the one-bond examples. These experiments and examples give no asymptotic exponent.

To verify the files in this edition, run `shasum -a 256 -c SHA256SUMS` from the repository root.

---

[Hong-Bin Chen](https://hbchen-math.github.io/) initiated this project and welcomes collaboration on the proofs and open questions.
