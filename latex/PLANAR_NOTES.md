# Notes on planar ground states

Several papers cite earlier statements by letter and number. This note preserves those identifiers and records the hypotheses needed to interpret them. It gives references to the arguments available in this collection. Some earlier proofs, in particular the full proof of S13, are absent. Treat those statements as inputs wherever a paper invokes them.

## The square and the overlap

On the free nearest-neighbor square of side $L$, take independent standard Gaussian bond arrays $J,Z$ and let $K=J\cos\theta+Z\sin\theta$, where $\rho=\cos\theta=1-p$ and $0\le p\le1$. In each environment maximize the sum of the couplings times the products of adjacent spins. Let $\sigma,\tau$ be the two maximizers. For a square $W$ of side $r\ge2$ put

$$
Q=r^{-2}\sum_{x\in W}\sigma_x\tau_x,\qquad
C_W(p)=\frac{\mathbb E Q^2-r^{-2}}{1-r^{-2}},\qquad
C_W(p_a)=a,\quad 0<a<1.
$$

Write $m=2L(L-1)$ and $b=2r(r-1)$ for the numbers of bonds in the box and window.

**F1–F2 and C1–C2.** The maximizing bond configuration is almost surely unique. For distinct sites $x,y$, the spin product $f_{xy}=\sigma_x\sigma_y$ is invariant under global spin reversal. Under the probability law given by the squared orthonormal Hermite coefficients of $f_{xy}$, let $N$ be the total degree. Gauge symmetry forces the edges of odd multiplicity to join $x$ to $y$. Thus $N\ge d$, their graph distance, and the pair correlation equals $\mathbb E[\rho^N]\le\rho^d$. Averaging over ordered distinct pairs gives strict decrease of $C_W$ and the upper bound $4(1-p)/((r^2-1)p^2)$ for $p>0$. See [Cut transfer](papers/EA_cut_transfer.tex).

**C3, C5 and C6.** C3 gives a further factor $(d+1)^{-(1-\rho^2)/(8\pi)}$ in the pair bound. C5 gives exponentially small probability of $N\le(1+\delta)d$ for a universal $\delta>0$. C6 gives a corresponding estimate conditional on the odd set, with its cardinality in place of $d$ and a possibly different constant. See [Even degrees](papers/EA_even_degrees.tex) and [Diagonal stars](papers/EA_diagonal_stars.tex) for refinements.

**C4 is conditional.** The earlier inverse-cubic prediction for bounded $L/r$ requires a positive limiting gap seminorm. S13 excludes this premise in the Gaussian square.

## Stationary laws and boundary conditions

**J27 and J33–J34.** [Transfer and entropy, Appendix A](papers/EA_transfer_entropy.tex) gives an argument that all translation-invariant joint laws of the Gaussian disorder and a ground-state bond field have the same conditional kernel $\kappa_J$, supported on at most three bond fields. The earlier statements also specify equal weights on a deterministic number of atoms. Several later arguments use this extra information. The support bound concerns the stationary joint law. Uniqueness of a ground-state pair remains open here.

**J23.** Even if boundary assignments depend on both disorders, the maximum absolute site overlap in the square tends to zero when $p\sqrt r\to\infty$. The earlier exponential estimate for $p\sqrt r\ge\lambda>0$ required an additional discrepancy hypothesis. [Transfer and entropy, Section 4](papers/EA_transfer_entropy.tex) gives an argument for this range using the stationary entropy condition from Appendix A.

**J28 and J36–J38.** At fixed positive deficit the two limiting bond fields seen from a uniformly sampled window site are conditionally independent draws from $\kappa_J$ and $\kappa_K$. As the deficit tends to zero, the earlier description of local limits allows a mixture of a repeated sample and two conditionally independent samples at common disorder. The mean bond discrepancy calibrates the mixture when there is more than one atom. These local statements leave possible cancellations between signs in neighboring windows. See the explicit hypotheses in [Fourfold disagreements](papers/EA_fourfold.tex).

## Stability and angular estimates

**E20, S10 and S13.** Let $D_{xy}$ be the right density at zero of half the absolute difference between the best scores with $f_{xy}=1$ and $f_{xy}=-1$. E20 records that the density is decreasing. Put $\overline D=r^{-4}\sum_{x,y\in W,\,x\ne y}D_{xy}$. S13 records the following limits uniformly in the ambient side and placement as $r\to\infty$, for every nonempty compact $A\subset(0,1)$.

$$
\overline D/r\to0,\qquad C_W(p)\to1\quad\text{if }pmr=O(1),\qquad
\inf_{a\in A}mr p_a\to\infty.
$$

The stationary version in S10 uses the spatial mean limit $d_{\ast}(v)$ of $D_{x,x+v}$ at fixed displacement, with $d_{\ast}(k e_i)/k\to0$ along either axis. [Finite stability](papers/EA_finite_stability.tex) separates its finite inequality from the stationary assumptions (H1) and (H2).

**S3, S7, S9 and E92.** At most $14/v^2$ dyadic sides in a fixed box admit a placement where the initial angular slope of $1-\mathbb E Q^2$ exceeds $v\sqrt{mb/r}/\pi$. With $s$ perturbed bonds, the error of the linear approximation to a pair loss is $O((\theta\sqrt{sd})^{4/3})$. For $s\ge d$ one can replace $d$ by $D_{xy}$ up to a constant. E92 bounds the error by a constant times $\theta^2 s$ times the sum of Gaussian hyperplane measures of separating facets divided individually by the square roots of their cut lengths. See [Angular error, Sections 1–3](papers/EA_angular_error_v5.tex).

**E57 and E84.** In the high-degree tail the relative Hermite multiplicities test like the uniform bond measure of a single crossing cut sampled by Gaussian facet area. The independent radial variable has tail $v^{-1/2}$ for $v\ge1$. [Angular error, Sections 6–8](papers/EA_angular_error_v5.tex) gives this description above cutoffs much larger than $m^{3/2}$. It also compares noise on an independent Bernoulli mask of fixed density $u>0$ with noise on every bond. Their mean window losses have ratio tending to $\sqrt u$ when $r\to\infty$ and $0<\theta=o(m^{-3/4})$.

## Cuts and near maximizers

**E29, E48 and E62.** On $k$ fixed bonds the expected number of patterns achievable within score deficit $2t$ is at most $(2\Phi(t))^k$, where $\Phi$ is the standard Gaussian distribution function. The joint density of their half-gaps restricted to distinct critical cuts is bounded by $(2/\pi)^{k/2}$ given the remaining disorder. A bond's critical cut compares the two optimizers with opposite products there. E48's proposed factorization at typical roots away from coincident cuts is **conditional**. E62 gives a finite two-bond bound of $4\phi(0)^2tu$ for a common cut of half-cost at most $t$ and an individual alternative of cost at most $u$, where $\phi=\Phi'$. See [Annular interactions](papers/EA_annular_interactions.tex).

**E33 and E83.** Reflection across the first tie encountered on weakening a fixed set of bonds pairs environments and gives a lower estimate for the true perturbation loss. For a fixed list of tested bonds the first angular coefficient in the joint mark probability comes from facets containing all the tested bonds. One- and two-bond mark probabilities give a positive semidefinite second moment matrix. See [Critical cut sizes](papers/EA_critical_size_budget.tex).

**E60, E75 and E87.** Conditional on both winners, the work on disjoint complete cuts of their disagreement, normalized by the square root of twice the total correlation deficit on each cut, dominates independent standard half-normal variables. Conditional on reversal of a pair at distance $d$, the probability of a separating minimal subcut of diameter at most $h$ is at most $Ch^{3/2}/\sqrt{\min(d,1/p)}$. See [Surviving neighborhoods, Section 6](papers/EA_surviving_neighborhood.tex) for the corresponding size estimate. E75 gives an affine approximation in the expected bond discrepancy for the occurrence probability of a fixed mask of $k$ disjoint complete cuts divided by $\theta^k$. [Fourfold disagreements, Section 7](papers/EA_fourfold.tex) explains why the four edges of a plaquette require a separate argument.

**M2 and J35.** At $r^2\theta\to\lambda>0$ the earlier microscopic limit for $L=o(r^{3/2})$ gives independent Poisson counts of finite droplets by shape and a compound Poisson limit for the minority site count. This concerns the first changes. The scale for losing half of the normalized overlap remains open. See also [First excitations](inputs/EA_dimension_v14.tex).

**J51.** The minimum combined score deficit for a prescribed feasible signed overlap $q$, divided by $r^2$, has a deterministic limit $I(p,q)$, even and convex in $q$. The earlier estimate for the expected uniform error over feasible levels and the Gaussian rotation is $O(\sqrt{\log(2+r)}/r)$. See its use in [Site errors and low excitations](inputs/EA_square_v5.tex).

## Thresholds and observations of the perturbation

**E72 and E109.** If the response persists at Ornstein–Uhlenbeck time $b_0/r$ for fixed $b_0>0$, approximating odd threshold slices with a bounded number of steps incurs total squared error at least of order $r$. At an interior threshold, E109 counts bonds whose best reversing competitors separate the tested sites in both environments, with both half-gaps in $[u/2,u]$ for $0<u\le\sqrt{p_a}$. On reversal the marked bond belongs to the actual disagreement. See [Separated gaps](papers/EA_separated_gaps.tex) for the distinct fixed-gap regime.

**E107 and E112.** Given $J$, reveal the magnitudes of $Z$ and its cycle sign products on a deterministic set $S$. Thin the Hermite units independently with retention probability $2p-p^2$. The gain in squared prediction of $f_{xy}(K)$ is the probability that at least one unit survives, all survivors lie in $S$, and their incident counts are even at every vertex. E112 gives vanishing gain when $p\to0$ and $p\lvert S\rvert\to0$. [Marked degrees](papers/EA_marked_degrees.tex) proves the identity and extends this conclusion to $\lvert S\rvert=O(1/p)$ and beyond.
