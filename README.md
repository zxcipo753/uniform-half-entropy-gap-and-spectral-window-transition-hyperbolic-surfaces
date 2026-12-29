# A uniform gap above half entropy and the spectral window transition on hyperbolic surfaces

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [Source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The [archived manuscript and code](https://doi.org/10.5281/zenodo.25733171) are the original release, v1.0.0. This revision is v1.0.1.

## Results

Fix a closed surface of curvature $-1$. Write $P=\sqrt{-\Delta_g}$, $L=\log R$ and $G=2^{-238}$. Entropy is in nats for the time-one map of the unit-speed geodesic flow. The constants below are independent of the surface. The proof gives no effective frequency threshold.

**Theorem 1** tests the same vector at all observation centers. On the full unit band $[R,R+1]$, fix $S>0$ and take the centers in an interval of length $S\log R$. The inner integral in (2) has mass two. The outer average in (4) has mass one. For each fixed code, take the minimum eigenvalue after averaging, then the limit inferior as $R\to\infty$. The infimum of these values over codes is positive exactly when $S>1$. For example, the interval $[L,3L]$ gives a lower bound $2G$. The span $L+1$ still gives infimum zero. The lower bound for $S>1$ also holds on nonempty subbands, whereas the obstruction (O4) uses the whole unit band.

**Theorem 2** gives $h_\mu(g^1)\ge 1/2+G$ for semiclassical limits of normalized eigenfunctions with $Pv_R=Rv_R$, $R\to\infty$ and $h=1/R$. Every unit vector in a multiple eigenspace is allowed. The estimate extends to $\|(P-R)v_R\|=o(1/L)$, hence to energy residuals $\|(-h^2\Delta_g-1)v_R\|=o(h/L)$ and to frequency windows of radius $o(1/L)$. A fixed $O(1/L)$ frequency residual gives no such control of higher spectral moments.

**Theorem 3** concerns exact spectral support for $P$. Let $\mathcal H_M(b)$ be the infimum of limiting entropies over normalized states in $[R-b/L,R+b/L]$, with centers allowed to vary. For every fixed $b\ge0$,

$$
\mathcal H_M(b)\ge \max\{1/2+G-2b^2/3,\ 2^{-135(1+b)}\}.
$$

For $b\ge10$ the upper bound is $3\cdot 4^{-\lfloor b/10\rfloor}$. When $b(R)\to\infty$, selected centers admit a sequence converging to the probability on one oriented closed geodesic. The actual widths may still tend to zero.

Sections 9 and 10 refine these estimates. The limit inferior of $-\log\mathcal H_M(b)/b$ as $b\to\infty$ is at least $1$, and the limit superior is at most $2e\log(4e)$. The exact rate remains open.

## Relation to earlier results

The [Cohen–Dyatlov announcement](https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces) states a universal positive improvement over half entropy for eigenfunctions. Their [nonlinear uncertainty principle](https://arxiv.org/abs/2610.37549) motivates the fourth-moment argument. The present proof gives an explicit surface-independent constant and a threshold for averages on the entire unit band.

Section 1.2 derives both exponential orders from earlier work. The high moments used to prove [(1.4a) in WP1](https://doi.org/10.5281/zenodo.25673162) give an upper bound after projection. [Theorem B and the estimate following (8) in WP2](https://doi.org/10.5281/zenodo.25673796) give the lower bound by entropy affinity. [Eswarathasan–Nonnenmacher, Proposition 1.5](https://doi.org/10.5802/aif.3137) already implies $\mathcal H_M(b)\le(\pi/b)^2$ for $b>\pi$ and full concentration for diverging scaled widths. The proofs in Sections 9 and 10 use interpolation and orbit packets independently of these deductions.

## Reading guide

| Sections | Main argument |
| --- | --- |
| 2–3 | Transport to the forward and backward endpoints, then count angular cells using the cost of a word. |
| 4–5 | Exclude simultaneous near-equality by comparing the projections of pairs from two fixed input intervals. |
| 6–7 | Sample the observation centers by their local cost and bound the exceptional starts separately for each sign. |
| 8 | Pass to eigenfunctions and narrow windows. Normalize the boundary matrix in (44) and estimate repeated projected returns in (48a). |
| 9–10 | Interpolate the translated vector on one data space, then filter an orbit packet to select windows with small entropy. |
| 11 | Separate the measured return estimates from the single-time trace problem. |

Equation (48a) bounds the unnormalized squared Hilbert–Schmidt norm in expectation **with intermediate projections**. The paper leaves open a power saving for the original single-time trace beyond $L$, exclusion of all positive periodic mass for eigenfunction limits, and full Rudnick–Sarnak quantum unique ergodicity.

## Finite verification

Run the following command from the repository directory with Python 3.9 or later. The program uses the standard library, runs deterministically and requires no network access or data files.

~~~sh
python3 verify.py
~~~

A successful run reports **128,217 exact finite checks in 57 groups**. The program checks the column bound using rational parameters and explicit graphs. On all $3^7$ seven-cell paths with slopes in $\{0,1/2,1\}$, it compares translated integrals with Stieltjes integrals in both directions and a forward search for exceptional starts with a backward minimum calculation. Other checks cover hyperbolic coordinates, the spectral tail estimates on discrete examples, interpolation constants, a finite Plancherel identity and the trace recursion.

The count includes repeated parameter cases. The projection lemma, passage to limiting path laws, continuous filter estimates and entropy theorems rely on the analytic proofs in the manuscript.

The manuscript contains its bibliography. The license is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
