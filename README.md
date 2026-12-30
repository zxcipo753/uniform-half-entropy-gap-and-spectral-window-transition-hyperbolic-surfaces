# A uniform gap above half entropy and the spectral window transition on hyperbolic surfaces

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

This source revision is **1.1.0-rc.1**, a local release candidate. The [first release](https://doi.org/10.5281/zenodo.25733171) and [version 1.0.1](https://doi.org/10.5281/zenodo.25735171) contain the earlier PDFs. The source includes its bibliography. No PDF of the revised text is included here.

## Results

Fix a closed surface of curvature $-1$. Write $P=\sqrt{-\Delta_g}$ and $L=\log R$. Entropy is in nats for the time-one map of the unit-speed geodesic flow. The entropy gain $G>0$ is universal. Frequency thresholds may depend on the surface and the code.

**Theorem 1.** On the unit frequency band $[R,R+1]$, propagate one unit vector for time $(s+t)L$, with independent uniform $s\in[0,S]$ and $t\in[-1,1]$. Average its observations before taking a semiclassical limit. The infimum of the entropies of these limits is $(1+\Phi_M(S))/2$. For fixed $S>0$ it equals $1/2$ exactly when $S\le1$. At onset,

$$
\frac{4Gq^2}{1+q}\le \Phi_M(1+q)\le\frac{q^2}{4(1+q)}
\qquad(0<q\le1).
$$

In the operator formulation the inner integral has mass two. The outer average has mass one. Take the lowest eigenvalue **after averaging**, then the limit inferior in frequency, then the infimum over fixed codes. Equation (4a) identifies this quantity with twice the entropy excess. The lower bound applies to every sequence of nonempty subbands in $[R-1,R+1]$.

**Theorem 2.** Every semiclassical limit of normalized Laplace eigenfunctions with $Pv_R=Rv_R$ has entropy at least $1/2+G$. The same holds for unit vectors with $\|(P-R)v_R\|=o(1/L)$, in particular for exact spectral support in a window of radius $o(1/L)$. The effectiveness remark after the theorem gives the numerical value of $G$ and retains the original lower bound.

**Theorem 3.** Without time averaging, let $\mathcal H_M(b)$ be the entropy infimum over limits of unit vectors in $[R-b/L,R+b/L]$, allowing the centers to vary. For every fixed $b\ge0$,

$$
\mathcal H_M(b)\ge\max\left\{\frac12+G-\frac{b^2}{2},\ \frac12-\frac{2b^2}{\pi^2},\ \frac14 e^{-8\pi b/5}\right\}.
$$

For $b\ge2$ the upper bound is $6\pi e\sqrt{b-1}\,e^{-b}$. The fixed-width construction selects the centers. When $b(R)\to\infty$, any prescribed sequence of centers admits complete concentration on any prescribed oriented simple closed geodesic. The actual radii can tend to zero.

**Theorem 4.** At every finite hard width, a positive proportion of the ergodic components have entropy above any fixed threshold below $1/2+G$. On a connected surface every limit has full support. A flow-ergodic limit can be realized with radius $o(1/L)$ after allowing a change of centers. A bounded first-order residual alone does not give the hard spectral support used here.

**Theorem 5.** In the same hard windows the analogue $\Phi_{M,b}(1)$ is comparable to $(1+b)^{-2}$ with absolute constants. Section 11 gives joint bounds for $0\le S\le2$. On prescribed nonempty subbands of radii $d_R$ in $[R-1,R+1]$ and for positive spans $S_R$, the infimum of the limit inferior vanishes exactly when **one subsequence** has both $d_R L\to\infty$ and $(S_R-1)_+\to0$.

## Proof and context

| Sections | Argument |
| --- | --- |
| 2–3 | Read each endpoint separately, identify the entropy of averaged limits and count angular cells by the cost of a word. |
| 4–5 | Compare two input intervals with a common output interval. A quantitative projection estimate excludes near equality. |
| 6–7 | Sample two complementary pieces of the center interval against their local cost. Together they yield the quadratic lower bound at onset. |
| 8 | Bound the loss from narrow spectral support and distinguish compression before exponentiation from repeated measurements. |
| 9 | Bound relative entropy under translation of one measurement, then transfer estimates to time zero. |
| 10–11 | Localize a packet subspace in a prescribed band. Filtering and choosing the center give upper bounds. Positive paired observations give the matching critical order. |
| 12 | Delineate the remaining rate, periodic mass and single-time trace questions. |

The [Cohen–Dyatlov announcement](https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces) states a universal gain for eigenfunctions. Their [nonlinear uncertainty principle](https://arxiv.org/abs/2610.37549) motivates the fourth-moment argument. Section 1 compares the results with earlier work in the same frequency convention. The high moments in [WP1](https://doi.org/10.5281/zenodo.25673162) and the component weights in [WP2](https://doi.org/10.5281/zenodo.25673796) already imply exponential bounds. [Eswarathasan–Nonnenmacher, Proposition 1.5](https://doi.org/10.5802/aif.3137) implies full concentration for diverging scaled widths by projection. The proofs here are independent of those deductions. The full-support estimate uses [Dyatlov–Jin, Theorem 2](https://arxiv.org/abs/1705.05019).

Equation (48a) concerns the unnormalized squared Hilbert–Schmidt norm in expectation **with intermediate projections**. The unmeasured single-time trace beyond $L$ and full quantum unique ergodicity remain outside the conclusions.

## Finite verification

Run the following command with Python 3.9 or later from this directory.

~~~sh
python3 verify.py
~~~

A successful run reports **189,654 exact finite checks in 87 groups**. The program uses only the standard library and no external data. It compares two evaluations of translated integrals and exceptional starts on all $3^7$ seven-cell paths with slopes in $\{0,1/2,1\}$. Other checks cover graph counts, weighted time identities, spectral compression, interpolation, finite Fourier identities, span kernels and the projected trace recursion. The counts include repeated parameters and regression cases from earlier estimates. The continuum arguments and entropy theorems are proved analytically.

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
