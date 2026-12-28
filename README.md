# A uniform gap above half entropy and the spectral window transition on hyperbolic surfaces

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Results

Fix a closed surface of curvature $-1$. Write $P=\sqrt{-\Delta_g}$, $L=\log R$ and $G=2^{-238}$. Entropy is in nats for the time-one map of the unit-speed geodesic flow. The constants below are independent of the surface. The proof gives no effective frequency threshold.

**Theorem 1** bounds the minimum eigenvalue of the average of the conjugates of $H_R(a)$ over the center interval $[L,3L]$ from below by $2G$ in the limit inferior. The same band vector is tested at all centers. Every fixed span $SL$ with $S>1$ has a positive gain depending on $S$. Equation (O4) shows the obstruction to a gain uniform over codes when $S\le1$.

**Theorem 2** gives $h_\mu(g^1)\ge 1/2+G$ for every probability limit of normalized Laplace eigenfunctions, including arbitrary vectors in multiple eigenspaces at a single eigenfrequency. The estimate also holds for windows of width $o(1/L)$.

**Theorem 3** concerns exact spectral support for $P$. Let $\mathcal H_M(b)$ be the infimum of limiting entropies over normalized states in $[R-b/L,R+b/L]$, with centers allowed to vary. For every fixed $b\ge0$,

$$
\mathcal H_M(b)\ge \max\{1/2+G-2b^2/3,\ 2^{-135(1+b)}\}.
$$

For $b\ge10$ the upper bound is $3\cdot 4^{-\lfloor b/10\rfloor}$. The exponential rates need not be optimal. When $b(R)\to\infty$, selected centers admit a sequence converging to the probability on one oriented closed geodesic. The actual widths may still tend to zero.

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

A successful run reports 92,076 exact finite checks in 51 groups. These include rational tests of the powers and constants, hyperbolic coordinate identities, small graph and path examples, interpolation and filtering inequalities, a finite Plancherel identity, and matrix examples for the trace recursion. The count includes repeated parameter cases. The program does not certify the analytic estimates, limiting operations or entropy theorems.

The manuscript contains its bibliography. The license is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
