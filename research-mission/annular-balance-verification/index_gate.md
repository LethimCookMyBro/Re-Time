# Finite affine null-index gate

This is a geometric falsifier for an individual candidate horizon generator, not a detector of a causal loop. Let a future null geodesic \(k=d\gamma/d\lambda\) have a pulse on \([a,b]\), with available affine margins \(L_-,L_+>0\), in a smooth four-dimensional geometry. Use a parallel transported orthonormal screen and write its tidal matrix as \({\cal R}_{AB}\) in the convention \(J''=-{\cal R}J\), \(\operatorname{tr}{\cal R}=R_{kk}\). For a parallel screen direction \(e\), endpoint-fixed transverse variations \(f e\) have index \(I_e=\int[(f')^2-f^2 e^T{\cal R}e]d\lambda\); achronality requires \(I_e\ge0\). Take \(f=1\) on \([a,b]\) and let it decrease linearly to zero at each outer endpoint. With null convergence on the tapers, a necessary condition is

\[
\int_a^b R_{kk}\,d\lambda\;\le\;2\left(L_-^{-1}+L_+^{-1}\right).
\]

The strictly negative trace test excludes achronality because at least one screen direction has negative index. If the tapers are exactly flat, the sharper directional test is \(\lambda_{\max}(\int_a^b{\cal R}\,d\lambda)\le L_-^{-1}+L_+^{-1}\); for general nonflat tapers use the full signed weighted matrix \(\int f^2{\cal R}\). Rescaling the common affine parameter rescales both sides equally. Past affine completeness allows \(L_-\to\infty\), so a positive trace integral \(A\) bounds the remaining achronal affine length by \(2/A\), provided null convergence holds on the enlarged margins. Neither past inextendibility nor long coordinate integration alone gives this limit. Under Einstein gravity with two distinct future null dust directions \(\ell_j\) and both densities positive, \(R_{kk}=8\pi\sum_j\rho_j(\ell_j\cdot k)^2>0\), since \(k\) cannot be parallel to both streams. This is not an energy-based exclusion of a ray in the central vacuum or one that co-propagates with the only occupied stream; use the signed screen test there. [Fewster–Kontou, Sec. 2.2, index-form method](https://doi.org/10.1088/1361-6382/ab685b) · [Galloway, Sec. 4, achronal null lines](https://arxiv.org/abs/math/9909158).

## Calibrated single-pp test

Use the archived exact single-pp metric \(ds^2=-du\,dv+|dX|^2+\varepsilon P(X)f(v)\,dv^2\) with \(f\) supported in \([0,1]\) and normalized to unit integral. The probe has \(v=\lambda\), \(X''=\varepsilon f\nabla P/2\), and \({\cal R}=-\varepsilon f\,\operatorname{Hess}P/2\) in the parallel screen represented by \(\partial_{X^i}+2(X^i)'\partial_u\). Both tapers are flat in this benchmark. Besides evaluating the index, propagate the point-origin Jacobi matrix: \(J(0)=I,\ J'(0)=I/L_-\) is the normalized result of flat propagation from the **point** \(v=-L_-\). Its post-pulse zero uses \(J=J(1)+(v-1)J'(1)\) and is independent of the previously archived initially parallel bundle's fold. The implementation checks the integrated trace against \(8\pi\varepsilon\int f\rho(X)\), the trajectory against the archived integrator, the Jacobi root under step-halving, and an exactly flat control.

| Probe | \(\varepsilon\) | \(L_-,L_+\) | \(\int R_{kk}\) | Sum of indices | Least directional index | Resolved point-conjugate \(v>1\) |
|---|---:|---:|---:|---:|---:|---:|
| Flat | 0 | 200, 100 | 0 | 0.03 | 0.015 | none |
| Annulus plus at \(X(0)=(2.394,0)\) | .006 | 200, 100 | .0797880618 | -.0497880618 | -.0579891692 | 15.2962690951 |
| Annulus minus, same launch | .006 | 200, 100 | .0795882654 | -.0495882654 | -.0577888344 | 15.3397581429 |
| Annulus plus, larger amplitude exact background | .03 | 200, 100 | .398643373 | -.368643373 | -.349878235 | 3.3579020936 |
| Stationary shell plus | .006 | 200, 100 | .0652572697 | -.0352572697 | -.0455738112 | 18.5836619660 |
| Vacuum axis | .006 | 1000, 1000 | 0 | .004 | -.0004 | 714.7629575924 |

The stationary shell lane exists analytically: at \(y=0\), \(P_{,x}\) is positive at the inner shell edge and negative at the outer edge (the exterior monopole derivative and decaying positive quadrupole derivative have the same sign there). Reflection makes \(P_{,y}=0\) there, so an interior root \(x_*\) gives an exact fixed-transverse ray and \(\int R_{kk}=8\pi\varepsilon\rho(x_*,0)>0\). The plus-polarity numerical root is \(x_*=2.31246642454\). For the vacuum axis \(P=\kappa(x^2-y^2)\), so \(\int{\cal R}_{yy}=\varepsilon\kappa=.0024\) despite a zero trace. These exact relations are separate from the resolved numerical values of the conjugate locations. Run from the workspace with OPENBLAS_NUM_THREADS=1:

    python -B research-mission/annular-balance-verification/index_bound.py

## Implication for an earlier bit

Record exact positive margin, or a verified error interval for the index, on each genuinely relevant candidate generator in a physical completion. A negative index excludes only that achronal branch, not existence of all horizons, a curvature singularity, or even existence of the original null geodesic as a nonmaximal curve. The one-pp background is not the two-stream collision, a finite matched asymptotically flat preparation, or a receiver geometry. The .03 single-pp check does not continue the stopped .03 coupled run.

For a complete noncompact acausal preparation, keep three distinct checks: (i) the earlier receive event must be outside the predictive domain and reachable by a future causal path from the later send event on the same timelike worldline; (ii) a proposed generated \(H^+(S)\) with all generators past-imprisoned in one common compact set is forbidden by null convergence [Minguzzi, Thm. 19](https://doi.org/10.1007/s00220-015-2415-8), with past completeness under compact generation separately established [Minguzzi 2014](https://doi.org/10.1063/1.4893877); (iii) failure of common compact generation does not imply an available route. [Lesourd–Minguzzi, Thm. 1.3](https://doi.org/10.1088/1361-6382/ac5009) gives, at each candidate horizon point, a generator partner which is past-imprisoned or escapes every compact set with a noncompact \(J^-(p)\cap J^+(S)\). A box or one compact patch does not establish the hypothesis of Thm. 19, and an escaping branch requires honest external data. [Krasnikov](https://arxiv.org/abs/1405.2277) explicitly distinguishes compact determination of an open patch from compact generation of the whole horizon; the proof of a forced horizon does not force a chronology-violating extension. No earlier communication is demonstrated.
