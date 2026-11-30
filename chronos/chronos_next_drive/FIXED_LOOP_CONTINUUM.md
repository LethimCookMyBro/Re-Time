# CHRONOS-X · Multiple fixed return lengths do not by themselves create a growing characteristic mode

**Finding (conditional):** Replace the single transport delay of Maeda v1.0 by independently transported chiral fermion loops, all sharing the same throat slopes and fixed exterior optical times. At every constant-drive equilibrium of that *specified closure*, the summed-susceptibility characteristic determinant has no zero off the imaginary \(s\)-axis. This also holds for a finite positive distribution of optical periods, not just one delay or a finite contour. The proof is not a result for the full driven 4D MMP equations.

## What was added to the single-loop model

[Maeda v1.0 §§II, IV](https://doi.org/10.5281/zenodo.23917339) derives a conformal-state transport equation and a JT null constraint for **one** assigned return length, with the same clock slopes \(A_1,A_2\) at both mouths for all effective chiral states. Here each channel \(l\) has positive central charge \(q_l\), one shared pair of mouth perturbations \(a_1,a_2\), its own vacuum projective connection and fixed exterior flight time, and no mixing or stress response of the exterior path. The exterior redshift is still imposed, not produced by solving Einstein–Maxwell. None of the optical delays is perturbed by the driver, stress, or changing magnetic geometry.

Let \(s\) be the transform frequency in the throat's global clock, \(x=s^2\), \(E=e^{\pi s}\), \(z=e^{\pi s/2}\), \(W_l=e^{(P_l-\pi)s}\), \(Y_l=E W_l\), \(b_l=(2\pi/P_l)^2\). The actual model is defined for \(P_l\ge\pi\) but individual periods greater than \(2\pi\) are allowed. The antiperiodic affine vacuum on loop \(l\) gives \(Q_{0,l}=b_l/2\). Its JT null stress is \(q_l(1-b_l)/(48\pi)\); individual long loops may give positive stress, while the supporting total stress is negative. The null constraint at the exact equilibrium fixes the average of the two positive slopes by this total. Divide both slopes by their mean, so their normalized diagonal is
\[
D=\operatorname{diag}(1+u,1-u),\qquad u=\tanh(\delta/2),
\]
and the positive stress weights are \(k_l=2q_l/\sum_j q_j(b_j-1)\). Thus \(\sum_l k_l(b_l-1)=2\). It is an equilibrium relation, not a tunable gain.

## Independent construction of the summed susceptibility

A slope variation \(a_i e^{s\tau}\) induces a perturbation of the inverse boundary time proportional to \(-a_i/(s A_i)\) in global clock units. For each right-moving affine loop the two passages produce
\[
\eta_{Rl}=\frac{z}{s}\left(W_l\,\frac{a_1}{A_1}-\frac{a_2}{A_2}\right),
\]
and the left-moving expression swaps \(1,2\). This composition uses the unperturbed flat-path flight \(W_l\), not a perturbed exterior. Linearizing \(Q(g)=(Q-\{g,\tau\})/(g')^2\) about \(g(\tau)=\tau+P_l\) gives
\[
(Y_l-1)\,\delta Q_{Rl}
=-s(x+b_l)\eta_{Rl}
\]
and the identical left-moving transport law. Each loop's two states can therefore be eliminated separately away from \(Y_l=1\). The chiral stress perturbation is \(-q_l\delta Q/(24\pi)\), and the JT linear null constraint sees the *sum* of those stresses. With gravity and overall stress normalization as in the single-loop calculation, the two JT rows have diagonal \(z\pi s(x+1)\); loop \(l\)'s state contribution to these rows has block \(k_l[[-E,1],[1,-E]]\). The CFT off-diagonal block in slope-column order is
\[
s(x+b_l)z
\begin{pmatrix} W_l&-1\\-1&W_l\end{pmatrix}D^{-1}
\]
when its state row is multiplied by \(s\). The block product in the Schur complement has diagonal \(-Y_l-1\) and off-diagonal \(E+W_l\). This is the addition-of-susceptibilities closure derived from common slopes and independent state transports, not averaging determinants from separate wormholes.

The even/odd basis diagonalizes each \(l\)'s geometric block (the slope asymmetry couples the two sectors). The determinant after multiplying out common factors is
\[
S_e(x)S_o(x)-u^2(x+1)^2,\qquad
S_j=x+1+\sum_l k_l(x+b_l)C_{j,l}(x),
\]
where \(C_{o,l}\), \(C_{e,l}\) are the sum and difference of circle resolvents at distances 0 and \(\pi\), multiplied by \(2/\pi\), with the \(l\)-specific period \(P_l\). The explicit Fourier residues at \(x=-a_{ln}\), \(a_{ln}=n^2 b_l\), are \(c^o_{l0}=4/(\pi P_l),\ c^e_{l0}=0\), and
\[
c^o_{ln}=8\cos^2(n\pi^2/P_l)/(\pi P_l),\qquad
c^e_{ln}=8\sin^2(n\pi^2/P_l)/(\pi P_l),\qquad n\ge1.
\]
All exceptional divisions in this derivation are on the imaginary \(s\)-axis. They do not hide an off-axis characteristic root. The spectrum on the imaginary axis, including multiplicities and any continuous spectrum, is not classified here.

## Proof of the off-axis exclusion

**Finite set of generic periods.** For periods away from the exact commensurabilities \(P_l=2m\pi\), \(C_o(-1)=0,\ C'_o(-1)=-1/2\). Therefore \(S_o(-1)=S'_o(-1)=0\) using the equilibrium relation. Termwise subtract the value and the derivative at \(x=-1\). The \(n=0\) contribution becomes a constant on multiplying by \(x\), and \(n=1\) has no residue because \(a_{l1}=b_l\). The result is
\[
F_o(x)=\frac{x S_o(x)}{(x+1)^2}
=1+\sum_{l,n\ge2}
 \frac{k_l c^o_{ln} a_{ln}(a_{ln}-b_l)}
 {(a_{ln}-1)^2(x+a_{ln})}.
\]
The constant is 1 from the large positive-\(x\) limit, since \(S_o=x+O(\sqrt{x})\). Each added residue is nonnegative even when \(b_l<1\). \(F_o\) and every finite pole-sum truncation are nonzero on \(\Omega=\mathbb C\setminus(-\infty,0]\): the imaginary part has definite opposite sign whenever a residue is nonzero, and the function is at least 1 for \(x>0\).

Thus off the cut a full determinant root would be a root of
\[
K(x)=S_e(x)-u^2 x/F_o(x).
\]
In every finite pole truncation \(S_{e,N}\), each residue is \(k_l c^e_{ln}(b_l-a_{ln})\le0\), and the polynomial part has slope 1. Each simple zero \(\gamma\) of the finite \(F_{o,N}\) is negative with derivative \(F'_{o,N}(\gamma)<0\); hence the contribution \(-u^2 x/F_{o,N}\) has residue \(-u^2\gamma/F'_{o,N}(\gamma)\le0\) and its polynomial part has slope \(-u^2\). Coincident residues add. Consequently \(\operatorname{Im} K_N(x)/\operatorname{Im}x\ge1-u^2>0\) for nonreal \(x\), and \(K_N(x)\ge1+(1-u^2)x>0\) for real \(x>0\). For any finite loop ensemble, the series converge locally uniformly on \(\Omega\) and the bounds pass to \(K\), proving exclusion.

**Exact commensurabilities and continuous distributions.** The direct characteristic matrix \(S_j\) avoids the use of derivatives at \(-1\). Its entries are continuous in \(P\ge\pi\) and uniformly bounded on any compact subset of \(\Omega\), up to the explicit common polynomial terms. Indeed, choose \(\operatorname{Re}s>0\) there; divide the hyperbolic propagators by \(Y=e^{sP}\) and use \(|Y^{-1}|\le e^{-\pi\operatorname{Re}s}<1\), \(|E/Y|\le1\), and \(|W/Y|\le1\). The limit as \(P\to\infty\) of these expressions also exists. Approximate a positive finite measure \(dk(P)\) with \(\int(b(P)-1)\,dk(P)=2\) by discrete noncommensurate periods, rescaling all weights by one positive common factor converging to 1 to retain equilibrium normalization. The entries and determinant then converge locally uniformly on \(\Omega\), where each finite approximant is zero-free. The limit determinant is not identically zero: for real \(x>0\), \(S_e,S_o\ge x+1\), so \(\det S\ge(1-u^2)(x+1)^2>0\). Hurwitz excludes any zero off the cut. This does not assume that the double zero at \(-1\) or the pole structure survives the continuous limit. The claim concerns characteristic zeros, not an initial-value well-posedness theorem.

## Numerical falsification attempt

Run from the workspace root:

    python .\chronos\chronos_next_drive\continuum_spotcheck.py

This builds the raw 8×8 equation for three noncommensurate periods and compares its determinant to the summed 2×2 equation at complex and positive-real trial frequencies; it also checks the explicit series truncation and the sign/real bounds above. Actual exit 0:

    Three loop periods / pi: 1.12, 2.37, 4.11; constant-drive delta=0.6
    5 raw 8x8 / summed Schur determinant checks: max rel residual 4.516e-15
    5 positive-residue series checks: max actual/proved tail bound 0.125000
    Herglotz slope / positive real checks passed for exact and truncated sums.

These periods were chosen to include two individual loops with \(P>2\pi\); they are **not an MMP ray trace or a numerical 4D realization**. The tests check the algebra; the all-frequency statement comes from the sign proof. No bundled code was executed.

## Relation to, and distinction from, the physical MMP model

The static source [Maldacena–Milekhin–Popov, Eqs. (5.44),(5.47), Appendix D](https://arxiv.org/html/1807.04726v3#S5.SS5) uses optical paths \(d f(\nu)\), so in its equilibrium approximation \(P(\nu)=\pi+d f(\nu)/\ell\). At a finite stationary solution \(y=\pi\ell/d\), its variational equation yields \(\langle b-1\rangle=3(d_0/d)/y>0\), \(b=(2\pi/P(\nu))^2\). Thus the *static* path distribution can supply a positive finite model measure with the required normalization \(dk=2(d\nu/2)/\langle b-1\rangle\). The proof says that adding such fixed heterogeneous lengths to this specific closure does not by itself yield exponential characteristic growth. It does not extend uniformly to the formal limit \(\langle b-1\rangle\to0\), nor does it derive how those paths, channel populations, or states respond under a physical nonzero drive.

In the sourced 4D problem the external metric, Shapiro delays, magnetic field lines, possible channel mixing, and state all respond. Their dynamical susceptibilities need not have the signs derived here. A positive-\(\Re s\) root in that coupled system, or a signed same-observer causal-front calculation for a controlled physical drive, would take new equations and independently controlled error. Neither follows from this fixed-loop result.

