# CHRONOS-X · Global linear spectral test of the single-loop driven-mouth model

**Finding:** In the Maeda v1.0 single-loop characteristic equations, every characteristic root at an exact constant-drive equilibrium is purely imaginary (including zero) whenever the positive slopes satisfy the stated equilibrium normalization and the global-throat round-trip period is \(\pi\le P<2\pi\). This is an **all-frequency exclusion of exponential characteristic growth**, not a proof of time-domain stability, decay, bounded response to arbitrary driving, or realizability of the drive in four dimensions.

**Scope.** The two boundaries are those of a linearized JT throat with the paper's single antiperiodic conformal-fermion loop and prescribed affine exterior propagation. Neither backreaction of a physical driver nor the full MMP integral over magnetic return lengths is represented. In particular this result is not about the nonlinear initial-value problem at a chronology horizon. [Maeda v1.0, §IV and pinned source bundle (the latter includes layer2/charfun.py and layer2/derive.py)](https://doi.org/10.5281/zenodo.23917339). The archive read as text was SHA-256 ed46f5998634ba32aa2266b183d93b555eb3977fdf9f72b1e2518a83e8f1c049. The paper reports roots in a finite counting contour; this derivation instead uses the structure of its published characteristic matrix. No novelty or publication-priority claim is made.

## 1. Reduce the actual determinant

Let \(s\) be the transform frequency in the global throat time; \(x=s^2\), \(E=e^{\pi s}\), \(W=e^{(P-\pi)s}\), \(Y=EW\), \(b=(2\pi/P)^2>1\), \(\alpha=(x+1)/(x+b)\). Write \(D=\mathrm{diag}(A_1,A_2)\), with equilibrium clock slopes \(A_i>0\) and \(A_2/A_1=e^{-\delta}\). Set \(\sigma=(A_1+A_2)/2>0\), \(u=(A_1-A_2)/(A_1+A_2)=\tanh(\delta/2)\). Here \(P\) includes the propagation delay mapped onto the global throat time. For the paper's coefficient \(k=-1/(24\pi N_s)\), the fixed-point slope condition gives \(k/\sigma=2/(b-1)\equiv\kappa\), because static normalized stress is proportional to \(b-1\). The gravity current is not an independent adjustable gain in this test.

The two JT rows couple slope and state perturbations via \(k[[-E,1],[1,-E]]\). The two CFT rows couple them in the other direction via \(s(x+b)e^{\pi s/2}[[W,-1],[-1,W]]D^{-1}\), and have state-state diagonal \(s(Y-1)\). The block product's diagonal is \(-Y-1\) and its off-diagonal is \(E+W\). Schur elimination and the even/odd change of basis give the normalized \(2\times2\) matrix
\[
M(x)=
\begin{pmatrix}
H_e(x) & u\alpha(x)\\
u\alpha(x) & H_o(x)
\end{pmatrix},\qquad
H_j=\alpha+\kappa C_j ,
\]
\[
C_{e,o}=\frac{\cosh(Ps/2)\mp\cosh((2\pi-P)s/2)}
                  {\pi s\sinh(Ps/2)}.
\]
The normalization factor for the archive's \(G=\det M_{\rm 4×4}/(s^2e^{\pi s})\) away from exceptional points is
\[
G(s)=\frac{\pi^2x(x+b)^2(Y-1)^2}{1-u^2}\det M(x).
\]
All exceptions of the elimination, \(s=0\), \(Y=1\), \(x=-1\), \(x=-b\), lie on the imaginary \(s\)-axis. Their physical versus structural/gauge multiplicities are not determined here. This is sufficient to prove exclusion off the axis.

## 2. Positive residues after removing the odd zero

The standard Green function of \(-\partial_\xi^2+x\) on a circle of length \(P\), evaluated at separation \(0,\pi\), has Fourier weights \(P^{-1}\cos(2\pi n \xi/P)/(x+n^2b)\) for modes \(n\in\mathbb Z\). Taking \(2/\pi\) times the sum/difference gives
\[
C_o(x)=\frac{4}{\pi P x}
+\frac8{\pi P}\sum_{n\ge1}\frac{\cos^2(n\pi^2/P)}{x+n^2b},\qquad
C_e(x)=\frac8{\pi P}\sum_{n\ge1}\frac{\sin^2(n\pi^2/P)}{x+n^2b}.
\]
These weights arise in the characteristic function, not from assuming a periodic spin structure for the physical fermions. The antiperiodic vacuum coefficient in the original CFT rows is unchanged.

At \(x=-1\), \(C_o=0\) and \(C'_o=-1/2\) (differentiate at \(s=i\) then divide by \(2i\)). Thus \(H_o=H'_o=0\) since \(\kappa=2/(b-1)\). Let \(a_n=n^2b\) and \(r_n^o\) be the residues of \(H_o=1+\sum_{n\ge0}r_n^o/(x+a_n)\); \(\alpha=1-(b-1)/(x+b)\) can affect only \(n=1\). Subtract the value and first derivative term of each pole at \(-1\). Then
\[
F_o(x)\equiv\frac{x(x+b)}{(x+1)^2}H_o(x)
=1+\sum_{n\ge2}\frac{r_n^o\,a_n(a_n-b)}{(a_n-1)^2(x+a_n)} .
\]
To see the constant is exactly 1, use \(\sum r_n^o/(a_n-1)^2=0\) and \(\sum r_n^o/(a_n-1)=-1\), obtained from the two vanishing conditions. The coefficients for \(n\ge2\) are nonnegative. A function with positive constant and nonnegative residues at strictly negative real poles has no zeros off the nonpositive real axis: for nonreal \(x\) its imaginary part has the opposite sign to \(\mathrm{Im}\,x\) whenever any weight is nonzero, and for \(x>0\) it is positive. The series converges locally uniformly away from poles.

## 3. Include constant-drive mixing

Off the nonpositive real \(x\)-axis, divide \(\det M\) by \(H_o\); its zeros are those of
\[
K(x)=H_e(x)-u^2\frac{x}{(x+b)F_o(x)} .
\]
Apply the argument to rational approximations from the two series cut at \(n=N\), retaining analytic constants as written. \(F_{o,N}\) has only simple negative real zeros and at every zero \(F_{o,N}'<0\). Each zero lies to the left of \(-4b\), since \(F_{o,N}\) is positive for real \(x>-4b\). A zero \(\gamma\) introduces a residue \(-u^2\gamma/[(\gamma+b)F_{o,N}'(\gamma)]\ge0\) into \(K_N\). The original \(H_{e,N}\) residues at \(x=-a_n,\ n\ge2\), are nonnegative; coincident residues add. The **only** possibly negative residue of \(K_N\) is at \(x=-b\) (and its constant limit at infinity is \(1-u^2>0\)).

If this residue is nonnegative, the same sign argument excludes off-axis zeros. If it is negative, \(K_N(-b+0)=-\infty\) whereas \(K_N(0)=H_{e,N}(0)>0\); take a real zero \(\gamma_*\in(-b,0)\). The rational function \((x+b)K_N(x)/(x-\gamma_*)\) has neither pole at \(-b\) nor pole at \(\gamma_*\). Each surviving residue at \(p<-b\) is multiplied by \((p+b)/(p-\gamma_*)>0\), so the same sign argument applies again. All roots of \(K_N\) are therefore on the nonpositive real axis.

The series converge uniformly on compact subsets of the complex plane slit along the nonpositive real axis; \(F_o\) is nonzero there, so \(K_N\to K\) locally uniformly. Also \(K\) is not identically zero: for \(x>0\), \(F_o\ge1\) and \(K(x)\ge[1+(1-u^2)x]/(x+b)>0\). Hurwitz's theorem excludes a zero off the cut. If \(s\) is not on the imaginary axis then \(s^2\) is off the cut, proving the result. This proof covers both undriven and constant-drive equilibria **of this matrix**, not the time-dependent activated phase.

## 4. Independent numerical checks and relevance

From ./, run:

    python .\chronos\chronos_next_drive\spectrum_spotcheck.py

The independent checker reimplements the raw 4×4 matrix, solves the equilibrium scalar equation by bisection, compares the Schur expression against NumPy determinants and checks both circle series and the odd Stieltjes reduction against an explicit truncation error bound. It does not import or execute the archive. Verified output, exit 0:

    Schur/determinant identities: 80 nonexceptional cases (max relative residual 6.255e-15)
    Stieltjes truncation: same 80 cases; maximum actual/proved tail bound = 0.499992
    R1 odd first nonstructural root in (4i,6i): s=4.053569735032i

As a particular asymptotic check, in R1 (zero exterior delay) the nonstructural odd roots are \(s=\pm i\omega_n\), \(n\ge2\), with one root on each \((2n,2n+2)\). From \(H_o(-\omega^2)=0\), \(\tan(\pi\omega_n/2)=4(\omega_n^2-4)/(3\pi\omega_n(\omega_n^2-1))\); expanding the arctangent yields \(\omega_n=2n+4/(3\pi^2 n)+O(n^{-3})\). This is a high-frequency check on the reduced equations, not a claim about their ultraviolet physical validity.

These are implementation spot checks; the no-growing-root claim comes from the analytic sign proof, not those samples. In particular, time-reversal symmetry alone would allow off-axis quartets. Marginal or defective imaginary roots, responses to sustained resonant driving, and evolution outside the validity window are not settled by this proof.

The closely related physical model [Maldacena–Milekhin–Popov Eq. (5.44)](https://arxiv.org/html/1807.04726v3#S5.SS5) uses exterior lengths \(d f(\nu)\), not a single permanently prescribed \(d\). Its stationary equation has \(\langle(y/(y+f))^2\rangle=1/4+3(d_0/d)/(4y)\) with \(y=\pi\ell/d\); since \(f\ge1\), \(y\le1\) cannot solve it for \(d_0/d>0\). That corroborates the static causal gap but **does not transfer this single-delay spectral result** to the driven 4D model. A physical test still needs the stress and boundary response of a specified driver and an actual same-observer null round trip.

## 5. Stress diagnostic independent of the modal proof

On a positive lap of the antiperiodic Abel-vacuum construction, let \(u_{\rm aff}\) be the **affine exterior chiral null coordinate**, \(J=(u_0,g(u_0))\) of length \(B_{\rm aff}>0\), and \(\theta'>0\) with \(\theta(g(u_0))-\theta(u_0)=1\). With \(Q=\{\theta,u_{\rm aff}\}+2\pi^2\theta'^2\), the function \(v=\sin[\pi(\theta-\theta(u_0))]/\sqrt{\theta'}\) solves \(v''+(Q/2)v=0\), has Dirichlet endpoints and is nodeless inside. Assuming sufficient smoothness and finite nonzero endpoint slopes, integration by parts and Poincaré give
\[
\frac{\int_J Q v^2\,du_{\rm aff}}{\int_J v^2\,du_{\rm aff}}
=2\frac{\int_J |v'|^2\,du_{\rm aff}}{\int_J|v|^2\,du_{\rm aff}}
\ge \frac{2\pi^2}{B_{\rm aff}^2}.
\]
With the paper's affine flat-frame convention \(t_{\rm chiral}=-qQ/(24\pi)\), at least one point must have \(t_{\rm chiral}\le-q\pi/(12B_{\rm aff}^2)\). Uniform slope \(\theta'=1/B_{\rm aff}\) saturates the bound. A nonlinear monotone clock generally adds its Schwarzian; the archived mouth-clock margin is not an affine interval, and its direct substitution is invalid. On the paper's stationary exterior mouth, \(B_{\rm aff}=C_1^{-1}(t_1+B)-C_1^{-1}(t_1)\) for the chosen lap, up to affine normalization. A drive \(0\le\delta\le\delta_{\max}\) in the whole lap gives \(B_{\rm aff}\le e^{\delta_{\max}}B\).

This identifies stress growth approaching closure **within that state branch**: the monotone Abel condition itself already prevents extension to \(g(u_0)\le u_0\), so the result is not a prohibition on other states, arbitrary stress tensors or 4D chronology violation. It also does not justify copying a throat-coordinate \(S_8\) threshold into an exterior affine-frame bound.

