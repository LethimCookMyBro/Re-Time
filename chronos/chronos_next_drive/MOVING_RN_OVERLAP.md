# Moving the RN overlap: can the neutral field supply the opening?

**Answer for the tested metrics:** the favorable scalar stress in the common core is real, but requiring the integrated Einstein trace on the *same geometry* removes the apparently order-one core opening. For example, a conservative bound including all angular modes and frequencies is **0.00578 for a required unit opening**. There is a second independent problem: altering the bare exterior mass by order the square of the central lapse can even reverse the sign of the monopole. Neither observation excludes a backreacted wormhole. Treating the classical extremal black hole as a quantum-corrected reference would give a spurious stronger exclusion.

## Definitions and branches

Use the static, symmetric optical metric and real, neutral, minimally coupled massless ground state of [the preceding experiment](CURVED_CORE_VACUUM.md), with both ends decaying and time normalized at infinity. Set the center sphere radius and geometric Maxwell charge to \(a=|Q|=1\) **for the frozen tests**; lengths below are multiples of \(a\). The small quantum parameter is \(\epsilon=nG\hbar/a^2>0\). \(k=e_{\hat t}+e_{\hat y}\), \(dy=Ndx\). The required opening on one half is the change in \(w=r_y/N\), from 0 at a regular symmetric center to 1 at infinity:
\[
\Delta w=-4\pi G\int r T_{kk}\,dx .
\]
Writing a scalar contribution as a positive number means it opens the surface. Radial Maxwell flux contributes zero to this projection. The undeformed, exactly cylindrical core itself has \(w=0\); the numbers here are first-order *source terms* for its deformation, not a change already present in its metric.

Let \(\alpha=1/H,\ b=\pi/2,\ D=b/\alpha,\ L=(b-\theta)/\alpha,\ d=D-L=\theta/\alpha\). The overlap is \(\alpha\ll\theta\ll1,\ d\gg1\); the near-join areal gap scales as \(\alpha/\theta\), not as \(\theta\). Use the canonical exterior coordinate \(s=\int_L^x dx/r^2\) and \(B=Nr\). For charge one and \(g=\lambda\alpha,\ M=\sqrt{1-g^2}\), an RN exterior in harmonic distance \(Y=S-s\) has
\[
r_{\rm RN}=M+g\cot(gY),\qquad B_{\rm RN}=g\csc(gY).
\]
For \(g=0\) use the continuous limits \(r=1+1/Y,\ B=1/Y\). Only an **outer** RN patch is retained; no RN singularity is joined into the construction. With \(B_{\rm BR}=\alpha/\sin(\theta-\alpha s)\), set \(S=\arcsin(\lambda\sin\theta)/(\lambda\alpha)-j\) (continuous limit at zero). Choose \(r=1+\chi(r_{\rm RN}-1)\), \(B=(1-\chi)B_{\rm BR}+\chi B_{\rm RN}\); \(\chi=\chi(2s/S)\) is the same smooth switch. The main comparisons use \(j=0\) with identical join values of \(B\); \(j=1,\lambda=0\) retains the earlier shifted overlap control. Reflection and use of the normalized Killing clock are the same in each test. A sequence of static solutions is **not** a moving mouth.

## A dispersive calculation, and how precisely the mass matters

Inside the common BR patch the local subtraction is the full, invariant fast Dirichlet BR vacuum. The monopole null stress times \(N^2\) is constant there. In \(\sigma=\alpha x,\ \nu=\omega/\alpha\), an empty extension of length \(h=\alpha S\) gives a signed half-core kick per species parameter
\[
 W_{\rm strip}/\epsilon={\pi I\over48\alpha}
       [(\ell+h)^{-2}-b^{-2}],\quad
 \ell=b-\theta,\quad I=\ell/2+\sin(2\ell)/4 .
\]
This is a **lower bound on the signed** kick of these ends, not the actual load: \(r\ge1\) and the physical frequency potential in harmonic coordinates is \(\nu^2r^4\). An independent calculation integrates the decaying mode from the asymptotically flat end and then integrates its *frequency-dependent* load. It does not treat infinity as a mirror.

A finite upper bound accounts even for the singular harmonic endpoint. On the actual-length reference strip \(b'=\ell+h\), use the Dirichlet trial solution truncated at distance \(t_0=\alpha^2\) from its far pole. For the remaining interval \(t_0<t<h\) one has \(0\le r-1\le\alpha/t\). The normalized free trial function is \(\sinh[\nu(t-t_0)]/\sinh[\nu(b'-t_0)]\). Let \(J=\int_{t_0}^h[(1+\alpha/t)^4-1]t^2dt\). Changing a center impedance \(m\ge\nu\) changes \(m+\nu^2/m\) with slope between 0 and 1. The variational principle and \(\cosh(\nu h)/\sinh(\nu(b'-t_0))\le1/\sinh(\nu(b'-t_0-h))\) now give
\[
0\le (W_0-W_{\rm strip})/\epsilon
\le {I\over 2\pi\alpha}\left[
 {t_0\pi^2\over6(b'-t_0)^3}+{J\pi^4\over30(b'-t_0-h)^5}\right].
\]
This difference is \(O(\alpha+\theta^2)\). The exact monopole consumes no fictitious static offset when \(S=d\).

For \(\theta=1/16,\ \alpha=\theta^4\), \(j=0\), the following are **bounds on the monopole kick divided by \(\epsilon\)**:

| exterior input | signed kick interval |
|---|---:|
| \(\lambda=0\), classically extremal | [0.0707171, 0.0711247] |
| \(\lambda=1\), matched phase, \(B=B_{\rm BR}\) | [0, 0.0004081] |
| \(\lambda=1.25\) | [−0.0398856, −0.0394771] |

The first two bare masses differ by only \(1.1642\times10^{-10}\) in units of \(a\). The last row is not a proof about its higher modes. A true ADM mass cannot be dialed independently of its source. The direct dispersive solver checks the shifted and matched branches; 17 overlapping cases fall inside the independent bounds. In the shifted extremal case at \(\theta=1/8,\ \alpha=\theta^3\), the actual value is 0.03110108 versus the strip's 0.03098517. The matched case gives 0.00011845 rather than the strip's zero.

## Bounding every higher angular mode of the common core

For the two extremal fixtures and the matched fixture the physical canonical energy forms dominate the BR form (for the shorter domains extend by zero). Consequently their scalar contribution opens rather than closes the core. To bound the **magnitude**, use a distinct variational *upper* estimate. For a point in the core, let \(t\) be its harmonic distance from either reference pole, in the original units, \(d\le t\le 2D-d\). In the matched region this is the optical distance from that reference pole. Write \(u\le t\) for position measured from the same pole and \(f\) for the positive fast BR solution normalized by \(f(t)=1\). Comparison with the Euler and free equations gives
\[
 f(u)\le(u/t)^{l+1},\quad f(u)\le e^{-\omega(t-u)} .
\]
Indeed the BR potential is at least \(l(l+1)/u^2+\omega^2\), and the boundary solution is the fast one. If \(m_\pm\) are both one-sided impedances, the signed Euclidean null kernel is \(-(\omega^2+m_+m_-)/(m_++m_-)\); its two partial derivatives lie in \([-1,0]\) for \(m_\pm\ge\omega\). Bound changes by the sum of the impedance increments. The two ranges of \(t\) from the two orientations on the half-core are consecutive, not two copies. \(N^{-2}\le t^2\).

Here are details sufficient to reproduce the uniform estimate. Set \(K=d-S\ge0,\ U=2(K+1)\), assume \(d\ge8U,\ S/d\ge3/4\). The BR trial solution on the open side is \(f\) times a cutoff that rises linearly from 0 to 1 on \([U,2U]\). Integration by parts leaves precisely the derivative penalty \(\int f^2|h'|^2\) (with \(h\) this cutoff). On \(u\ge U\) the added frequency potential is at most \(30\omega^2\chi/u\); the angular coefficient increases by at most \(8\chi K/u^3\) because \(B_{\rm BR}\ge 1/u,\ B_{\rm RN}=1/(u-K)\). These are bounds on the retained original core, **not a BR renormalization of the collar**. With \(v=u/d,\ T=t/d,\ c=2d/S\), define
\[
 I_1=\int_1^\infty dT\int_0^1dv\,{\chi(c(1-v))\,T^2v\over(T-v)^5},
 \quad I_2=\int_1^\infty dT\int_0^1dv\,{\chi(c(1-v))\,T^3\over(T-v)^5}.
\]
The switch is flat at \(v=1\); both constants are finite uniformly for the stated range of \(S/d\). Summing degeneracies using \(\sum_{l\ge1}(2l+1)q^{l+1}=q^2(3-q)/(1-q)^2\), and \(\sum_{l\ge1}(2l+1)l(l+1)q^{l+1}=6q^2(1+q)/(1-q)^4\), yields
\[
 {W_{\ge1}\over\epsilon}\le {1\over\pi}
 \left[{384 U^3\over d^2(1-(4U/d)^2)^2}+180 I_1+192K I_2\right].
\]
For the frequency term use \(f^2\le (u/t)^{l+1}e^{-\omega(t-u)}\); for the angular term use the \(3(l+1)/2\) power and exponent \(-\omega(t-u)/2\). For the wall penalty first propagate to \(t/2\) to retain the square of the angular suppression. In the phase-matched case \(K=0\) a cutoff from 1 to 2 already suffices for \(l\ge1,\ d\ge8\); the explicit bound is \(O(\epsilon)\) on the *whole* common core. The code integrates the remaining positive functions by upper sums, with an analytic tail in \(1/(1-v)\). Numerical evaluations use binary64, not outward-directed rounding. These analytic bounds do not require an assumed cutoff on \(l\) or on frequency.

## Whole-space trace gate: include the other end of the calculation

For this real massless minimal field the trace is a geometric anomaly plus \(-\tfrac12\Box\langle\phi^2\rangle_{\rm ren}\). Integrating with weight \(Nr^2dy\) per unit asymptotic Killing time and unit solid angle eliminates both this derivative and any scheme-dependent \(\Box R\): the fluxes must vanish at a smooth symmetric center and at asymptotically flat infinity for the stated static vacuum. They do **not** vanish at an arbitrary artificial cut. With fixed renormalized \(G,\Lambda=0\), Maxwell trace zero, define \(X=-\int Nr^2Rdy\). One necessary equation on each frozen half is \(X=\epsilon A\), with
\[
 A={1\over2\pi}\int Nr^2dy\left[{R_{abcd}R^{abcd}-R_{ab}R^{ab}\over180}
                                      +{R^2\over72}\right].
\]
See [Décanini & Folacci](https://arxiv.org/html/gr-qc/0512118v2) for local terms. On the RN part the first invariant difference is \(48M^2/r^6-96M/r^7+52/r^8\) for unit charge. The computed \(A\) includes the entire collar, BR portion and analytic RN integral to infinity. Two radial resolutions and a separate integration-by-parts identity check the trace; this check needs no model of the collar vacuum. It is *not* an evaluation of the missing individual tensor components.

For the fixed smooth switch write \(\eta=1/S,\ v=1-u\), with \(u=s/S\in[0,1/2]\), and define \(F=\chi(2u)/v\). The closed parts expression is
\[
 X=2\int_{\rm cap}[(\log B)''+(\log r)''-B^2-2(\log B)'(\log r)'
                                   +((\log r)')^2]\,ds ,
\]
since the classical core and exterior have zero scalar curvature. Expanding this finite integral gives three useful controls, with
\(A_0=1/2+\int(1-\chi)(v^{-3}-1)du/3=0.5574133\),
\(B_0=-4+2\int\chi/v^3\,du=-1.8444799\),
\(C_0=8-\int[(F')^2+2F^2/v^2]du=-5.9780295\):
\[
\begin{aligned}
X_{\lambda=0,j=0}&=2\eta(A_0\theta^2+B_0\eta)+o(\eta\theta^2+\eta^2),\\
X_{\lambda=0,j=1}&=2\eta(A_0\theta^2+C_0\eta^2)+o(\eta\theta^2+\eta^3),\\
X_{\lambda=1,j=0}&=2B_0\eta^2+o(\eta^2),\qquad A\longrightarrow1/(150\pi).
\end{aligned}
\]
The integrations in these coefficients span \(0\le u\le1/2\); \(\chi\) means \(\chi(2u)\). For example in the matched family \((\log B)''=B^2\), so the angular term drops exactly; expanding \(r=1+\eta F+\ldots\) gives the negative \(B_0\) term. For the shifted extremal family at \(\theta=0\) in scaled variables \(SB=r/(v+\eta)\); the would-be order-\(\eta^2\) term cancels. These are specific to the stated profiles.

* The exactly phase-matched frozen metrics need **negative** \(\epsilon=X/A\) at all 15 tested points and throughout the above limiting regime. They fail as exact Einstein–Maxwell plus neutral ground-state solutions.
* For either extremal branch the positive values allowed by the trace are at most \(O(\eta\theta^2+\eta^2)\). In the apparently favorable limit \(\theta^3/\alpha\to\infty\), \(K\sim\theta^3/(6\alpha)\) and \(\epsilon_{\rm trace}\sim300\pi A_0\alpha\theta\). The actual monopole kick then approaches \((25A_0/6)\theta^4=2.32256\,\theta^4\) to leading order. Its dispersive correction is bounded. Higher modes share its sign and the bound above is \(O(\epsilon(1+K))\), so the **entire core** gives \(\Theta(\theta^4)\), not one. Away from the large-defect regime the uniform upper bound still tends to zero along the simultaneous weak overlap when the trace permits positive \(\epsilon\). No all-mode leading coefficient is claimed.
* Finite example \(\theta=1/64,\ \alpha=\theta^4\): \(j=0\) requires \(\epsilon=4.63978\,10^{-7}\), giving \(W_{\rm core}<0.00578\); \(j=1\) requires \(4.89276\,10^{-7}\), giving \(W_{\rm core}<0.00664\). A negative required \(\epsilon\) is recorded as a failed gate, not used as a species count. Do not infer that the collar contributes zero. If one instead chooses \(\epsilon\) for order-one opening from the frozen core, the resulting trace mismatch can be \(O(\epsilon)\), precisely an order at which the gravitational background itself should change.

## Dressed baseline and a genuinely independent mass observable

An exactly classical RN exterior is not the one-loop standard of zero. The complete extremal RN half has \(\int r^2(K_{\rm Riem}-R_{\rm Ric}^2)\,dr=12/5\) in these units; its required integrated curvature is \(X_{\rm ERN}^{(1)}=\epsilon/(150\pi)\). The joint data record separately the extra anomaly and the *required*, not solved, curvature correction relative to that reference. Subtracting its anomaly alone while holding both metrics fixed would not solve either Einstein equation.

At fixed charge, take the unperturbed invariant BR scalar tensor \(T^a{}_b=\hbar b_0\delta^a_b/Q^4,\ b_0=1/(2880\pi^2)\) in the scheme of [Ottewill & Taylor](https://arxiv.org/html/1209.6080#S4). A regular degenerate zero-flux horizon has local limiting radii \(A_s,A_2\) for its sphere and \(\mathrm{AdS}_2\) factors. Equating the two independent mixed Einstein components, keeping the quantum source at zeroth-order geometry, gives
\[
 A_s/|Q|=1-4\pi b_0\epsilon_Q+O(\epsilon_Q^2),\qquad
 A_2/|Q|=1-12\pi b_0\epsilon_Q+O(\epsilon_Q^2),\quad
 \epsilon_Q=nG\hbar/Q^2 .
\]
These are **local necessary reference data**, not a global proof of a regular horizon, nor the ADM mass. The source regularity is supported numerically in [Arrechea et al., §§IV–V](https://doi.org/10.1103/PhysRevD.111.085009). Their massless minimally coupled example with a particular finite coupling and tuning has a negative first-order ADM correction (reported coefficient about −0.0025); changing the finite gravitational coupling can change even its sign. Do not impose that number on the wormhole state. As an illustration of scale only, for the unshifted \(1/64\) example the bare \(\lambda=0\) vs 1 relative mass splitting is about \(1.78\,10^{-15}\), far below \(0.0025\epsilon\approx1.16\,10^{-9}\). Near a degenerate horizon, a naive first-order mass estimate without a common recalibrated reference is not a resolution of that splitting.

A useful extra check avoids conflating focusing with mass. In units \(a=1\) the harmonic Einstein equations imply
\[
 (\log B)''=B^2[1+8\pi G r^2(p_y+p_\perp)],\quad
 d\!\left[((\log B)')^2-B^2\right]=8\pi G r^2(p_y+p_\perp)d(B^2).
\]
Maxwell drops out of this pressure sum. Its total required integral is \(M^2-Q^2+\alpha^2=\alpha^2(1-\lambda^2)\) on the prescribed seed. The lapse/Komar equation independently gives \(M-Q^2\int Ndy/r^2=4\pi G\int Nr^2(\rho_q+p_y^q+2p_\perp^q)dy\) for symmetric regular data and no hidden extra matter. At \(\lambda=1,\ j=0\) the right side is strictly negative as a **requirement**: the core's Maxwell integral is \(q=\alpha\cot\theta\), and the continuation from the join contributes at least \(1/(M+q)\) because \(B=B_{\rm RN},\,r\le r_{\rm RN}\). Thus the upper bound is \(-(\alpha^2+q^2)/(M+q)\). The required far-field \(r^{-3}\) corrections for both metric functions are tabulated separately using [Carlson et al.](https://arxiv.org/html/1008.1433v2#S6). These conditions probe different components and redshift weightings; none specifies a missing source.

**Decision for a physical channel.** Retire the prescription “choose extremal ends and tune the redshift until the static scalar holds the whole throat open.” Keep the dispersive, trace, pressure-moment and two-radius tests as benchmarks. The next task is a *two-ended state and metric* referenced to the same quantum-corrected RN solution and couplings, with subtracted mass and pressure moments, horizon regularity on the reference, and separately verified horizonlessness, stability and nonzero transmission on the open branch. A different charged carrier requires its own source calculation. Even a surviving static branch has crossing time at infinity at least \(2L=(\pi-2\theta)a/(c\alpha)>0\); redshift increases it. Backward information would require an independently driven return and unconditional earlier distinguishability on the same clock, not merely a negative stress or a selected detection.

[Solver](moving_rn_overlap.py) · [Direct dispersive calculation](../../research-mission/moving-rn-overlap-verification/scalar-results.json) · [Independent global trace](../../research-mission/moving-rn-overlap-verification/trace-results.json) · [Same-background comparisons](../../research-mission/moving-rn-overlap-verification/joint-results.json) · [Literature and experimental controls](../../research-mission/moving-rn-overlap-verification/PRIMARY_SOURCES.md).
