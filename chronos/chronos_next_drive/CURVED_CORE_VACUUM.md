# Can a neutral scalar open a charged throat? Two tests with different answers

**Result.** On the specified static background the full ground-state scalar really has negative radial null stress at the center. It is not an artifact of leaving out angular modes. Replacing the ends by a particular smooth family with classical extremal Reissner–Nordström (RN) asymptotics preserves the negative sign throughout the shared core, by a comparison argument. But this construction does **not** give a weakly self-sourcing wormhole: its transition requires tangential curvature that does not disappear just by lowering the lapse. No externally prescribed offset, clockwise travel, closed timelike curve (CTC) or information transmission was part of these tests.

## Setup and what was computed

Use \(ds^2=N^2(-dt^2+dx^2)+r^2d\Omega^2\), and \(dy=N dx\) for proper outward distance. Normalize the Killing time to unity at infinity. The center has reflection symmetry; \(k=e_{\hat t}+e_{\hat y}\), not the tangent with unit Killing energy at infinity. Use a free, neutral, real, massless **minimally coupled** scalar in its static ground state. In the calculations \(a=\hbar=1\); radii and frequencies scale as \(a\) and \(1/a\), stresses as \(\hbar/a^4\). The optical half-length \(L=4a\) is not proper length. On the common region \(|x|\le L\), set \(r=a,\ N=(a/H)\sec(x/H)\) with \(D=\pi H/2=8a\). Compare to the **fast-falloff Dirichlet** global Bertotti–Robinson (BR) state, not a mirror attached to the open geometry. Both problems have positive scalar energy forms; the static constant solution does not give a decaying, normalizable zero mode on both open ends. The formulas use limits at zero Euclidean frequency.

1. **Previously specified test.** Beyond the common core, \(z=|x|-L,\ r=a+\int_0^z\exp[-(a/t)^4]dt\). Cut off \(\log N_{\rm BR}\) by the multiplier \(1-\chi(z/(2a))\) to reach \(N=1\) at \(6a\). Throughout, \(\chi(v)=b(v)/(b(v)+b(1-v))\) with \(b(v)=e^{-1/v}\) for \(v>0\), zero otherwise. No reflecting wall. This is the frozen test requested in the [preceding experiment](OPEN_NECK_VACUUM.md).
2. **RN-ended test.** The separately derived construction below uses the *same* core but changes both \(r,N\) outside it. Never superpose the outputs of the two geometries.

At the center let \(m=-u'_R/u_R\) for the decaying solution of the reduced radial equation \(u=r\phi\), \(\kappa\ge0\). On the shared patch the potential above \(\kappa^2\) is \(\ell(\ell+1)\sec^2(x/H)/H^2\). Write \(m_A,m_B\) for actual and reference. The equal-point Green and finite mixed radial derivative are \(1/(2m),-m/2\); contact terms cancel locally. Summing angular degeneracy and Euclidean frequency, analytic continuation of the two time derivatives gives
\[
 T_{kk}(0)=-{\hbar\over8\pi^2a^2N_0^2}\sum_{\ell=0}^\infty(2\ell+1)
 \int_0^\infty (m_A-m_B)\left(1-{\kappa^2\over m_A m_B}\right)d\kappa .
\]
The absolute reference null component is zero by symmetry. For other components use the BR reference \(T^a{}_b=\hbar\delta^a_b/(2880\pi^2a^4)\) in the scheme of [Ottewill & Taylor](https://arxiv.org/html/1209.6080#S4); constant Newton and cosmological couplings fixed. The state difference is smooth at interior points of the identical local geometries; this subtraction cannot be used as a full tensor prescription inside the transition. With the same prefactor *without the minus sign*, the time, radial and summed angular derivative-square differences have respective integrands \(\Delta m\, [\kappa^2/(m_Am_B),-1,-N_0^2\ell(\ell+1)/(a^2m_Am_B)]\). These give the three pressures/density by the minimally coupled stress tensor.

| One scalar, at the center, original test | Numerical comparison interval | Independent integration |
|---|---:|---:|
| \(T_{kk}=\rho+p_r\) | [−0.004366, −0.003870] | −0.00411534555 |
| \(\rho\) | [−0.003361, −0.002980] | −0.00316920437 |
| \(p_r\) | [−0.001012, −0.000884] | −0.00094614119 |
| \(p_\theta=p_\varphi\) | [+0.004499, +0.004993] | +0.00474440870 |

The monopole gives −0.00160410 and all higher modes together −0.00251125, or 61% of the total magnitude. Local first-order Einstein–Maxwell matching can be checked, rather than assumed. Define \(\epsilon=nG\hbar/a^2\) and use the geometric charge \(Q\) such that \(8\pi G\rho_{\rm EM}=Q^2/r^4\). The radial constraint at the center, radial focusing, and angular equation, respectively, give
\[
Q^2/a^2=1+8\pi\epsilon p_r^*,\quad
a r_{yy}=-4\pi\epsilon(\rho^*+p_r^*),\quad
a^2N_{yy}/N=Q^2/a^2+8\pi\epsilon p_\theta^*-a r_{yy}.
\]
Stars are the dimensionless entries above; the source is evaluated on the seed, to first order only. The three shifts from the classical values are \((-0.0237791,+0.0517150,+0.0437459)\epsilon\). Fixing the flux instead shifts the center radius. This is a compatible Taylor expansion at one point, not a global solution. The original \(N=1\) tail requires Einstein stresses at order \(r^{-6}\); Maxwell flux costs \(r^{-4}\) whereas the scalar vacuum starts at \(r^{-5}\). These cannot source that exact tail.

## How the finite numerical sum was checked

The reference and actual propagation through the common core use the same unit-Wronskian fundamental matrix \((C,U;C',E)\) from the center, \(C(0)=E(0)=1,\ U(0)=C'(0)=0\). For an exterior load \(h\), \(m=(C'+Ch)/(E+Uh)\). Evaluate the difference as \((h_A-h_B)/[(E+Uh_A)(E+Uh_B)]\) to avoid subtracting almost identical center impedances. Use analytic extrema of the flare acceleration and monotone radius, lapse and comparison potentials. Propagate stepwise potential bounds and Neumann/Dirichlet remainder bounds; use the exact Dirichlet load for the reference monopole. Integrate **intervals on whole frequency panels**, using monotonicity of the impedances from the energy principle and of all entries of the positive transfer matrix. For \(p^2=\kappa^2+\ell(\ell+1)/H^2\), positivity bounds the full central impedance span by \(1/(UE)\le2p/\sinh(2Lp)\). The remaining geometric/exponential sums in the code bound **both** omitted tails, not only the last retained mode. For the angular-derivative term use \(m\ge p\tanh(pL)\). The finest run keeps \(\ell\le18,\ \kappa a\le4\). Bounds are derived in real arithmetic and evaluated in ordinary binary64, **not** directed-rounding interval certificates.

The independent check uses fourth-order radial integration, asymptotic flat spherical-wave loads, a hypergeometric fast BR mode and the exact Darboux center recurrence \(m_0=\kappa\coth(\kappa D),\ m_\ell=(\kappa^2+\ell^2/H^2)/m_{\ell-1}\). It tests end radius, grid, frequency and partial-wave cutoffs separately. It checks the original seed; it is not an independent computation of the RN transition tensor.

## Smooth RN ends: a sufficient sign condition, not a source prescription

On one end use \(s=a^2\int_L^x dt/r(t)^2,\ S=s(\infty)\), with \(t\) here an integration variable for optical distance. Set \(B=Nr/a^2\), \(d=D-L\), \(B_{\rm BR}=1/[H\sin((d-s)/H)]\). The canonical quadratic form for a mode of the physical field, with its value fixed to one at the join, divided by \(a^2\), is
\[
 \int_0^S [|\phi_s|^2+(\kappa^2(r/a)^4+\ell(\ell+1) B^2)|\phi|^2]\,ds .
\]
Its minimum is the normalized exterior impedance. If both ends are symmetric, \(S<d,\ r\ge a,\ B\ge B_{\rm BR}\), extension by zero into the longer Dirichlet interval gives \(h_A\ge h_B\). The shorter interval is itself strict at positive frequency. There is no material wall at \(S\): for every positive frequency it is the asymptotically flat decaying endpoint at infinity. Matching the canonical derivative avoids a fictitious radius-jump contact term.

On the common core the two-point difference of reduced Greens at arbitrary \(x,x'\) equals \(-\Delta m[C(x)C(x')/(m_A m_B)+U(x)U(x')]/2\), where the \(m\)'s refer to the center. In its physical radial-null contraction the factor multiplying \(-\Delta m\) is
\[
 E(x)^2-\kappa^2U(x)^2+
 [C'(x)^2-\kappa^2 C(x)^2]/(m_A m_B).
\]
The two differences start at \(1,-\kappa^2\) and are nondecreasing on the positive half-core: differentiating either gives \(2f'f(V_\ell)\ge0\). Since \(m_A,m_B\ge\kappa\), **every mode contributes nonpositively**. The untouched local geometry is essential. At any strict interior point positive distance from the join, propagation across the common interval gives exponentially summable large mode/frequency tails. For the monopole, comparison to the shorter free strip gives \(m_A\ge\kappa\coth(\kappa(L+S))\); \(m+\kappa^2/m\) is increasing for \(m\ge\kappa\). Integrating the two strip terms yields the explicit four-dimensional pointwise bound
\[
 \boxed{T_{kk}(x)\le-{\hbar\over192a^2N(x)^2}
       \left[{1\over(L+S)^2}-{1\over D^2}\right]<0,\qquad |x|<L.}
\]
This follows on a fixed background using the standard Dirichlet strip Casimir integral. It is a sufficient condition, not a universal chronology theorem or a claim that these mathematical ingredients are new.

**Realization of the comparison hypotheses, not of the matter source:** choose \(S=3a\), \(\chi=\chi(2s/S)\), \(r=a+\chi a^2/(S-s)\), \(B=(1-\chi)B_{\rm BR}+\chi/(S-s)\). Here \(S\le H\sin(d/H)\) and \(H\sin((d-s)/H)-(S-s)\) is nondecreasing, so the required inequality holds everywhere. From \(s=S/2\) outwards \(N=1-a/r,\ r_x=N^2\), i.e. *exact classical* extremal RN with \(M=|Q|=a\), no horizon in the retained exterior. At the center the analytic upper bound is −0.000646181; numerical all-mode interval [−0.002532, −0.002179] in units \(\hbar/a^4\). The signed radial opening budget on the half-core is at least \(0.0265791\epsilon\) as a **source on the seed**, from integrating even the conservative strip bound. This is not the flight time or a bound on the total support available over the entire route.

## Where the physical construction fails

* **Radial demand.** The static equation \((r_y/N)_y=-4\pi G r T_{kk}/N\) applies to the **total** source. For the RN-ended seed \(r_y/N=0\) on the core and 1 in the RN tail. The entire unit opening on each half therefore occurs in the transition, where the BR subtraction is invalid. Its required weighted mean is \(-\langle T_{kk}\rangle_{r\,dx}\in[0.02366,0.02368]/(Ga^2)\) for this shape, using \(dx=(r/a)^2ds\). Radial Maxwell stress contributes zero null contraction. Do not substitute a central scalar stress for this mean.
* **A fixed-shape high-redshift limit does not repair the transverse equation.** Scale \(D,L,S\) by \(K\) at fixed \(a=1\) and cap shape; use \(u=s/K\). In the limiting horn \(r\to1,\ KN\to b(u),\ dy=b\,du\). Write \(H_b=16/\pi,\ d_b=4,\ S_b=3\) for the unscaled values in units of \(a\). The global BR join has \(b_0=\sec(L/H)/H_b,\ v_0=b_y(0)=\tan(L/H)/H_b\). If \(b_{yy}/b\le c^2\) for \(c\ge1\), ODE comparison with \(b_0\cosh(cy)+(v_0/c)\sinh(cy)\) requires
\[
 S_b=\int_0^\infty {dy\over b(y)}
 \ \ge\ I(c)={\arccos(v_0/(c b_0))\over\sqrt{c^2 b_0^2-v_0^2}} .
\]
  \(I(1)=4\), whereas \(S_b=3\) requires \(c\ge1.46197778\). Somewhere, therefore, \(\sup(b_{yy}/b-1)\ge1.13737903\). In this limiting product geometry this is exactly the transverse Einstein-minus-Maxwell residual in units \(1/a^2\); it is not a rounding effect or a measure of the quantum stress. A separate monotone-lapse endpoint check uses \(J=b_y^2-b^2,\ dJ=(b_{yy}/b-1)d(b^2)\), with \(J_{\rm in}=-1/H_b^2,\ J_{\rm out}=0\) on the Poincaré-like segment: even that weaker argument gives a floor 0.10495. Numerically the actual chosen interpolation does worse: the sampled peak tends to 14.47. The stronger \(I(c)\) bound does not depend on the chosen interpolation in the **complete limiting positive product horn with these initial data and harmonic length**. It is not a bound on an arbitrary varying-radius finite throat or a global no-go. A genuinely nonperturbative extra source could change the question.
* **The deformation must reach infinity.** With nonzero ADM mass \(M=a\), Carlson et al.'s scalar asymptotics give \(T^t{}_t+T^r{}_r=\hbar a/(40\pi^2r^5)+o(r^{-5})\), not zero, on the fixed RN tail. This mixed sum is not \(T_{kk}\). For this symmetric minimal state \(\gamma=-a^2/(L+S)\) and the *radial null* tail is \(+\hbar [6a-10a^2/(L+S)]/(80\pi^2r^5)\) to leading order: it has the **opposite sign** to the core. A calculation of the complete affine null integral or a two-ended backreaction solution cannot be replaced by the core theorem. See [Carlson et al., §VI](https://arxiv.org/html/1008.1433v2#S6) and the [source checks and both exterior boundary conditions](../../research-mission/curved-core-vacuum-verification/PRIMARY_SOURCES.md).

**Next decision.** Reject this fixed-ratio cap as a perturbatively small Einstein–Maxwell transition. Instead, in a matched RN overlap with \(a/H\ll(R-a)/a\ll1\), test a varying matching point and a harmonic length approaching the undeformed BR value. Require simultaneously small transverse residual, the actual neutral-field source in the interpolation, both mass/lapse constraints and both far coefficients. Weakening the strip bound does not prove that the true stress vanishes; attaining it does not solve the field equations. Use [Kanai, Maeda & Yoshida](https://doi.org/10.1103/dsnv-gq47) and [Hadar, Lupsasca & Porfyriadis](https://doi.org/10.1007/JHEP03%282021%29223) for near-horizon matching precedents, not as no-go theorems for this nonlocal quantum state. Only for a genuinely source-qualified traversable channel would a causal drive and unconditional same-clock earlier receipt become relevant; in these static geometries \(t\) is a global time function.

[Solver](curved_core_vacuum.py) · [Results](../../research-mission/curved-core-vacuum-verification/results.json) · [Independent center oracle](../../research-mission/curved-core-vacuum-verification/oracle-results.json) · [Independent curvature/optical control](../../research-mission/curved-core-vacuum-verification/cap-results.json) · [Paper metadata](../../PAPER/curved-core-vacuum/MANIFEST.json).
