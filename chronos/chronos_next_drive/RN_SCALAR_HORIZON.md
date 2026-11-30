# RN scalar phase comparator: affine loading does not rank clock returns

**Question.** Does suppressing the positive affine horizon budget at fixed input energy also make a finite emitter/receiver clock record an earlier return? In this spherical benchmark, **no**. The phase with the smaller affine integral and smaller absorbed mass gives the *longer* elapsed proper time at seed emission \(v=11M\). Both choices arrive after emission and later than the undriven echo. A lower horizon proxy need not mean an earlier finite receiver record. This is a numerical counterexample within the leading spherical model, not a statement about the aperture of an actual FGM throat.

## Model and derivation

Use \(G=c=1\), \(M=1\), \(Q=.8\), \(F_0=1-2M/r+Q^2/r^2\), \(r_+=1.6\), and \(\kappa=(r_+-r_-)/(2r_+^2)\). Horizon-penetrating time is \(t=v-r\). The spherical, neutral canonical massless scalar on this seed has \(\psi=r\phi\), \(\Pi=(2-F_0)\psi_t-(1-F_0)\psi_r|_t\), \(U_\pm=\Pi\pm\psi_r|_t\), \(a=F_0/(2-F_0)\). The seed wave equation reduces to
\[
\partial_t U_+=\partial_r U_+-F'_0\psi/r,\quad
\partial_t U_-=-\partial_r(aU_-)-F'_0\psi/r,\quad
\psi_t=(U_++aU_-)/2.
\]
The characteristic speeds are \(-1,a\); both point toward the excision at \(r=1.2\). Two disjoint compact initial polynomials \(\psi\propto(1-x^2)_+^4\) have center/half width \((1.95,.20)\) (reference A, initially outgoing characteristic) and \((8,1.3)\) (B, initially ingoing characteristic). Match component Killing energies using the initial density below. The two prepared sign choices \(\phi_A\pm\phi_B\) have the **same complete pointwise initial stress tensor**, because no cross term has simultaneous support; their full scalar data are **not** the same. The A contribution measured on the future seed horizon is backscatter. Positive canonical flux \((k\phi_A\pm k\phi_B)^2\) cannot create negative null energy.

At \(O(\epsilon^2)\) for scalar amplitude \(\epsilon\), reconstruct **both** metric functions. In ingoing EF gauge,
\[
ds^2=-e^{2\beta}F\,dv^2+2e^\beta\,dv\,dr+r^2d\Omega^2,\qquad
F=1-2m/r+Q^2/r^2 .
\]
Here \(m\) is the charge-adjusted Hawking mass. The Einstein–Maxwell–scalar equations give
\[
\partial_r\beta|_v=4\pi r(\partial_r\phi|_v)^2,\quad
\partial_r m|_v=2\pi r^2 F(\partial_r\phi|_v)^2,\quad
m_v=4\pi r^2[e^{-\beta}\phi_v^2+F\phi_v(\partial_r\phi|_v)].
\]
Use \(\phi_v=\phi_t\), \(\partial_r\phi|_v=\partial_r\phi|_t-\phi_t\), and evaluate sources on the seed. Then
\[
\partial_r m|_t=2\pi r^2[(2-F_0)\phi_t^2+F_0(\partial_r\phi|_t)^2].
\]
Set \(m(t=0,r_+)=M\). Integrate the horizon flux \(4\pi r_+^2\phi_t^2\) in \(t\), then integrate the last radial constraint from \(r_+\). Cross-check at \(R=6\) against the independent integral of \(m_v\) there. The lapse is the fixed-\(v\) integral with \(\beta(v,R)=0\). This chooses the \(v\)-coordinate gauge on the emitter, not the reading of the emitter clock.

On the future seed horizon, \(k=e^{-\kappa t}\partial_v\) is affine normalized with \(k=\partial_v\) at \(t=0\). The reported \(I=4\pi r_+^2\int T_{kk}\,d\lambda=\int_0^{26}e^{-\kappa t}\partial_t m(t,r_+)\,dt\) is a **finite gate**, with identical endpoints and normalization in both branches; dropping the exponential gives the separate absorbed Killing mass. These anchor the leading local \(F=0\) surface shift \(\delta r=\delta m(t,r_+)/(\kappa r_+)\) via the unweighted mass, not via \(I\). No event horizon is located by this formula.

The station and ideal mirror follow fixed areal-radius worldtubes \(R=6\) and \(r_m=3\). An ingoing flash has constant \(v\); the outward ray has \(dv/dr=2e^{-\beta}/F\). Let \(v_0(r)=v_e+2[r_*(r)-r_*(r_m)]\) be the seed outgoing ray and \(v_a=v_0(R)\). The same station measures
\[
\delta\tau=\sqrt{F_0(R)}
\int_{r_m}^{R}\left[-2\beta/F_0+4\delta m/(rF_0^2)\right]_{v=v_0(r)}dr
-\int_{v_e}^{v_a}\frac{\delta m(v,R)}{R\sqrt{F_0(R)}}\,dv .
\]
The second term comes from the actual rate \(d\tau/dv=\sqrt{F(v,R)}\) in the chosen gauge. Anchor both clocks at the shared station event on \(t=0\); fixing physical emission proper time adds an \(O(\epsilon^2)\) shift to \(v_e\), which cancels on the seed interval because it is stationary. The result at this order is a relational proper time. Under a perturbative relabeling \(v\to v+\xi(v)\), \(\beta\to\beta-\xi'\), so the ray term changes by \(\sqrt{F_0(R)}[\xi(v_a)-\xi(v_e)]\); the emitter lapse contributes the opposite term in the transformed gauge.

**Causal boundary.** On a bounded regular EF slab \(T=v-\alpha r\) has \(g^{-1}(dT,dT)=-2\alpha e^{-\beta}+\alpha^2F<0\) for sufficiently small constant \(\alpha>0\). Its time orientation is fixed by future ingoing \(-\partial_r\). Thus all future causal paths in the slab increase \(T\); no same-station prior return is hidden by an \(O(\epsilon^2)\) linearization. This is a statement about the spherical chart and paths inside it, not a global theorem about FGM or chronology protection.

## Observed result

At \(h=.00625\), each phase has initial exterior Killing energy \(2.5431073448\times10^{-4}M\). At \(v_e=11M\):

| Readout | Plus phase | Minus phase |
|---|---:|---:|
| Finite affine loading \(I/M\) | \(2.82482906\times10^{-5}\) | \(2.84874312\times10^{-5}\) |
| Absorbed Killing mass / \(M\) | \(1.27120604\times10^{-4}\) | \(1.27390259\times10^{-4}\) |
| Local marginal radius increment / \(M\) | \(3.38988276\times10^{-4}\) | \(3.39707357\times10^{-4}\) |
| Proper echo elapsed / \(M\) | 8.83805081199 | 8.83804639042 |
| Proper echo delay vs. blank / \(M\) | \(1.29060163\times10^{-3}\) | \(1.28618006\times10^{-3}\) |

The affine difference plus–minus is \(-2.39141\times10^{-7}M\), but the proper-clock difference is \(+4.42157\times10^{-6}M\). In that clock difference the signed light and emitter-rate contributions are \(+5.24709\times10^{-6}\) and \(-8.25514\times10^{-7}M\), respectively. Blank elapsed \(8.83676021036M\). The sign of the difference is stable at the four tested grid spacings for this emission. The nearly zero difference at \(v_e=7M\) does not have a resolved sign.

| \(h/M\) | \(10^6\Delta \tau/M\) at \(v_e=11M\) | Max finite-station mass residual / input energy | Max phase-difference mass residual / \(M\) | Final exterior energy closure error / input energy |
|---:|---:|---:|---:|---:|
| .05 | 3.82199 | .25623 | \(4.8622\times10^{-8}\) | .27116 |
| .025 | 4.21099 | .07716 | \(1.6786\times10^{-8}\) | .07967 |
| .0125 | 4.37620 | .01313 | \(4.6226\times10^{-9}\) | .01344 |
| .00625 | 4.42157 | .00184 | \(1.1881\times10^{-9}\) | .00188 |

Second-order upwind spatial differences, RK4 and numerical quadrature; near-horizon outgoing packet resolution makes the two coarse grids unsuitable for absolute budgets. The padded outer radius 36 instead of 30 reproduces the .025 main observables to rounding. The no-field control gives zero mass flux, affine loading, and optical correction; separate A/B fields satisfy the quadratic flux identity \(I_++I_-=2(I_A+I_B)\). The phase-difference convergence reports empirical resolution, not a rigorous continuum error bound. The finite time window does not capture arbitrary late tails. The code does not solve the scalar on its corrected metric; it omits \(O(\epsilon^4)\) response and the stress of the optical probes. No claim of publication novelty is made.

## Primary comparators and next gate

- [Burko & Ori (1997), PRD 56, 7820](https://doi.org/10.1103/PhysRevD.56.7820), §VI/Fig. 14: fully nonlinear RN scalar accretion. Horizon mass response is not new; the present calculation tests the inference from phase-resolved horizon budget to finite radar.
- [Kehle & Unger, arXiv:2410.16234](https://arxiv.org/html/2410.16234#S2.SS1), §2.1; [Mädler, Gannouji & Gallo (2025), PRD 111, 124015](https://doi.org/10.1103/f5fc-zpld): independent formulations of the spherical constraints and regular characteristic evolution.
- [Fu, Grado-White & Marolf, arXiv:1908.03273v2](https://arxiv.org/html/1908.03273v2#S3.SS2), §3.2: the aperture response there is angular and state-specific on the paired geometry. Its horizon branch, normalization, quantum source and endpoints cannot be replaced with this RN monopole.
- Independent review lenses: EF/clock derivation, primary-equation/novelty check, adversarial phase preparation and gauge checks. They agree on a limitation: equal initial *stress* is not a common full past followed by a local command.

**Advance criterion.** Retain this as a forward comparator; do not optimize a horizon proxy in place of a receiver observable. Next, use a prepared common reservoir and a finite, conserved phase actuator including reaction stress. Solve both branches with the same past on the *same two-mouth geometry*, transport the full angular and quantum support data, and compare finite clock events including both paths. Only a bit chosen after the common preparation and received before choice on the same clock, with losses counted, addresses the project goal.
