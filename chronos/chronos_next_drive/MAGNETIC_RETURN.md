# Magnetic return, passive support, and the clock-offset momentum test

**Decision.** The central massless fermion channel is not lost automatically in a leading flat two-mouth exterior. The first 2D open calculation with spin supports good forward flux in the center and shows a frequency-sensitive loss in one outlying sector. **This does not turn the stationary MMP throat into a shortcut.** There is a distance-based upper bound on the supporting winding source for *any* passive exterior in the projected chiral model. Adding a constant clock offset while retaining a static geometry makes the momentum equation harder, not easier, if backflow compensation uses NEC matter.

## Solve the exterior, not a prescribed loop

The field is the opposite point-monopole Maxwell exterior of [Maldacena, Milekhin & Popov, §3 and Appendix E](https://arxiv.org/html/1807.04726v3#S3). They estimate outer escape and approximate field-line following; their calculation of the scalar barrier in Appendix E temporarily drops the spin term. Use \(d=1\), \(h=[2(\cosh x-\cos\theta)]^{-1}\), \(\rho=h\sin\theta\), \(z=h\sinh x\). The flat three-metric is \(h^2(dx^2+d\theta^2+\sin^2\theta\,d\phi^2)\). Massless spatial Weyl conformal covariance and the polar-density rescaling give
\[
 [-i\sigma_3\partial_x-i\sigma_1\partial_\theta+\sigma_2 g(x,\theta)]\psi=E h\,\psi,\qquad
 g=(m-A_\phi)/\sin\theta,\quad
 A_\phi=\frac{q\cosh(x/2)\sin^2(\theta/2)}
                    {\sqrt{\sinh^2(x/2)+\sin^2(\theta/2)}}.
\]
The spin orientation here selects the Weyl block whose chiral mode runs from \(x=-b\) to \(+b\); the opposite block has the reversed port assignment. The spatial chart reverses orientation relative to \((\rho,\phi,z)\); do not identify this block with conventional positive chirality in the Cartesian frame without this sign. The reduced flux through an \(x\)-slice is \(\int \psi^\dagger \sigma_3\psi\,d\theta\); the physical norm uses \(h\) as a weight. A shift of axial gauge shifts \(m\) by the same integer as \(A_\phi\), keeping \(g\) unchanged. The exterior transfer in a common real port convention is not a physical Wilson phase around the completed loop.

An exact primitive of \(g\) is \(m\log\tan(\theta/2)+q\log[\cos(\theta/2)/(\cosh(x/2)+\sqrt{\sinh^2(x/2)+\sin^2(\theta/2)})]\). Exponential fitting on the staggered angular cells preserves the transverse index instead of doubling the chiral mode. The first-order equations in \(x\) use a current-preserving implicit midpoint transfer, solved as a global sparse linear system to avoid unstable ordinary marching of growing modes. Higher angular channels take their decaying branches into matched **frozen local port operators**. The angular domain spans the 2D exterior; near spatial infinity, an explicitly varied absorbing layer represents open radiation. The evanescent leads and removal term are not the physical RN-and-throat self-energy. There is no absorbing layer near the port surfaces.

Between each pair of spheres \(x=\pm b\) the minimum flat optical distance is \(D=\tanh(b/2)d\), not \(d-2r_b\) for the displaced centers. At \(b=4\), \(D=0.9640276d\). Compute the response below the first higher *port* propagation threshold and retain spatial virtual coupling to all grid channels. At real \(E\), one incoming chiral unit gives 1 = received chiral flux + far-layer absorption to within the discrete balance tolerance. In the open actual 3D problem, the unobserved outgoing flux must instead be accounted for at infinity. The band and domain are not a proof of its continuum limit.

### Results that distinguish flux from travel time

At \(q=16,b=4\) and the stated flat exterior:

| Sector \(m\) | Returned flux at \(Ed=0.35\) | At \(Ed=0.7\) | Low-frequency phase delay \(/(d/c)\) |
|---:|---:|---:|---:|
| 8.5 (central) | within \(2\times10^{-8}\) of 1 | within \(2\times10^{-8}\) of 1 | 2.0663 |
| 14.5 (near direct axis) | within numerical precision of 1 | within numerical precision of 1 | 1.1213 |
| 3.5 (long exterior path) | 0.983–0.984 on the two final absorber strengths | 0.319–0.320 | 5.436 |

With the same unit input packet in \(0.17\le Ed\le0.97\), **all-time unconditioned** received flux is approximately 1 for \(m=8.5\), versus 0.624 and 0.630 for \(m=3.5\) on the two meshes/absorbers. Packet-envelope peaks occur later by about \(2.06d/c\) and \(6.4d/c\) respectively. Those peaks are not causal fronts: bandlimiting gives the input tails before its peak. At the far edge (\(m=0.5,1.5\)) several real frequencies vary substantially as the outgoing layer moves; no physical escape coefficient is assigned there. Selected central sectors at \(q=64,128\) pass the same model-level current check, not a uniform \(q\to\infty\) estimate.

Controls: a uniform guide gives the exact discrete Cayley transfer, then converges to \(e^{2ib h_b E}\). Reflection gives \(t(E)=\psi(0)^\mathsf T\psi(0)\) in the aligned discrete bases (transpose, **not** a probability at real energy), and \(t(i\kappa)\ge0\). Negative-frequency conjugation and real/imaginary low-frequency slopes agree to the computed precision; the finite port changes phases as expected when it is moved. A second [exact free outgoing lead oracle](../../research-mission/magnetic-return-verification/lead-oracle-results.json) checks Hankel and Bessel normalization, not a solution of the two-monopole operator. For a conservative model at large \(m\), the [independent shell estimate](../../research-mission/magnetic-return-verification/ANALYTIC.md) also bounds **net** far occupancy during finite time, but cannot infer capture by the receiving mouth. [Open solve and sweeps](../../research-mission/magnetic-return-verification/exterior-results.json) · [Packet](../../research-mission/magnetic-return-verification/packet-results.json) · [Prior art and primary sources](../../research-mission/magnetic-return-verification/PRIOR_ART.md).

## Winding source with an actual exterior amplitude

Let \(E=i\kappa\), \(\kappa>0\). For a passive exterior, \(\nabla\cdot j=-2\kappa\rho\), \(|j|\le\rho\). Multiply by \(e^{2\kappa f}\) for \(f=\min(\operatorname{dist}_{\rm opt}(\cdot,\text{input port}),D)\). Its weighted divergence is nonpositive. Integrating over the volume, including outgoing radiative and decaying passive traces, proves \(\|{\cal T}(i\kappa)\|\le e^{-\kappa D}\). In mirrored bases the independent Euclidean mixed-current identity identifies it with a positive Gram operator on the middle plane. These results do not assume adiabatic following or a gap, and conserve the directionality of the Weyl ports. They require a passive, fixed exterior with no conversion to a further returning source left outside the rank-\(q\) seam.

Close *only* the chiral seam with length \(T=\pi\ell\), projected chiral propagator and fixed unitary or contractive phase \(U\). Compare to the identical exterior with the seam open. In the feedback determinant the exterior scattering and environment are integrated first: as the propagator has support only on the returning chiral projector, the determinant reduces by the block triangular identity to \(\det(I+e^{-\kappa T}U{\cal T})\) when using the AP sign convention. All higher modes must still affect \({\cal T}\) in the exterior calculation; this is **not** the determinant for a throat that also closes higher eigenchannels. The antiperiodic (AP) spin specification and Wilson phase discussed in [MMP §5.2](https://arxiv.org/html/1807.04726v3#S5.SS2) are physical gluing data. The numerically aligned real port phase by itself does not establish them.

For three sampled sectors with \(T=8d\), the *conditional* winding support under the AP closure is **45.07%, 79.33%, 96.58%** of the ideal shortest-exterior-path values (respectively \(m=3.5,8.5,14.5\)). Much of the difference reflects longer optical paths, not just leakage. The two integrations and angular/axial grids are in the result file. The omitted **frequency integral beyond** the computed tail is bounded by passivity, but spatial discretization and port model are not interval-validated. This is not a sum over all magnetic sectors or a physical four-dimensional RSET.

### A shortest-throat floor, independent of measured phase or loss

If \(|z|\le r<1\), \(\Re[z/(1+z)]\le r/(1+r)\). Apply this to eigenvalues of \(e^{-\kappa T}U{\cal T}\), bounded by \(r=e^{-\kappa(T+D)}\), and use \(\int x/(e^x+1) dx=\pi^2/12\) over \(x\ge0\). The largest winding contribution to \(dE/d\ell\) (two chiralities) is \(q\pi^2/[6(T+D)^2]\). Retain the positive \(q/(24\ell)\) term in [MMP Eq. (5.44)](https://arxiv.org/html/1807.04726v3#S5.SS5) and \(A/\ell^2\), \(A=r_e^3/G\). In the same fixed leading stationarity calculation,
\[
 4 \frac{T^2}{(T+D)^2} \ \ge\ 1+\frac{3d_0}{T},\qquad d_0=\frac{16\pi r_e^3}{qG}.
\]
The previous constant-unitary or field-line restriction is not needed. Even at \(d_0/D=0.1\) the minimum possible \(T/D\) is 1.2551; at \(d_0/D=1\) it is 2.6776. A passive resonant exterior cannot **shorten** this floor. The theorem holds at fixed exterior and gluing while varying \(T\), with no other active support and the leading anomaly and classical term unmodified. It is not an impossibility theorem for dynamical throats.

## Imposed clock offset: the extra support carries momentum

For a thought experiment keep the same fixed local metric and port response, and shift the clock identification by constant \(\Delta\). In the controlled mirror/AP case the two positive magnitude integrals of the *negative* chiral stresses are
\[
 I_\pm=\frac1\pi\int_0^\infty \kappa
     \sum_m\frac{t_m(i\kappa)e^{-\kappa(T\mp\Delta)}}{1+t_m(i\kappa)e^{-\kappa(T\mp\Delta)}}\,d\kappa ,
 \quad T+D>|\Delta| .
\]
These are optical two-dimensional energy-density/longitudinal-pressure units, not \(dE/d\ell\); the latter has an extra factor \(\pi\). They are the winding contributions, which are constant on free chiral optical segments. For \(\Delta>0\), \(I_+>I_-\), so the axial energy current is nonzero unless all return channels vanish. It is negative in the selected orientation (\(T^{tx}=I_--I_+\)), while the static diagonal field equation and radial Maxwell require zero total flux. The anomaly and the reference pressure are even under exchange. If the common electric Wilson variable is left to minimize this conditional energy, the aligned AP phase minimizes it at each \(\kappa\) for positive \(t_m\); changing that physical phase is not a free means of creating counterflow without altering the source.

**Even adding NEC-respecting compensating matter does not buy the stronger chiral source.** In a local static orthonormal frame \(N_\pm=T_{ab}k_\pm^ak_\pm^b\), \(k_\pm=e_{\hat t}\pm e_{\hat y}\). No total flux forces \(N_+^{\rm tot}=N_-^{\rm tot}\). If the extra matter obeys radial NEC then \(N_\pm^{\rm tot}\ge N_\pm^{\rm vac}\) separately, so the remaining negative source can never exceed the less-negative direction. In optical density units the largest compensable winding support is \(2\min(I_+,I_-)\le q\pi/[6(T+D+|\Delta|)^2]\). In the calculated central sector \(m=8.5,T=8d,\Delta=2d\), ignoring momentum would suggest **+12.69%** more support. Imposing this local NEC compensation limits support instead to **69.59%** of the untwisted value.

An independent focusing check avoids differentiating the energy of arbitrary added matter. For the static proper-radius metric, the zero-flux radial equation is \((R_y/N)_y=-4\pi G (R/N)(\rho+p_y)\). With the same leading \(R=r_e,N=(r_e/\ell)\cosh(y/r_e)\), the weight integral per half is \(\int dy/N^3=\pi\ell^3/(4r_e^2)\), and matching \(R_y/N:0\to1\) requires a weighted magnitude of optical negative stress \(2\pi^2r_e^3/(G T^3)\). The anomaly contributes \(q\pi/(24T^2)\) of the opposite sign. Hence under these leading throat assumptions
\[
 4\frac{T^2}{(T+D+|\Delta|)^2}\ \ge\ 1+\frac{3d_0}{T}.
\]
For \(d_0>0\) this implies **\(T>D+|\Delta|\)**, so the earliest geometric same-clock loop in this model takes at least \(T+D-|\Delta|>2D\), not a negative interval. The condition is a local null-focusing/source bound; it is **not** an inequality for \(dE_\mathrm{extra}/dT\) of arbitrary NEC matter, nor does it hold if the compensator changes the geometry, the state, the leading anomaly, or the closed propagator. We have not followed an evolving state through a chronology horizon.

[Clock-output holdouts](../../research-mission/magnetic-return-verification/clock-results.json) · [Code](magnetic_return.py) · [Research decision and independent checks](../../research-mission/magnetic-return-verification/COUNCIL.md).

**Next discriminator.** Near-unit returned fermion flux in the middle is worth matching to the physical RN collars; it is not the bottleneck of the static clock proposal. A credible attempt to change the travel budget now needs an explicitly source-supported *dynamical* clock cycle, or a new consistent counterflow source that does not satisfy the positive-NEC compensation assumptions of this bound. Test the momentum constraint and finite preparation **before** transporting a packet, using the coupled gravitational/charged-field stress and an unconditional same-clock earlier-choice/receipt readout. A fitted static offset, phase delay, or postselected resonance does not qualify. AI-assisted derivations and controlled calculations; no priority claim or physical observation.
