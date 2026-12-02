# Spin-retaining exterior anchor for magnetic return

**Why this experiment:** The neutral-source test rejected the sampled static shoots. The next source hypothesis is a charged-fermion return through the exterior of the MMP system, not a dial on the scalar trial. The existing constant-unitary and massive one-dimensional return calculations do not supply the frequency-dependent scattering matrix. This step supplies an exact *transverse slice control* and a computational cutoff discriminator before attempting that matrix.

### Exact meridional operator and transverse modes

Use the leading flat exterior with opposite point monopoles at \(z=\pm d/2\), flux integer \(q>0\), and absorb the probe charge into \(A\). In the axial gauge of [Maldacena–Milekhin–Popov, Eq. (3.13), Appendix E](https://arxiv.org/html/1807.04726v3#A5), for \(|z|<d/2\) write \(a_\pm=d/2\pm z,\ r_\pm=\sqrt{\rho^2+a_\pm^2}\), \(A_\phi=(q/2)(a_+/r_++a_-/r_-)\). A spin-frame rotation by \(\phi/2\) and the factor \(\rho^{-1/2}\) reduce a Weyl Hamiltonian to
\[
 H_m=-i\sigma_1\partial_\rho-i\sigma_3\partial_z+\sigma_2 W,\quad
 W=(m-A_\phi)/\rho,\quad
 H_m^2=-\partial_\rho^2-\partial_z^2+W^2+\sigma_3 W_\rho-\sigma_1 W_z.
\]
The half-integer azimuthal label \(m\) here is in the gauge vanishing at infinity; shifting an axial gauge patch shifts \(A_\phi\) and \(m\) together. This is a kinematic Dirac benchmark on the leading Maxwell exterior, not a matter source solving the Einstein equations. Keep the Pauli terms: the scalar barrier of Appendix E explicitly neglects spin at the point where it estimates escape.

Freeze \(z\) and reduce the transverse \(\rho\)-operator; its favorable spin component is \((- \partial_\rho+W)(\partial_\rho+W)\). With norm \(d\rho\), its normalized zero mode is proportional to
\[
 \rho^{-m}\left[\frac{\rho}{r_++a_+}\frac{\rho}{r_-+a_-}\right]^{q/2}.
\]
It goes as \(\rho^{q-m}\) on the axis in the rotated radial normalization and as \(\rho^{-m}\) at infinity. There are exactly \(q-1\) transverse zero modes per Weyl field, \(m=3/2,\ldots,q-1/2\), consistent with the [Aharonov–Casher integer flux count](https://doi.org/10.1103/PhysRevA.19.2461); \(m=1/2\) is marginal and not square integrable. This is **not** the \(q-1\) unscreened combinations of the [spherically reduced Schwinger throat problem](https://arxiv.org/html/2606.12528v2#S4.SS3.SSS1); those count different physics. The essential transverse spectrum reaches zero because the potentials fall off. There is no uniform spectral-gap protection of a return map.

### Quantified cutoff and axial-change checks

At the midplane set \(s=[\rho/(\sqrt{\rho^2+d^2/4}+d/2)]^2\). The probability density is proportional to \(s^{q-m-1/2}(1-s)^{2m-2}(1+s)\), a normalized weighted sum of two beta laws. For a computational disk of radius \(20d\), the sum of omitted probabilities over the transverse projector is **102.118 trace units out of 4095** for \(q=4096\), about **2.494%**; the \(m=3/2\) mode still has **26.42%** of its norm outside \(4096d\). These are norms outside a *frozen slice disk*, not amplitudes of escaped propagating fermions. Because outer flux lines have much longer optical paths, this does not assign 2.494% error to the force.

For a normalized real transverse mode the diagonal Berry connection along \(z\) is zero in this frame. The gauge-fixed projector metric is \(g_{zz}=(q^2/4)\operatorname{Var}(1/r_- - 1/r_+)\) by differentiating the exact wavefunction. At \(q=4096,\ m=2048.5,\ z=0.4d\) it gives \(g_{zz}d^2=4374.71\). The magnitude includes motion of the transverse center in this coordinate basis, so it is **not** an adiabatic error or leak estimate; it is a check of couplings a continuum computation cannot silently drop. Verify the analytic metric with an independent finite-difference normalized overlap and split quadrature at 15 \((q,m)\) profiles. The reflection plane has zero first derivative and nontrivial curvature of the projector. [Code](magnetic_slice.py) · [Results](magnetic-slice-results.json).

**Next make-or-break computation:** impose flux-normalized two-mouth and outgoing far-surface traces in the full meridional operator, explicitly keeping continuum modes and spin/gauge patch continuity. Match overlap spheres \(r_e\ll r_b\ll d\), and demonstrate inward/outward current balance and cutoff convergence starting with middle angular sectors and a separate fringe treatment. Then, and only then, compute the open-link-subtracted Euclidean determinant, its throat-length derivative, and the unconditioned real-frequency return. Neither a transverse zero mode nor the scalar barrier alone establishes even one usable return channel, much less physical past receipt.
