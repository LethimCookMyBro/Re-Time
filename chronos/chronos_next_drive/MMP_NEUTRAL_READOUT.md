# A causal neutral readout on unequal magnetic returns

**Decision.** A trace-free angular drive is not generally electrically dark
after a circuit on the MMP dipole. A pair of smooth axisymmetric drives can
cancel the returned spherical singlet in the time-independent free-LLL
network while leaving a measurable relative profile in that network. The
cancellation is not protected when the flight relation changes during the
pulse. This is an optimistic forward-readout baseline, not a dynamical
Maxwell/Einstein solution and not a past signal.

## A gauge-invariant source and its actual constraints

Work with c=hbar=1 and positive exterior Killing time. In the spherical
throat, couple a neutral external profile \(a_\alpha(t,s)F(\cos\theta)\)
to the gauge-invariant Dirac vector bilinear. For a density drive let
\(a_t(t,s)=f(t)v(s)\) with \(v'\ne0\): a pure gradient would not launch the
intended response. This is an ideal operator source with a specified physical
axis, not a constructed electromagnetic antenna. A real electromagnetic
actuator would require a conserved four-dimensional source, its return
currents, and induced-displacement and radiation effects. In the ideal
reduction a directional launch can couple to \(j^t+j^x\); a density-only
drive generally launches both directions. A common causal launch kernel
for the two calibrated addresses preserves the convolution identity below,
but differing kernels must be included in the return calibration.

For integer \(q>0\), the monopole LLL transforms as \(j=(q-1)/2\).
With \(z=\cos\theta\), \(t=(1+z)/2\) and magnetic number \(m\), the
diagonal angular average is the beta expectation with
\(a=j+m+1,\ b=j-m+1\). The addition theorem fixes the trace to \(q\) times
the spherical mean. In particular \(P_1\) projects to \(m/(j+1)\), while
\(P_2\) projects to \([3m^2-j(j+1)]/[(j+1)(2j+3)]\).
Use two smooth even source profiles
\[
 F_1(z)=(1-z^2)^p(z^2-1/(2p+3)),\quad
 F_2(z)=(1-z^2)^p(z^4-3/[(2p+3)(2p+5)]).
\]
They have zero mean, no \(l=1\), and vanish at the polar endpoints.
Multiplication by \((1-z^2)^p\) tilts the beta law to \(a+p,b+p\)
with a closed factorial prefactor; this avoids subtracting nearly
equal high-order polynomial moments. QR normalizes the two projected
flavor vectors \(C\), without changing the spanned physical profiles.
These are not independently controllable microscopic flux labels.

The common spherical \(U(1)\) screens \(u=(1,\ldots,1)/\sqrt q\) in the
shared-Maxwell reduction, not the linear combinations orthogonal to it
([Freivogel, Fumagalli & Tomašević §4.3.1](https://arxiv.org/html/2606.12528v2)).
A dipolar \(P_1\) drive is not a clean alternative: its \(J_z\) projection
lies in the gauged rotation sector of [MMP Appendix A.1](https://arxiv.org/html/1807.04726v3).
Higher angular photons and metric perturbations are separate couplings.

### A local photon-pole check, not full return matching

For normalized \(Y_{l0}\), the finite-flux projected norm is
\[
 W_l=\operatorname{Tr}[(P_{\rm LLL}Y_{l0}P_{\rm LLL})^2]
 =\frac{q}{4\pi}\prod_{k=1}^l\frac{q-k}{q+k},\qquad l<q.
\]
One way to derive it is the covariant coherent-state kernel
\(s^{q-1}\) with \(s=(1+\hat n\cdot\hat n')/2\); its \(l\)th eigenvalue
is \(q\int_0^1s^{q-1}P_l(2s-1)\,ds\). Rodrigues integration by parts gives
the product. [Eck & Wang](https://arxiv.org/abs/2602.15025v3) give a
projected density algebra comparator. The test independently compares
the \(l=2\) norm with direct finite-q beta moments.

Freeze the constant-radius sphere and keep one axisymmetric Proca
multipole with \(M_l^2=l(l+1)/r_e^2\). Linear bosonization couples the
normalized relative scalar by \(\kappa_l A_a\epsilon^{ab}\partial_b\chi\),
with \(\kappa_l^2=g^2 W_l/(\pi r_e^2)\). Integrating the transverse
Maxwell component gives the local Euclidean quadratic kernel
\(p_E^2[1+\kappa_l^2/(p_E^2+M_l^2)]\). Thus the massless pole residue
is \(R_l=M_l^2/(M_l^2+\kappa_l^2)\), the partner gap is
\(\sqrt{M_l^2+\kappa_l^2}\), and \(l=0\) has no massless pole.
This fixed-geometry Gaussian check does not include the companion metric
modes, angular photon mixing, radial impedance or the angular Ward
completion outside the core. In particular it is NOT a transfer factor
multiplied into the free ray network.

There is a readout trade-off even in this one-multipole limit. If the usable
exterior frequency \(\omega_{\rm hi}d\) is fixed and we require it to lie
within a fraction \(\varepsilon\) of the local heavy gap at the throat
(the central lapse is \(r_e/\ell\)), then
\[
 R_l\le l(l+1)\left[\frac{\varepsilon\,d}
 {(\omega_{\rm hi}d)\ell}\right]^2.
\]
Opening a larger frequency margin by increasing \(q\) need not improve
the normalized current signal. This is an oscillator residue bound, not
an impossibility theorem for all detectors: the physical source matrix
element, permissible power and receiver noise must also be specified.

## Retarded circuit and cancellation theorem

Re-use the leading dipole path lengths \(dF_{\rm dip}(\nu_m)\) from MMP
Appendix D, with semiclassical equal-flux cell centers and a shared through
time \(T=\pi\ell\). These are the leading expressions used in the branch
energy, with RN/exterior collar corrections neglected compared with \(d\).
Only \(\nu\ge0.2\) contributes to the delay model. Treat smaller-\(\nu\)
lanes as lost, not as independently traversable. Independently compute an
upper bound on the omitted preparation norm for any superposition of the
two addresses from \(\lambda_{\max}(C_{\rm omit}^{T}C_{\rm omit})\).
It bounds the omitted contribution's energy in a passive extension;
it does not bound changes to all retained channels or interference.

Let \(D_m(\omega)=e^{i\omega d F_{\rm dip}(\nu_m)}\) on retained
lanes, zero otherwise (the shared throat delay can be factored out).
The current is a periodic bilinear even when the constituent spinor has
an antiperiodic phase. The projected first-return row to the singlet is
\(H(\omega)=u^T D(\omega)C=(H_1,H_2)\). A fixed nonzero angular pattern
with nonzero retained support cannot be dark across an open frequency
interval when all retained delays are distinct: the analytic exponential
sum would vanish identically, and the Vandermonde system of its derivatives
would force all retained coefficients to vanish. For equal-delay groups
only the sums within each group must vanish.

There is a constructive **causal** way out for a time-independent link.
Let \(h_i\) be the impulse response of \(H_i\), and set the two source
waveforms to \(a_1=h_2*f,\ a_2=-h_1*f\) for an independent compact input
\(f\) chosen at time zero. Both impulses are retarded, so this recipe waits
for delays; it never reads the future. The returned singlet equals
\((h_1*h_2-h_2*h_1)*f=0\). This remains true for any two calibrated causal
linear time-invariant return kernels, not just free rays. It doesn't imply
the returned relative readout \(C^T D C\,a\) vanishes; that is computed
separately. It doesn't make later windings dark automatically.

A constant shared time translation multiplies both return kernels by the
same Fourier phase and does not spoil the algebra. A launch-time-dependent
arrival map \(t_{\rm arr}=b_m+(1+\epsilon)t_{\rm launch}\) is different.
In the controlled stretch fixture the leading residual is proportional to
\[
 \epsilon\,\omega[H_1 H'_2-H_2 H'_1]\tilde f(\omega)
\]
(up to a shared phase and normalization). Thus the generic leakage power
is quadratic in a small drift. This stretch is a sensitivity test of the
precalibrated encoder, not a way to create a physical mouth offset or a
calculation of the drift caused by an orbit.

## Numerical branch, pulse, and controls

The leading stationary branch is solved from [MMP Eq. (5.47)](https://arxiv.org/html/1807.04726v3):
\(r_e^2=\pi q^2G/g^2\), \(\ell_0=16r_e^3/(Gq)\) and
\(d/r_e=(\ell_0/r_e)^{5/6}\). In the kernel calculation \(q=2^{19}\),
\(g=0.3\), with an exactly massless charged fermion (not an identification
with Standard Model matter). Use the leading throat LL gap \(\sqrt{q+1}/\ell\)
and the conservative centerline exterior gap
\(\sqrt q/[d(1+1/\nu_{\min})^{3/2}]\) from the point dipole.
For the latter, the two monopole distances are bounded by
\(d(1+1/\nu_{\min})\) on the line and
\(|q_{\rm probe}B|\ge qd/[2(\max r_\pm)^3]\).
This checks a centerline hierarchy; finite transverse confinement, leakage,
relative contamination by photons and source power are not certified.

Use a smooth compact sinusoidal-envelope profile with \(\omega_0 d=.65\)
and estimate spectral derivative energy above \(\omega d=.95\). This is
not an exact frequency window; no compact pulse can have both exact
finite time support and exact finite frequency support. Delay kernels are
built by causal adjacent-bin interpolation and ordinary convolution;
they have no cyclic FFT wrap. FFT is used only to estimate spectral tails.
Convolution of positive-delay impulses fixes causal support, independently
of pulse shape. Coarse/fine runs halve the bin width and compare the
numerical response with the exact phase sum at the carrier.

Zero link and ideal RN absorber are specified null-port controls:
with the exterior link removed there is no return; an absorbing RN horizon
does not supply an opposite through port. This does not yet subtract an
electromagnetic signal along a real ordinary-exterior route. For a real
experiment compare otherwise-identical open and throat-cut preparations,
with such backgrounds held fixed. Time in the output is t/d with the
reference station on the unit-lapse segment; all observed returns are
after the preparation. No simulated phase or path length establishes
backward transmission.

At the measured stationary root \(\pi\ell/d=93.48261\),
the orbit parameter \(\Omega\ell=0.0177\).
The chosen band edge is 0.039 of the conservative
LL gap but 0.816 of the local dressed partner gap,
so not parametrically low relative to the latter. The quadrupole pole
residue is 0.0049949. The example preparation
budget of 32 quanta at the edge is 2.81%
of the leading binding energy, before any real actuator or losses.
The encoded pulse's computed derivative-energy tail above band is
2e-05.

| Taper p | Omitted energy upper bound | Fixed drive singlet energy | Encoded relative readout | Encoded launch vs same raw waveform |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 0.0378709 | 0.0878258 | 0.514375 | 0.151307 |
| 7 | 0.000115337 | 0.0369293 | 0.728153 | 0.0925809 |
| 11 | 1.33762e-07 | 0.0166782 | 0.830002 | 0.0491159 |

All returned ratios except the last column are normalized to that preparation's
launched chiral energy. The table numbers are not end-to-end apparatus
efficiencies. The p=7 encoded singlet fraction is 2.71e-30
(numerical roundoff); at 2% imposed drift it is 2.4e-06.
The 2% drift signal is smaller than the p=7 allowance for omitted lanes;
its numerical value cannot be presented as an observable prediction for
an uncalibrated physical aperture. A sharper taper can lower the allowance
at the price of lower launch amplitude. The refined ideal relative return
peaks at +132.10261 d/c, and the computed prefront
is exactly zero. A scan with larger integer q makes the local partner more
cleanly separated but lowers the pole residue; no propagation or apparatus
efficiency is inferred solely from that scan.

For dimensional scale only, using the leading branch relation and standard
Planck length gives r_e=5.01e-29 m, d=5.69e-22 m, and the formal mass
of each extremal mouth 0.0674 kg. The carrier is then 2.25e+14 eV and
the ideal late return delay 2.51e-28 s. This illustrates that a good
dimensionless hierarchy is not a realizable preparation or a useful
controllable clock displacement by itself.

## Prior art, limits, and next discriminator

The gapless local neutral branch is prior art, including
[Sadhukhan's axial system](https://arxiv.org/html/2610.09847v2)
and [polar companion](https://arxiv.org/html/2609.33511v2).
In the axial paper §§9.2 and 11 the ambient closure and the unknown
second-order mouth terms both act on the neutral threshold state;
the sign distinguishing a growing bound mode from a virtual state is
not determined. Our unequal-path cancellation is an application of
causal convolution, not priority for coding or the local neutral mode.

Next solve the retarded **ambient/collar response matrix** including its
stored energy and radiation, and project it on that threshold state.
Vary the collar matching and compare with the bottleneck from the local
pole; do not treat an ideal unitarity-selected mode or negative time
shift as a physical actuator. The differential clock experiment remains
contingent on an independently driven solution with an unconditioned
receiver, the same state supplying the geometry, and initial-data control.

Three independent Codex advisors checked Ward/projection and the rotational
sector, the physical-parameter hierarchy, and current primary prior art
and the missing ambient transfer. Their cross-check excluded the tempting
P1 drive and the identification of gapless with unit-strength readout.
No external-model diversity or complete systematic review is claimed.

Run from the workspace root with Python 3.11 and NumPy:

    python -B chronos/chronos_next_drive/mmp_neutral_readout.py --output research-mission/mmp-neutral-readout-verification/results.json
    python -B -m unittest discover -s chronos/chronos_next_drive -p test_mmp_neutral_readout.py
