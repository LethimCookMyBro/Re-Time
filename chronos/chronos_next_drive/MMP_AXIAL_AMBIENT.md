# Axial neutral threshold: a mouth positivity proof and ambient matching audit

## Decision

There is an exact positive quadratic-form certificate for the isolated
leading axial RN mouth system of [Sadhukhan v2, §§7.4, 9.2](https://arxiv.org/html/2610.09847v2).
It includes the finite-q terms of Eq. (7.19) and arbitrary positive
Schwinger mass in that operator. It does not determine the actual
two-mouth stability pole. A causal free return link gives zero static
load on equal **transported canonical** traces, but the actual axial
threshold carries persistent current, displacement and metric components.
It is not a static constant boson or just an injected free particle.
The ordinary reference flux at an artificial RN cut is much larger than
the suspected threshold weight: retaining it on one side only can
impose either an apparent stabilizing or an apparent destabilizing shift.

The following are three separately verified pieces, not a splice assumed
to be an exact solution: the original axial mouth operator, the passive
line response, and the flat 3D magnetostatic response for a conserved
aligned current. No physical past signal is implied.

## The exact \(\alpha^0\) axial mouth form

Use \(a=l(l+1), b=a-2>0, S=m_S^2>0\). In \(r_e=1\) units let \(N=1-2GM/r+1/r^2\)
and \(x=r_*,\,d/dx=N\,d/dr\). Take the potential from (7.18)+(7.19)
with prefactor \(N/r^3\) in \(Z=(\Psi_g,\Psi_D,\Xi)\).
The canonical matrix is \(G=\operatorname{diag}(b,1,aS)\), so the flux
is \({\rm Im}(Z^\dagger G\partial_x Z)\). Use
\(B=\operatorname{diag}(-\sqrt b,-1,\sqrt{aS})\) to symmetrize and orient
the variables. Set \(V_c=BVB^{-1}\). The off-diagonals are nonpositive
for \(q\ge2,r\ge1\) where \(N\ge0\): the only sign check beyond the original
RN coupling is \(r-2/(qr)\ge0\). In this basis the exact threshold
vector (9.2) is
\[
 u=BZ_0=\left(\frac{(2+a/q)S}{\sqrt b\,r},\, S,\,\sqrt{aS}\right)^T>0.
\]
Direct substitution gives \(u''=V_cu\), including finite \(1/q\) coupling.
Only the first component has a radial derivative; for it,
\(u''_g=N(2N-rN')u_g/r^2\).

For any test vector \(z_i=u_i f_i\), integration by parts gives the exact
ground-state representation
\[
 \int (|z'|^2+z^\dagger V_cz)\,dx
 =\int\!\left[
 \sum_i u_i^2|f_i'|^2+
 \sum_{i<j}(-V_{c,ij})u_i u_j|f_i-f_j|^2
 \right]dx+
 \left[\sum_i\frac{u_i'}{u_i}|z_i|^2\right]_{\rm ends}.
\]
This is a cooperative ground-state transform applied to the published
matrix, not a claim of general matrix-method priority. The identity
proves nonnegativity with compact support (and the corresponding
Friedrichs form), even where the pointwise potential has a negative
eigenvalue. The bounded solution on the isolated open mouth is not an
L2 normalized eigenfunction at threshold. This upgrades the leading
operator's finite-box test for negative spectrum; it does not extend it
to the \(O(\alpha^2)\) physical background or arbitrary boundary loads.

For the reference continuation at an outer cut \(r_b\), the bounded
solution gives \(D_{\rm ref}(0)u_b=-u'_b\), since the exterior domain's
normal points into the excised mouth at its inner boundary. The mouth
collar contributes \(+u'_b\); these cancel when it is the same equation.
The projected exterior term **by itself** is \(+N(r_b)u_g(r_b)^2/r_b\).
Normalize by \(|u(r_e)|^2\) to compare with the known throat-scale weight.
The exact balance of opposite reference conormals does not imply the
same vanishing for a *different* physical exterior. The transport
problem needs \(\delta D_{\rm ext}=D_{\rm ext}-D_{\rm ref}\) in the
same canonical variables (and corrected variational conormals at
nonzero order), not the raw exterior port energy.

## Conditional retarded return kernel

In a massless independent boson line of length \(L\), solve
\(u''-s^2u=0\) with \(s=-i(\omega+i0^+)\) and outward derivative
\((-u'(0),u'(L))\). The Dirichlet-to-Neumann map is
\[
 K(s,L)=s\begin{pmatrix}\coth(sL)&-\operatorname{csch}(sL)\\
                     -\operatorname{csch}(sL)&\coth(sL)\end{pmatrix}.
\]
For positive real \(s=\kappa\) its eigenvalues are
\(\kappa\tanh(\kappa L/2)\) and \(\kappa\coth(\kappa L/2)\).
The real part of the impedance eigenvalues \(K_\pm/s\) is positive for
\({\rm Re}\,s>0\), so the scalar link is passive. The off-diagonal
\(-2s\sum_{n\ge0}e^{-(2n+1)sL}\) is retarded and first has support at \(L\).
This is the ordinary interval construction in
[Kuchment & Zhao, §IV](https://arxiv.org/abs/1907.03035).
No fermionic antiperiodic sign is inserted into a current bilinear.

Equal intrinsic traces give exactly zero DC load for each line.
General oriented endpoint amplitudes \(c_L,c_R\) get the nonnegative
term \(|c_L-c_R|^2/L\). Current reported in local outward coordinates
has a sign flip between the mouths. With both polar axes along the same
global z, the ideal dipole maps the two polar cosines to \(\pm(1-\nu)\);
a static multipole of outward current must match with relative sign
\(-(-1)^l\) in those conventions. This is distinct from an equality of
unoriented numerical vectors. Neither zero net electric charge nor
\(E_\parallel=0\) alone implies a vanishing canonical column.

Use \(w_l(\nu)=(2l+1)P_l(1-\nu)^2/2\) for a normalized single
multipole projection in this ideal independent-line model.
[MMP Appendix D](https://arxiv.org/html/1807.04726v3) supplies the
point-dipole geometry. For far trajectories
\(L/d\sim C/\nu\),
\(C=2+\operatorname{asinh}(\sqrt3)/\sqrt3\).
Integrating the symmetric eigenvalue over a smooth weight with
\(w(0)>0\) down to zero gives
\[
 \overline K_+(\kappa)=\frac{w(0)Cd}{2}\,
 \kappa^2\log\!\frac1{\kappa d}+O(\kappa^2d).
\]
Proof: split \(\nu\lesssim\kappa d\) (integrated contribution
\(O(\kappa^2d)\)) from \(\nu\gg\kappa d\) (linear tanh with integrable
remainder and logarithmic \(L\)-moment). For cutoff \(\nu_c>0\) use
\[
 0\le \kappa^2\langle L\rangle/2-\overline K_+
 \le \kappa^4\langle L^3\rangle/24.
\]
The formal infrared logarithm is not a dispersive instability and is
cut off when \(\kappa L_{\max}\ll1\). Omitted or slowly orbiting lines
are not equivalent to a radiating open load. The numerical projection
also contains substantial \(l=2\) versus \(l=4\) off-diagonal response,
so one projected scalar is not a spectrum of the rotating system.

## Actual flat magnetostatic component for aligned current

Set \(A_\phi=\psi=(q/2)\nu\) in the axisymmetric flat point dipole.
In cylindrical radius \(\varrho\),
\(\mathbf B_p=\nabla\psi\times\nabla\phi\). A conserved steady
aligned current has a toroidal perturbation
\[
 \delta\mathbf B=I(\psi)\nabla\phi,\qquad
 g^2\mathbf J=I'(\psi)\mathbf B_p.
\]
These solve both static Maxwell equations in the clipped exterior;
regularity and the given poloidal current fix the toroidal field.
The field has \(E_\parallel=0\) and nonzero stored magnetic energy.
For \(I=A\int_0^\nu P_l(1-u)\,du\) and the corresponding oriented data
at both mouth spheres,
\[
 E_B=\frac{\pi A^2d}{g^2}\int_{\nu_c}^{2}\!
 \left[\int_0^\nu P_l(1-u)\,du\right]^2
 \left[\int_{\rm clipped\ line}\!
 \frac{ds'}{\varrho'^2\,b'}\right]d\nu ,
\]
where primed spatial coordinates are in units of \(d\) and
\(b'=|\mathbf B_p|/(q/(2d^2))\). This follows either by changing from
cylindrical volume to flux coordinates or by direct integration of
\(I^2/\varrho^2\). The \(\nu\to0\) energy is finite: \(I=O(\nu)\) and
the line integral is \(O(\nu^{-2})\). The cutoff restricts the energy integration;
it does not insert a current sheet at the discarded flux boundary.
The solver computes the actual point-dipole coefficient; an independent cylindrical quadrature and
finite differences verify energy and Ampere's curl separately.

This is not the unknown signed canonical pole shift.
Sadhukhan Eq. (6.38) has \(\Xi\propto\dot X\) for the physical
current; the threshold corresponds to \(X=X_1t\), not \(X={\rm const}\).
The change from \(X\) to \(\Xi\) is singular at \(s=0\).
An action computed in \(X\) cannot be added as a DC Robin term in
\(\Xi\) without transforming its kinetic term, constraints and
Maxwell/matter work. Gravitational and matter responses and radiative
boundary matching are absent from the static toroidal field.

There is also a sector check before an instability calculation.
A closed independent line with derivative-only boson action and fixed
holonomy has a conserved momentum
\(P_j=\pi^{-1}\oint(\dot\chi_j+A_{s,j}^{\rm eff})\,dx\), with sign
of the potential fixed by the chosen orientation. A perturbation
proportional to \(e^{\kappa t}\), \(\kappa\ne0\), must have
\(\delta P_j=0\) under this assumption. In the fixed-metric passive Maxwell
model, eliminating the magnetostatic field for nonzero uniform rates
\(u_j\) gives
\(\sum u_jP_j=\sum L_j u_j^2/\pi+\langle J,K_{\rm mag}^{-1}J\rangle>0\),
with Maxwell energy operator \(K_{\rm mag}\) on the physical transverse
subspace at fixed holonomy. Thus its static family changes conserved
sectors; its presence is not by itself a growing perturbation of a
prepared state. Per-line shift symmetry may be broken by mixing or loss
in the full MMP geometry. This argument does not assume that it survives.

## Numerical discriminators and stability status

Use the previous leading stationary branch \(q=524288,g=0.3\),
comparing the reported (9.4) attractive throat scale
\(W_{\rm th}=-\pi^2\alpha^2S/(2\mathcal H r_e)\), not assuming the
unknown matched mass coefficient. Let \(W\) denote a **signed** total
static weight, and inside a frozen scalar equal-end benchmark solve
\[
 F(\kappa)=W+\pi\ell\,\kappa^2+2\overline K_+(\kappa)=0.
\]
The load is nonnegative and increasing, so a positive real root
exists iff \(W<0\) in this scalar comparator. Passive delay alone
lowers such a growth rate but does not decide \(W\). For a compact
normalized threshold the first spectral shift has the sign of \(W\);
\(\omega^2\simeq W/\|z_0\|^2\) and \(\kappa^2=-\omega^2\) if negative.
This is different from the open weak-binding line formula
of [Simon](https://doi.org/10.1016/0003-4916(76)90038-5), with the
appropriate asymptotic normalizations, or the true rotating problem.
Signs of omitted second-order mouth terms and channel elimination
terms have not been assigned.

At \(r_b=\sqrt{r_e d}\) the two reference conormals before subtraction
are **2.237e+06 times** the magnitude of the reported throat weight.
Across \(r_b/r_e=(d/r_e)^{0.4,0.5,0.6}\) this ratio is
2.92e+08, 2.24e+06, 1.71e+04.
This is why a positive raw port energy is not a resolution of the
order-alpha-squared pole. The toroidal coefficient is 0.556704630
in the stated normalization; independent cylindrical integration agrees
within 4e-5. The free line equal-end DC load is zero, whereas the
odd intrinsic comparison is 8.356e-08/r_e.

If all unknown static terms are set to zero **only for the comparator**,
the frozen scalar root is 7.927e-14/r_e, a factor
0.7574 of the no-link value.
A positive mouth term equal to \(|W_{\rm th}|\) removes the positive
root in that comparator. For the negative-frequency-squared trial the orbital angular
frequency is **658.7 times** the growth rate,
despite the short-flight orbit hierarchy. A stationary port calculation
alone is not a stability calculation over an e-fold. The fraction of
projected line weight with \(\Omega L>1\) in the frozen point-dipole
sample is 0.423%; this is not an evaluated loss.
The off-diagonal \(l=2/4\) load, normalized by the geometric mean
of the diagonal loads, is 0.947 in this benchmark.

## Next discriminator

Solve the constrained, co-rotating exterior and both mouth interfaces
in the physical conserved sector. Use the zero-vector conormals as
analytic subtraction/patch tests and retain both magnetostatic storage
and radiation. Check the order-alpha-squared static quadratic form and
the effect of angular mode mixing before following a pole or driving
a clock mismatch. If no bounded actuator/readout can be demonstrated
on the same state, move to a different source; a root of the reduced
scalar model is not an experimental route to the past.

The research council supplied three independent Codex reviews on the
canonical axial variables, passive line response and current-sector /
literature checks. They independently flag the singular current
normalization and missing ambient matching. New-to-project results are
the exact finite-q mouth form, the normalized cut discriminators and
the explicit point-dipole field integral. No universal chronology
protection, complete literature priority, or full MMP stability is claimed.

Reproduce from the workspace root:

    python -B chronos/chronos_next_drive/mmp_axial_ambient.py --output research-mission/mmp-axial-ambient-verification/results.json
    python -B research-mission/mmp-axial-ambient-verification/ambient_oracle.py
    python -B -m unittest discover -s chronos/chronos_next_drive -p test_mmp_axial_ambient.py
