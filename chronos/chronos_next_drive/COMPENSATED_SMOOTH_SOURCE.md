# Smooth compensated shell: a necessary quantum-source test

The [earlier thin-shell return](COMPENSATED_SHELL_LOOP.md) requires a physical
source. In its parked causal precursor we replace one of the identical outer
skins and the two-sided neck by explicit smooth bands. The separate positive
actuator remains an Israel shell; this is not a globally smooth semiclassical
evolution.

**Finding.** No Hadamard state of free massless conformal scalars supplies the
specified fixed geometry. A mixture cancelling the Schwarzschild trace, unequal
widths tuned to match two integrated traces, and a neck at \(r=3M\) do not
rescue this cap. This is not a statement about all caps or all wormholes.

## Geometry and classical checks

Use signature \((-+++)\), \(c=1\), length unit \(M_0\), proper radial distance
\(y\), lapse \(N\) normalized to the common exterior clock, and \(L=N^2\):
\[
ds^2=-L\,dt^2+\frac{dr^2}{F}+r^2d\Omega^2,\quad
F=(dr/dy)^2,\quad f_i=1-\frac{2M_i}{r}.
\]
Take \(M_0=1,\ M_1=1.15,\ a=5,\ b=45\). The smooth switch is
\(S(u)=[1+\exp(1/u-1/(1-u))]^{-1}\) on \(0<u<1\), extended by 0 and 1.
For cap areal width \(\delta\), \(u=(r-b)/\delta+1/2\), and
\[
F=(1-S)f_1+S,\qquad L=(1-S)f_1/f_1(b)+S.
\]
This preserves the common-clock lapse in the thin limit. The throat has
two halves, \(u=(r-a)/\delta\) on each, with
\[
P=u+(1-u)S,\quad F=f_0P,\quad L=(k/c_b)^2 f_0,\quad
c_b^2=f_1(b),\quad k^2=f_1(30)/f_0(30).
\]
Here \(\delta\) is an areal width on each half, not proper thickness.
At the throat \(r-a=F'(a)y^2/4+O(y^4)\) and \(N>0\); the two copies
join smoothly in \(y\), and there is no lapse zero. All derivatives
match at the cap endpoints and outer neck cuts.

The independent sectional components in the canonical orthonormal frame are
\[
(A,B,C,D)=(N_{yy}/N,N_y r_y/(Nr),-r_{yy}/r,(1-r_y^2)/r^2).
\]
They give
\[
R=-2A-4B+4C+2D,\quad
C_{\rm Weyl}^2=\tfrac43(A-B+C-D)^2,\quad E_4=-8(AD+2BC).
\]
The required Einstein stress, not a quantum expectation value, is
\(8\pi G(\rho,p_r,p_t)=(2C+D,2B-D,A+B-C)\).
In the cap \(m(r)=M_1(1-S)\) and \(8\pi G\rho=2m'/r^2<0\) on the open
transition. At \(\delta=0.0002\), both trace integrals and local unit-energy
affine null costs \(\int dy\,(\rho+p_r)/N\) reproduce the
[Israel](https://doi.org/10.1007/BF02710419) values to relative error below
\(5\times10^{-5}\). This is not an achronal ANEC statement.

## Exact pointwise gates

For \(n_s\) real free massless conformal scalars the conserved Hadamard
trace anomaly is [Wald (1978)](https://doi.org/10.1103/PhysRevD.17.1477):
\[
-R=\frac{n_s\ell_P^2}{360\pi}
 \left(\tfrac32 C_{\rm Weyl}^2-\tfrac12 E_4+\beta\Box R\right),
\qquad \ell_P^2=\hbar G .
\]
We set the renormalized cosmological constant to zero by the flat-region
trace, absorb the Einstein-term ambiguity into measured \(G\), and use a
single constant \(\beta\) for the net four-derivative trace ambiguity.
There is no other traceful source in the tested regions. New matter or
curvature terms of higher derivative order change this test.

**Schwarzschild collar.** \(R=R_{\mu\nu}=\Box R=0\) but both curvature
squares equal \(48M_i^2/r^6\). Thus \(n_s>0\) fails irrespective of state or
scheme. The collar must instead acquire curvature at order \(\hbar\) if
this field is retained; in order-reduced perturbation theory a trace
benchmark is \(R^{(1)}=-(2/15\pi)n_s\ell_P^2 M_i^2/r^6\), not the full metric.

**Outer cap.** A conformal mixture such as 13 scalars and 1 Maxwell field
has \(c_{\rm anom}=a_{\rm anom}=5/24\) per set and cancels the trace in a
Ricci-flat collar ([Faraji Astaneh–Solodukhin, §§2.3–2.4](https://arxiv.org/html/1702.00566v2)).
It does not repair the fixed cap. Let \(r_e=b+\delta/2,\ x=(r_e-r)/\delta\),
\(h=1-S\sim e\,e^{-1/x}\), and \(L=1+h g(r)\), where
\(g(r)=f_1(r)/f_1(b)-1\) and \(g(r_e)>0\). Also \(F-1=O(h)\).
The leading derivative in \(R\) is \(-F L_{rr}/L\), hence
\(R\sim -g(r_e)h/(\delta^2 x^4)\ne0\) just inside the cap.
The quadratic invariants have ratios to \(R\) tending to zero.
Differentiating \(h x^{-4}\) twice gives
\[
\frac{\Box R}{R}=\frac{1-10x+O(x^2)}{\delta^2 x^4}.
\]
The first-derivative parts of the radial wave operator are subleading.
Dividing the trace equation by \(R\), a zero net coefficient of \(\Box R\)
gives a right-hand side tending to zero instead of \(-1\); for any nonzero
constant it diverges. No finite constant coefficient matches this
profile, including the Ricci-flat-cancelling mixture. This proof uses the
specific leading Ricci scalar, not just \(C^\infty\) smoothness. A different
cap or a self-consistent asymptotic tail is not excluded. The relative
derivative scale shrinks near the edge, so this is a statement of the
declared truncation, not an estimate of omitted higher-derivative EFT terms.
An independent Decimal oracle reconstructs the metric derivatives with
finite differences and observes the predicted linear correction through
\(x=0.003125\).

## Separate integrated check

Define \(I_X=\int dy\,Nr^2 X\) per unit Killing time and solid angle. Then
\[
I_{\Box R}=[Nr^2 R_y]_\partial,\qquad
I_{E_4}=-8[N_y(1-r_y^2)]_\partial .
\]
The first vanishes at the Ricci-flat jets; the nonzero Euler contribution is
retained and has opposite signs for the cap and neck. For
\(Q=\frac32 C_{\rm Weyl}^2-\frac12 E_4\), if \(I_R<0<I_Q\) the required
scalar species length squared is \(\lambda=n_s\ell_P^2=-360\pi I_R/I_Q\).
A common constant clock rescaling cancels. Define \(K_{\max}\) as the maximum
absolute sectional component in the canonical frame, and
\(B_1=I_{|A|+2|B|+2|C|+|D|}\). Since the Ricci tensor is diagonal in this
frame, \(Q={\rm Riem}^2-{\rm Ric}^2\le {\rm Riem}^2
\le4K_{\max}(|A|+2|B|+2|C|+|D|)\). Thus
\[
\lambda K_{\max}\ge90\pi\,(-I_R)/B_1 .
\]
This is an exact inequality under the stated source and boundary assumptions;
its numerical lower bound does not estimate the sampled maximum. A weak
curvature requirement in units \(\sqrt{\lambda}\) is \(\lambda K_{\max}\ll1\);
that is the tested criterion, not a universal sharp quantum-gravity cutoff
([Dvali–Redi](https://doi.org/10.1103/PhysRevD.77.045027)).

- At the same \(\delta=0.05\), the required \(\lambda/M_0^2\) values are
  about 8045 (cap) and 3327 (neck). At \(\delta_{\rm cap}=0.0206676164\),
  \(\delta_{\rm neck}=0.05\), both integrals match at 3327, but the curvature
  lower bounds are about 144 and 554, and sampled products about 373 and 7733,
  respectively. An integrated optimizer alone gives a false source pass.
- For the 13-scalar/Maxwell comparator the integrated coefficient is
  \(I_{c C^2-aE_4}\). Counting fields as a scale proxy, not as a universal
  cutoff definition, gives sampled \(\lambda K_{\max}\) about 209 and
  4220 at separate matches for \(\delta=0.05\). The pointwise gate does not
  rely on that convention.
- In the neck \(A+C=(3M_0-a)P'(u)/(2a^2\delta)+O(1)\).
  At \(a=3M_0\) the leading Weyl amplitude cancels; its integrated square
  falls as \(O(\delta)\) but the Euler boundary term survives. The sampled
  \(\lambda K_{\max}\) grows to about \(1.23\times10^7\) at
  \(\delta=0.0002\), rather than becoming weak.

## Prior art, replay, next discriminator

[Mehdizadeh, Ziaie & Lobo (2026)](https://doi.org/10.1103/bnvn-h9f6) already
use trace-based closures for wormhole geometries. The current test is the
specific finite-width compensated matching, cap-edge veto and integrated
false-pass control. No literature-wide priority claim is made.
[Fewster–Osterbrink](https://arxiv.org/abs/0708.2450) gives state-dependent
QEIs at \(\xi=1/6\); no minimally coupled absolute QEI is substituted.
This round did not compute a state, dynamical susceptibility, or timelike
QEI, because the source failed an earlier necessary condition.

From the project root, with Python and NumPy:

    python -B -m unittest discover -s chronos/chronos_next_drive -p test_compensated_smooth_source.py
    python -B chronos/chronos_next_drive/compensated_smooth_source.py --output research-mission/compensated-smooth-source-verification/results.json
    python -B research-mission/compensated-smooth-source-verification/edge_oracle.py

[Scan](../../research-mission/compensated-smooth-source-verification/results.json)
· [Edge oracle results](../../research-mission/compensated-smooth-source-verification/edge-results.json)
· [Source audit](../../research-mission/compensated-smooth-source-verification/PRIMARY_SOURCES.md)
· [Paper manifest](../../PAPER/compensated-smooth-source/MANIFEST.json).

Drop exact-flat shielding and exact vacuum collar jets instead of optimizing
clock offset here. On a fixed asymptotically flat candidate, test the actual
field's static mode operator and subtracted Green function rather than specifying
an arbitrary RSET. A pass needs a global state, all independent semiclassical
equations including tails, and then radial response; only then repeat the
same-clock return comparison. Preserve the separately calibrated forward control.
