# Conformal vacuum in a curved-ended optical Ellis throat

**Decision:** a positive free-field spectrum does not make this fixed optical
throat self-supporting. The far-field tensor, not just its trace or the throat
ANEC sign, rules it out for a specified static vacuum. This pass removes the
exact flat weld and exact Ricci-flat annuli of the previous test. It is a
two-ended local-source candidate, not yet two mouths in one exterior or a
time-travel solution.

## Field and geometry

Work with \(c=1\), signature \((-+++)\), zero measured cosmological constant
and measured \(G\). Let \(a>0\) and
\[
g=N(x)^2\bar g,\qquad \bar g=-dt^2+dx^2+s(x)^2d\Omega^2,\qquad
s^2=x^2+a^2.
\]
The representative tested analytically has equal end clocks \(N\to1\).
For the tail argument take \(N>0\), smooth with ordinary differentiable
asymptotic expansion and \(\partial_x^j(N-1)=O(|x|^{-1-j})\) for \(j\le4\).
The physical areal radius is \(R=N s\), the physical proper distance is
\(dy=N dx\), and \(x\) is the radial optical coordinate.

Use \(n\) identical real massless conformally coupled scalar fields in the
zero-mean static ground vacuum with both ends empty; no classical fluid,
condensate, thermal bath or mirror. The conformal map multiplies the
field by \(N^{-1}\) without changing its Killing frequency. For radial
rescaled optical modes \(u=s\bar\phi\),
\[
-\partial_x^2u+
\left(\frac{\ell(\ell+1)}{s^2}+\frac{2a^2}{3s^4}\right)u=\omega^2u .
\]
The quadratic form on the full line is nonnegative. The zero-energy
s-wave angular part, using \(\theta=\arctan(x/a)\), satisfies
\(\bar\phi_{\theta\theta}+\bar\phi/3=0\). A left-normalized bounded-at-left
solution is
\[
u_-=\frac{s}{ak}\sin[k(\theta+\pi/2)],\qquad k=1/\sqrt3.
\]
It tends to one at the left and has nonzero right slope
\(\sin(k\pi)/(ak)\). Hence it is not a both-end resonance; for \(\ell\ge1\)
a bounded zero mode decays at both ends and the form excludes it.
The continuum reaches zero; absence of a bounded zero mode is not a gap.
This is a fixed-background field test, not gravitational stability.
The zero-mode method overlaps
[Taylor (2013)](https://doi.org/10.1103/PhysRevD.87.024046) and the
[Ellis threshold preprint](https://arxiv.org/html/2611.00541v1); the new
test here is the source match below. A static Green function or a
tail in \(\langle\phi^2\rangle\) is not a stress tensor.

## Tensor veto, even when the trace vanishes

For the leading trace-flat problem \(R[g]=0\) (here the scalar curvature
is denoted \({\cal R}\) below), conformal covariance gives
\[
N_0=\frac{\cos(k\theta)}{\cos(k\pi/2)}
  =1+\frac{b_0}{|x|}+O(x^{-2}),\qquad b_0/a=k\tan(k\pi/2).
\]
In the asymptotic convention \(f=-g_{tt}=1-2A/R+\cdots\),
\(g_{RR}=1+2B/R+\cdots\), one gets \(A=-b_0,\ B=b_0\).
\(M_{\rm Komar}=A/G\) and \(M_{\rm ADM}=B/G\), rather than assuming
they coincide. In an orthonormal frame the Einstein tensor has
\[
(G_{\hat t\hat t},G_{\hat r\hat r},G_{\hat\theta\hat\theta},
G_{\hat\varphi\hat\varphi})
=\frac{(0,-4b_0,2b_0,2b_0)}{R^3}+O(R^{-4}) .
\]
This tail is trace-free. By contrast
[Carlson et al. (2010), §VI, Eq. (93) in HTML](https://arxiv.org/html/1008.1433v2)
give the renormalized static-vacuum scalar stress to leading order:
for \(\xi=1/6\), the mixed tensor is
\(\hbar(A+B)\operatorname{diag}(4,2,-3,-3)/(480\pi^2 R^5)+o(R^{-5})\).
They impose the other-end decay of the Euclidean mode for a wormhole.
The nonlocal zero-mode coefficient cancels from the conformal stress;
it need not cancel from the Wick square. We do not infer a nonzero next
coefficient from \(A+B=0\). The required \(R^{-3}\) pressure is missing.

There is an obstruction beyond that leading lapse. With \(w=(\log N)'\)
(prime now \(d/dx\)), the exact fixed-optical-radius identities are
\[
G_{\hat t\hat t}+G_{\hat\theta\hat\theta}
 =-2N^{-2}\frac{s'}s w,\qquad
G_{\hat r\hat r}=N^{-2}\left(-\frac{a^2}{s^4}
                    +4\frac{s'}s w+3w^2\right).
\]
They follow from the proper-distance angular sectional components
\(N_{yy}/N,\ N_y R_y/(NR),\ -R_{yy}/R,\ (1-R_y^2)/R^2\).
On either end, a stress \(o(R^{-4})\) forces \(w=o(s^{-3})\) by the
first equation. The second retains a nonzero \(-a^2/s^4\) term.
The argument uses the vacuum far-field expansion with regular IR and
ordinary derivative falloff. Conserved local four-derivative terms
have at least two more derivatives of curvature or are quadratic,
so do not repair the mismatched orders with finite coefficients.
An arbitrary Hadamard state need not have vacuum falloff: for example,
a coherent nonzero constant classical mean on a scalar-flat background
adds \(T_{ab}=\phi^2G_{ab}/6\), and changes the effective Einstein
coefficient. It is not the specified vacuum. No generic no-go for
such a source, nonempty ends, or other geometries is inferred.

A check with \(N=\exp[-a^2/(6s^2)]\) removes the \(R^{-3}\) tail and the
leading trace, yet the orthonormal tensor still has coefficients
\(a^2(-1,1,-1,-1)/3\) at \(R^{-4}\).

## Trace response and changing the optical mass

Let \(\lambda=n\ell_P^2\), \(\chi=\lambda/a^2\), with
\(\ell_P^2=\hbar G\). In order reduction with regular four-derivative
couplings, set \(N=N_0+\chi N_1+\cdots\). Since \({\cal R}_0=0\), the
\(\Box{\cal R}\) term does not enter the first-order forcing. For
\(Q={\rm Riem}^2-{\rm Ric}^2=\frac32 C^2-\frac12 E_4\),
\[
N_{1,\theta\theta}+k^2N_1=\frac{a^4 N_0^3 Q_0}{2160\pi\cos^4\theta},
\quad N_{1,\theta}(0)=0,\quad N_1(\pi/2)=0 .
\]
Multiply by \(N_0\) and integrate; the Wronskian gives
\(N_{1,\theta}(\pi/2)=(2160\pi)^{-1}\int_0^{\pi/2}
a^4 N_0^4Q_0\sec^4\theta\,d\theta\).
The \(E_4\) integral is a boundary term that vanishes on this half
(by reflection at the center and flat falloff). Weyl invariance of
\(N^4s^2C^2 dx\) and \(\bar C^2=16a^4/(3s^8)\) evaluate the
dimensionless integral as \(8\int_0^\infty dz/(1+z^2)^3=3\pi/2\).
Hence the correction to \(b/a\) is **\(-\chi/1440\)** at first order.
The formal linear zero is \(\chi\simeq1062.65\), outside the regime of
this trace perturbation. It is not a prediction of cancellation at
large \(\chi\), even before the independent \(R^{-4}\) tensor veto.

To test whether one optical mass knob removes the leading problem,
take the different ultrastatic spatial profile
\((s')^2=1-2m_o/s-a^2/s^2\), mirrored at its positive simple root;
\(\bar{\cal R}=-2a^2/s^4\) still. The compact angle
\(\theta=a\int_0^x dx'/s^2\) now ends at \(\Theta\) with
\(\cot\Theta=m_o/a\). To obtain this, set
\(s=m_o+\sqrt{m_o^2+a^2}\cosh u,\ dx=s\,du\).
The positive equal-clock trace-flat lapse is
\(\cos(k\theta)/\cos(k\Theta)\), requiring \(0<\Theta<\pi/(2k)\).
The mass difference in units \(a/G\) is
\[
\frac{G(M_{\rm ADM}-M_{\rm Komar})}{a}
 =\cot\Theta+2k\tan(k\Theta)>0 .
\]
For \(\Theta\le\pi/2\) both contributions are nonnegative. Otherwise
\(-\cot\Theta=\tan(\Theta-\pi/2)<\tan(k\Theta)\) on the allowed interval
and \(2k>1\). Thus this entire *trace-flat* one-knob family also fails
the leading vacuum constraint. This does not apply the exact Ellis
\(R^{-4}\) proof to the deformed shape, or exclude unrelated finite
nonperturbative branches for that shape.

## Boundary data for a constructive candidate

Vary optical radius and lapse independently. For a regular isolated
spherical end with this fast-decaying static vacuum, the physical
exterior starts with a common geometrized mass \(M=A=B\), with
\(F_g=g_{RR}^{-1}=1-2M/R+O(R^{-3})\) and \(f=1-2M/R+O(R^{-3})\).
Using the two independent semiclassical equations in
[Carlson et al., §VIII](https://arxiv.org/html/1008.1433v2#S8), the leading
vacuum tail is \(m(R)=M+q/R^2+o(R^{-2})\), \(\Phi(R)=q/(3R^3)+o(R^{-3})\),
where \(q=\lambda M/(30\pi)\), \(F_g=1-2m(R)/R\), \(f=e^{2\Phi}F_g\).
Then \(s=R/\sqrt f\) and
\[
F_{\rm opt}=\left(\frac{ds}{dx}\right)^2
 =F_g\left(1-\frac{R f'}{2f}\right)^2
 =1-\frac{4M}{s}-\frac{3M^2}{s^2}
  -\frac{6M^3+\lambda M/(5\pi)}{s^3}+o(s^{-3}).
\]
Here \(f'=df/dR\). The \(s^{-2}\) coefficient matters even when the
monopole masses are matched; the \(s^{-3}\) result imports a specified
vacuum's tail, not a fit of arbitrary stress near the throat.
For \(M=0\) even a nonzero \(s^{-2}\) term would need an extra source.
For \(\lambda=0\) the expansion agrees with Schwarzschild optics.
The separate Decimal oracle transforms the two physical constraints
numerically without importing the optical solver.

Use these end data before costly mode subtraction on a new shape.
A constructive candidate must satisfy two independent stress constraints
with one global Hadamard state, residuals below the claimed support, and
stability; it then needs a common-exterior embedding, causal driving and
an unconditional single-clock signal test. Keep the forward-aging
benchmark separate. No chronology horizon or earlier receipt was produced.

[Numerical scan](../../research-mission/optical-ellis-source-verification/results.json)
· [Oracle](../../research-mission/optical-ellis-source-verification/tail_oracle.py)
· [Primary source audit](../../research-mission/optical-ellis-source-verification/PRIMARY_SOURCES.md)
· [Paper manifest](../../PAPER/optical-ellis-source/MANIFEST.json).
