# Open neck: measure the static vacuum's radial null stress

## Physical question and decision

Does opening a long throat create radial negative null stress in an actual
specified ground state, without plates, a free winding phase or postselection?
**Yes for a massless minimally coupled scalar on the prescribed geometry;
no for the conformal scalar at the same resolved benchmark. Neither result
self-sources this geometry.** The two ends are distinct asymptotic regions.
There is no closed path, moving mouth, or measurement of past signaling.

Take one real massless scalar, no thermal or coherent population, and the
positive Killing-frequency ground state with no incoming occupation from
either end. First set \(ds^2=-dt^2+dx^2+r(x)^2d\Omega^2\). The core
\(r=a\) runs from \(-L\) to \(L\). At each end, \(z=|x|-L>0\),
\[
r=a+\int_0^z \exp[-(d/t)^4]\,dt .
\]
The join is smooth to all orders and the curved end has no flat weld:
\(0<r'<1,\ r''>0\) in the outward direction. Both asymptotic masses vanish;
\(1-(r')^2=2d^4/r^4+o(r^{-4})\). Radii in code are in units of \(a\).
The static field Hamiltonian for \(u=r\phi_\ell\) has potential
\[
V_\ell={\ell(\ell+1)+2\xi(1-r'^2)\over r^2}
       +(1-4\xi){r''\over r}.
\]
For \(\xi=0,1/6\) it is nonnegative and positive on a nonempty part of a flare;
an integration by parts excludes a bounded bilateral zero mode, using
the decaying or constant asymptotic zero-energy branches and vanishing
endpoint derivative product. The continuum starts at zero. These facts
concern the test field; they do not establish gravitational stability.

## Which stress is actually computed?

Inside the core subtract the ground state of an **infinite** product cylinder
with the same local geometry. The two-point function difference there is
smooth; the cylinder's radial-null stress is identically zero by boost
symmetry on its longitudinal plane [Butcher, §IV](https://doi.org/10.1103/PhysRevD.90.024019).
All local conserved curvature ambiguities have vanishing radial-null projection
at the core, not at arbitrary points of the flare. The result after subtraction
is the **absolute four-dimensional \(T_{kk}\)** there, summed over angular
modes, with \(k=\partial_t+\partial_x\). It is not the full tensor. The
massless minimal cylinder's zero angular mode has an infrared-divergent
undifferentiated two-point function. Use its derivative algebra, equivalently
a common small mass before taking the stress derivatives and then the
massless limit. No \(\langle\phi^2\rangle\) for a putative invariant
massless 1+1 vacuum is assumed.

At imaginary frequency \(\zeta\ge0\), the right solution decays at right
infinity. Let \(h=-u'(L)/u(L)\), \(p^2=\zeta^2+\mu^2,\;
\mu^2=[\ell(\ell+1)+2\xi]/a^2\), and \(q=e^{-2pL}(p-h)/(p+h)\).
This is reflection from **one** opening as seen from the core, not reflection
of an incident wave by the entire wormhole. Reflection symmetry supplies
the left solution. The smooth difference kernel in the core is
\[
\Delta g(x,x')={q\cosh[p(x+x')]+q^2\cosh[p(x-x')]\over p(1-q^2)} .
\]
For the center stress apply \(-\zeta^2\Delta g+\partial_x\partial_{x'}\Delta g
-\xi\,\partial_x^2[\Delta g(x,x)]\). The temporal sign is the Wick-rotation
sign for a **smooth difference**. The last derivative acts on both arguments.
With angular/frequency measure \(\hbar(2\ell+1)d\zeta/(4\pi^2a^2)\),
the integrand is
\[
{q[((1-4\xi)p^2-\zeta^2)-q(p^2+\zeta^2)]\over p(1-q^2)} .
\]
For comparison the corresponding **change** in radial pressure from the
infinite cylinder is \(-p q^2/(1-q^2)\) with the same measure, independent
of position in the core. This follows from \(G_{xx}=-1/a^2\) and the
angular gradient term, including the improvement. Absolute \(p_r,\rho\)
separately still require the reference stress and fixed counterterms.

## Why the two physical couplings differ

**Minimal scalar.** The gapless \(\ell=0\) channel has \(p=\zeta\).
Single reflections cancel, leaving \(-2\zeta q^2/(1-q^2)<0\) where
reflection is nonzero. This term is independent of position throughout
the product region. The zero-energy solution from one open end is
\[
u_R=r\int_x^\infty {dt\over r(t)^2},\quad
b_s=a^2\int_L^\infty {dt\over r(t)^2},\quad h(0)=1/b_s>0 .
\]
Thus the single opening reflects as \(-1+2\zeta b_s+o(\zeta)\) at low
imaginary frequency. The ends are not mirrors at all frequencies. For
fixed end shape and \(L/a\to\infty\), dominated rescaling of the integral
gives
\[
\langle T_{kk}\rangle_{\ell=0}
=-{\hbar\over192a^2L^2}\left[1-{2b_s\over L}+o(a/L)\right].
\]
The normalization follows from \(\int_0^\infty s/(e^s-1)\,ds=\pi^2/6\)
and the sphere's area. The strict finite-length magnitude in this mode
is less than \(\hbar/(192a^2L^2)\). Higher angular modes are exponentially
suppressed at the center in this particular long *ultrastatic* core.
For \(d=a\), direct integral bounds give \(2.10873<b_s/a<2.11251\).

**Conformal scalar.** Now the lowest core gap is \(1/(\sqrt3 a)\).
For this monotone opening the zero-frequency reflection is positive:
put \(K=\ell(\ell+1)+1/3,\ Z=-u'/u+r'/(3r)\). At zero frequency
\(Z'=(Z-r'/3r)^2-K/r^2\). At \(Z=\sqrt K/r\), the derivative of
\(Z-\sqrt K/r\) is \((\sqrt K r'/3+r'^2/9)/r^2\ge0\).
Far out \(Z=(\ell+1/3+o(1))/r<\sqrt K/r\); comparison backward gives
\(h(0)<\mu\) at the join. \(h(0)>0\) follows from the positive half-line
quadratic form. Keeping the leading \(\ell=0\) term gives
\[
\langle T_{kk}(0)\rangle\sim
{\hbar\,{\cal R}_0(0)\,\mu_0^{3/2}\over24\pi^{3/2}a^2\sqrt L}
e^{-2\mu_0L}>0 .
\]
This does not assert positive reflection at every frequency or positive
center stress for every finite \(L,d\).

## What the numerical intervals include

The right logarithmic derivative is propagated inward on a logarithmically
spaced grid. Monotonic \(r'\) bounds the radius by left/right rectangles;
\(r''\) has a single known maximum at \(d(4/5)^{1/4}\). These bracket the
potential on every cell. Lower/upper potential and Neumann/Dirichlet outer
data bracket the true decaying-end impedance by comparison. Each constant-cell
transfer is exact. Frequency panels use the monotonicity of the half-line
Dirichlet-to-Neumann map in \(\zeta^2\), not a guessed convergence ratio.
The zero-frequency minimal limit is treated separately. The omitted sum and
integral are bounded with \(|{\cal R}|\le1\) and \(p\ge(\ell+\zeta)/\sqrt2\)
in units \(a=1\), separating the gapless channel. The brackets describe
discretization, outer boundary, and tails, evaluated in binary64; they are
not a directed-rounding proof. Midpoint estimates are not error bounds.

| Held geometry \(L/a=4,d/a=1\) | Estimated \(a^4 T_{kk}/\hbar\) | Finest numerical bracket |
|---|---:|---:|
| Minimal | \(-1.43237\,10^{-4}\) | \([-1.53529,-1.33727]\,10^{-4}\) |
| Conformal | \(+3.64056\,10^{-7}\) | \([3.31547,3.97356]\,10^{-7}\) |

Some coarser scans straddle zero; the sign there is unresolved by those
brackets. The continuum sign result concerns long fixed-end tubes only.

## One scattering length also constrains the geometry far away

Write \(I=\int_{\mathbb R} dx/r^2=2(L+b_s)/a^2\). In this zero-ADM-mass
fixture the static minimal mode at the opposite end is \(I-1/r+o(1/r)\).
The coefficient in [Carlson et al., Eqs. (93),(98b),(107)](https://arxiv.org/html/1008.1433v2#S6)
is \(\gamma=-2/I\). The leading mixed vacuum tensor is
\(\hbar\,{\rm diag}(2,-2,3,3)/(16\pi^2 I r^5)\). The angular coordinate
degenerates in the core, but this zero-mode calculation uses the regular
optical distance; the areal coordinate is used only in the far field.
For \(n\) identical fields and \(\lambda=n\hbar G\), integrating the
radial mass and lapse equations with zero mass at infinity requires
\[
F=g_{rr}^{-1}=1-{\lambda\over 2\pi I r^3}+\cdots,\qquad
f=-g_{tt}=1+{\lambda\over 6\pi I r^3}+\cdots.
\]
Thus a physical candidate cannot tune the leading negative core channel
and the far-field vacuum coefficients separately on this seed. The
prescribed ultrastatic end disagrees with both. A nonzero ADM mass or
another stress component changes the exterior calculation.

## Can the favorable sign survive a different gravitational core?

As a second, controlled fixed-background comparison, keep the *same optical*
\(r(x)\), but put \(ds^2=N(x)^2(-dt^2+dx^2)+r^2d\Omega^2\) and take
\(N=(a/H)\sec(x/H)\) inside the core. Compare there to homogeneous
Bertotti–Robinson in its global invariant vacuum with normalizable boundary
conditions at \(\pm D,\ D=\pi H/2>L\). Extend the open candidate smoothly
to \(N\to1\) before reaching this reference pole, e.g. multiply the core
log lapse by a smooth cutoff equal to one through \(L\) and zero by
\((D+L)/2\), continuing as zero beyond that cut. The minimally coupled
massless \(s\)-wave optical equation and measure do not depend on this
extension of \(N\); higher modes do. For the physical orthonormal radial
null vector the **s-wave contribution to the finite difference** is exactly
\[
{1\over N(0)^2}\left[
T^{\rm ultra,open}_{kk,0}+{\hbar\over192a^2D^2}\right].
\]
This subtracts the **full Dirichlet strip**, not the infinite optical
cylinder. The homogeneous reference *total* null contraction is zero by
AdS symmetry; an absolute four-dimensional renormalized tensor component
must not be attributed to one angular mode. At \(L=4a,d=a\) the critical
\(D/a\) for this difference lies in [5.8245,6.2409]. At \(D=5a\) its
contribution is positive, about \(+6.60\,10^{-4}\hbar/a^4\); at \(D=8a\)
it is negative, about \(-1.60\,10^{-3}\hbar/a^4\). This compares different
physical cores with time normalized to their respective exteriors. It
does not show that either total curved-core stress is negative. The higher
partial waves on the curved patch have **not** been bounded by the
ultrastatic calculation.

## What this buys physically, and what it does not

The static radial equation in proper distance \(y\) is
\((r_y/N)_y=-4\pi G(r/N)T_{kk}^{\rm orth}\). A symmetric horizon-free
candidate with \(r_y(0)=0\) and \(r_y/N\to1\) at infinity needs
\(-4\pi G\int_0^\infty (r/N)T_{kk}^{\rm total}dy=1\).
Even with the sign aligned, the known minimal s-wave in the ultrastatic
half-core supplies at most \(\pi\lambda/(48aL)\), small for a macroscopic,
weakly curved throat with few active fields. On a strictly cylindrical
core the geometry in fact requires zero null stress; local negative stress
would instead tend to flare it. The absolute tensions in the other tensor
components and the total cap contribution have not been obtained. Negative
stress in the field theory is not an assembled or stable source.

[Azad, Loran & Mostafazadeh](https://arxiv.org/html/2010.15023v3) derive
low-energy scattering and address a sharp open neck; standard two-barrier
Casimir physics already yields the sharp limiting coefficient. [Butcher](https://arxiv.org/abs/1405.1283)
treats the infinite conformal cylinder and distinguishes it from a finite
throat. [Jiang & Zhang](https://arxiv.org/abs/2606.01980) already calculate a
two-ended scalar RSET on another geometry/state. Neither the Casimir law nor
two-ended mode summation is claimed new.

**Next decisive test:** on the \(D=8a\) curved-core candidate, fix one
lapse extension and calculate the higher partial waves against the same BR
state with controlled omitted tails. Only if the *total* null stress has
the favorable sign proceed to the renormalized transition-region integral
and both exterior constraints, including the source of any Maxwell flux.
No simulated clock offset should be added before those tests.

[Scan and BR comparison](../../research-mission/open-neck-vacuum-verification/results.json)
· [Flat and RN controls](../../research-mission/open-neck-vacuum-verification/rn-results.json)
· [Prior-art and sources](../../research-mission/open-neck-vacuum-verification/PRIMARY_SOURCES.md)
· [Archived papers](../../PAPER/open-neck-vacuum/MANIFEST.json).
