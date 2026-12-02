# Compensated two-mouth shell loop: exact classical return and its source cost

**Result.** A common Minkowski exterior, vacuum Schwarzschild collars, and
explicit Israel layers give an exact ideal classical geometry in which a
finite positive-energy shell motion leaves a negative same-station return
interval. The time map comes from both junctions and one common precursor:
no post-cycle mouth-time translation is supplied separately. The throat and
both compensation skins require negative energy. This is a counterexample
to transferring the previous **one-mouth echo** cancellation to every
two-mouth geometry, not a physical construction of a throat or a protocol
for independently choosing a bit and receiving it in the past.

## Exact matching and which layers are exotic

Take \(G=c=1\) for the construction and use \(GM_0/c^2\) for lengths.
Mass parameters \(M_0=1,\ M_1=M_0+\delta\) in these units are geometrized.
Excise two disjoint balls of areal radius \(b=45\) with centers \(D=100\)
apart from one flat spacetime. At each skin attach a Schwarzschild
annulus with \(f_1=1-2M_1/r\) as seen from its side. Inside each annulus,
attach \(f_0=1-2M_0/r\) across an ordinary timelike neutral shell of radius
\(R\); B stays at \(R_0=30\), while A follows the prescribed smooth
\(30\to12\to30\) profile with fixed masses. Join the two inner collars at
\(a=5>2M_0\), reversing the radial branch as in an ordinary cut-and-paste
wormhole. Choose the sphere isometry to align the two facing radial ports.
Every layer stays disjoint and outside its relevant horizon. The gauge
fields vanish; this is **not** a magnetic or Casimir-supported MMP throat.

With \(t\) common Minkowski time and \(c_b=\sqrt{f_1(b)}\), the induced
metric at either skin gives \(t=c_b T_1\), and that at the throat requires
\(T_{0A}=T_{0B}\) up to a constant set by the common early static state.
There is no lapse discontinuity in intrinsic geometry and no free time
offset chosen at the end. The metric admits piecewise smooth,
continuous junction charts; ordinary differentiability across a shell is
not claimed. Birkhoff's theorem fixes the vacuum collars throughout this
spherical motion, with a static compensated exterior exactly Minkowski.
There is no gravitational radiation in that exterior in this construction.
External apparatus that would make the prescribed stress is not modelled.

Use the [Israel jump conditions](https://doi.org/10.1007/BF02710419) with
the sign conventions of [Lobo & Crawford](https://arxiv.org/abs/gr-qc/0507063v2)
and the symmetric throat of [Poisson & Visser](https://arxiv.org/abs/gr-qc/9506083).
Restoring \(G\), the stationary layers have
\[
 \sigma_b=\frac{c_b-1}{4\pi G b},\quad
 p_b=-\frac{(1-c_b)^2}{16\pi G b c_b},\qquad
 \sigma_a=-\frac{\sqrt{f_0(a)}}{2\pi G a},\quad
 p_a=\frac{1-M_0/a}{4\pi G a\sqrt{f_0(a)}}.
\]
Normals both point to increasing radius across each ordinary skin or
actuator. At the neck the joined radial derivative changes sign.
The skin proper mass \(4\pi b^2\sigma_b=-2M_1/[G(1+c_b)]\)
does not vanish as \(b\) grows at fixed \(M_1\).
Each positive shell has
\(4\pi G R\,\sigma=\beta_0-\beta_1>0\),
\(\beta_j=\sqrt{f_j+\dot R^2}\),
\(d T_j/ds=\beta_j/f_j\), and
\[
 \frac p\sigma=\frac{1}{4}
 \left(\frac{1+\dot R^2+2R\ddot R}{\beta_0\beta_1}-1\right).
\]
Here \(s\) is shell proper time. Stress is reconstructed from \(R(s)\).
The no-flux conservation law
\(d(\sigma R^2)/ds +p\,d R^2/ds=0\) follows from the junction (fixed masses);
its residual converges under step refinement as an implementation check.
The selected motion satisfies the surface DEC, not just \(\sigma>0\):
for this quintic ramp \(|\dot R|\le0.211,\ |\ddot R|<0.0041\),
\(12\le R\le30\), and positive \(\beta_0\beta_1\) is bounded away from zero,
giving a uniform strict margin. The material equation of state, actuator,
and stability of the exotic layers have not been solved. Reducing
\(\delta\) forces a longer dwell and does not reduce the negative
throat proper mass at fixed \(a,M_0\).

## Same-station directional return, with two controls

Let \(X_j'(r)=1/f_j(r)\), \(k=\sqrt{f_1(R_0)/f_0(R_0)}\),
and let \(H=c_b[X_1(b)-X_1(R_0)+(X_0(R_0)-X_0(a))/k]\)
be a parked one-mouth radial optical duration. \(d=D-2b\) is the
shortest common exterior gap. With A shell crossing labelled by \(s\),
the emitter on A and first aligned return to that same clock have
\[
\begin{aligned}
 t_A(s)&=c_b[T_{1A}(s)+X_1(R(s))-X_1(b)],\\
 F(t_A(s))&=\frac{c_b}{k}
     [T_{0A}(s)+X_0(R(s))-X_0(a)]+H+d .
\end{aligned}
\]
The second expression follows by entering the throat at its shared
\(T_0\), propagating out B at the stationary matched rate, and following
the actual exterior chord. All legs are locally future-directed.
The flat station proper clock is \(t_A\); it is not a subtraction
between two local clocks. A reflected pulse without throat passage
returns through the same A collar and cannot borrow B's calibration.
The pre-drive parked and the blocked-throat reflector timing are
controls, not alternate claims of the same full metric with topology cut.

Define the accumulated function \(\Phi(s)=c_b(T_{0A}/k-T_{1A})\)
with constants chosen in the early static region. Then
\[
 F-t_A=2H+d+\Phi(s)+
 c_b\!\int_{R_0}^{R(s)}
       \left(\frac{1}{k f_0(r)}-\frac{1}{f_1(r)}\right)dr .
\]
The integral is nonnegative for an inward excursion ending at \(R_0\);
since \(f_1/f_0\) increases with \(r\) its integrand is nonpositive
below \(R_0\). \(\Phi(s)\) is nonincreasing, including velocity factor,
and becomes a constant once the shell parks. Hence no earlier radial
branch can beat a positive final gap for this itinerary. For the reverse
route the accumulated term enters with opposite sign and its optical
correction again is nonnegative: its gap is at least \(2H+d\).
One should not equate monotonicity of the transfer map to monotonicity of
its return gap during a ramp.

Radial vacuum null legs minimize time for the selected aligned
interface events and the exterior chord is shortest. We report
the first equality **of the tested radial family**, not a global
Cauchy-horizon classification. When \(F(t_A)<t_A\), a strict time
margin lets one wait at the station to form a closed causal circuit
and perturb the null legs to timelike ones. A time-machine spacetime in
this mathematical sense is not a globally hyperbolic initial-value
channel. In particular this ray calculation assumes no solution for
backreaction of a message, retarded field-state selection beyond the
marginal ray, independence of a later bit, or experimentally obtained
throat.

## Affine null-energy cost, checked two ways

Fix the incoming radial photon energy at \(E_{\rm in}=1\) in the flat
exterior. A complete one-pass representative at off-axis positions
(can choose surface points so the outgoing ray does not hit the other
sphere) has the same spherical crossing data as the registered radial
throat leg. No claim of achronality is needed. Across a shell the
contribution to \(\int T_{kk}\,d\lambda\) is
\(\sigma\omega_s\), where \(\omega_s=-u\cdot k>0\) in the comoving frame.
This uses normal affine \(|d\ell/d\lambda|=\omega_s\) for a radial
null ray, not unweighted surface densities. Across the incoming
moving shell the Killing energy changes by
\(E_0/E_{1A}=(\beta_0-\dot R)/(\beta_1-\dot R)>1\).
Cuts, signs and affine normalization are explicit.

Independent check: in each vacuum piece \(r'=\pm E_j\) in affine
parameter. The radial expansion is \(2r'/r\), with zero shear, and
its changes at the layers give the same
\[
 \mathcal I=\int T_{kk}\,d\lambda
   =-\frac{1}{4\pi G}\int \frac{(r')^2}{r^2}\,d\lambda.
\]
Both ends are taken in the flat exterior. The congruence stays
nonzero in cross-section along this ray (its minimum is the throat),
with expansion vanishing asymptotically. In particular summing just
the incoming vacua with \(E_{1A}=c_b E_{\rm in}\) and
\(E_0\ge E_{1A}\) yields
\[
 -\mathcal I/E_{\rm in}\ \ge\
 \frac{c_b/a+(1-c_b)/b}{4\pi G}.
\]
The complete B side adds positive integrand in this last bound.
The negative support cannot be eliminated merely by spreading the
screens, weakening the positive driver, or moving bookkeeping to
ADM mass zero. This is a classical, distributional calculation
conditional on the specified exact-flat construction; no
achronal ANEC theorem for all wormholes is asserted.

## Held-stage blueshift and what it does not prove

On the constant compressed hold \(F(t)=t_c+\rho(t-t_c)\) for rays in
the traced interval, \(\rho=\sqrt{f_1(12)/f_0(12)}/k<1\).
The two separate equalities are throat arrival equal to the ordinary
exterior route, \(F-t=2d\), and a full zero radial interval,
\(F-t=0\). They need not coincide. Continuity of phase or the shell
frequency formula above gives \(\omega_{\rm received}/\omega_{\rm sent}
=1/\rho\). Under ideal lossless repeat, rays from just below the fixed
point approach it without crossing from below and acquire growing
geometric-optics frequency; with nonunit retention a separate energy
and spreading calculation is required. This is a useful classical
hazard diagnostic, not proof of universal divergence of a measured
stress tensor, nor a computed solution of backreaction.

## Recorded results

| Control | Same-station interval in \(GM_0/c^3\) |
| --- | ---: |
| Parked baseline | +98.881017867 |
| 600-unit compressed hold, after stopping | +91.143814354 |
| 18,000-unit hold, after stopping | -93.518349637 |
| Reflector at A, same long shell cycle | +88.881017867 |

The settled A→B→A witness sends at 20127.304480 and returns
at 20033.786130 on the same outside clock. The
independent ramp quadrature and analytic held-stage map give the
direct-route tie at \(t=8343.046577\) and the radial zero
interval at \(t=10384.849211\). Held-stage slope is
0.990204734, so a lossless eikonal calculation gives frequency
gain 1.009892162 per circuit and a 1,000-fold gain
after 702 circuits.

Maximum sampled \(|p|/\sigma\) of the moving shell is
0.080680. Its local positive stress
does not pay for the throat's proper mass -7.745967
or the two skins with -1.165082 each (all in
units of \(M_0\) as physical mass). The held radial affine result is
\(G\mathcal I=-0.031461495\)
in the chosen radius units, cross-checked by expansion. As the added
mass is reduced from 0.15 to 0.015, the required settled hold grows from
about 9188 to
95139 while the throat's
negative proper mass is unchanged.

## An independent classical lifetime gate

Even before specifying a quantum state, this particular exact neck requires
a nontrivial dynamical source. In the flux-free fixed-mass symmetric radial
problem, take a local barotropic response \(\eta=dp/d\sigma\) at the
equilibrium, not an imposed fixed throat radius. From
\(\dot a^2+V(a)=0,\ V=f_0-(2\pi Ga\sigma)^2\) and
\(\sigma'=-2(\sigma+p)/a\), the [Poisson–Visser](https://arxiv.org/abs/gr-qc/9506083)
curvature is
\[
 V''=-\frac{2}{a^2}\left[2x+\frac{x^2}{1-2x}
                   +(1+2\eta)(1-3x)\right],
 \qquad x=M_0/a .
\]
For every \(a>2M_0\) and \(0\le\eta\le1\) it is negative. If
\(x\le1/3\) each term of the bracket is nonnegative with a strictly
positive first term. Otherwise, the bracket's minimum on this \(\eta\)
range is at \(\eta=1\), where its numerator after multiplication by
\(1-2x>0\) is \(15x^2-13x+3>0\) (discriminant \(-11\)).
For the fixture \(a=5M_0\), strict stability would instead need
\(\eta<-13/12\). At the tested endpoints \(\eta=0,1\) the classical
radial growth rates in throat proper time are about 0.186 and 0.258
in units \(c^3/(GM_0)\), long before the actuator's huge dwell.
This excludes the specified **local, flux-free barotropic reply**,
not dynamical feedback, general exotic material, or semiclassical
response. In particular \(\eta\) is an EOS derivative, not necessarily
a realizable sound speed for negative-energy matter. An independent
finite difference of the integrated equation of state checks the
curvature sign and magnitude at the fixture.

## Prior art and what to test next

[Morris, Thorne & Yurtsever](https://doi.org/10.1103/PhysRevLett.61.1446)
and [Frolov & Novikov](https://doi.org/10.1103/PhysRevD.42.1057)
already explain the time-machine mechanism, including gravitational
clock control and exact local shell matching. [Frolov, Krtouš &
Zelnikov §§V–VI](https://arxiv.org/html/2305.03887) give a common-exterior
ring model with a shell in weak field. Our control is distinct from
the project’s [smooth imposed flyby](SMOOTH_FLYBY.md) and
[reduced JT pulse](TWO_MOUTH_FINITE_PULSE.md): exact piecewise-vacuum
common exterior, explicit compensator sources, finite shell cycle,
and an anchored frequency/null-energy ledger. It is not priority
for gravitational-redshift time machines.

The next discriminating physical calculation is to replace the negative
cut-and-paste and compensating layers with **finite width and a specified
conserved quantum source**, not fit a negative delay. On the same initial
shape match the 4D stress components, obtain the dynamical radial response,
and compare required negative null energy with state-dependent bounds; [Fewster–Smith](https://arxiv.org/abs/gr-qc/0702056)
is a framework for smooth curved backgrounds with its hypotheses met,
not a bound obtained by directly sampling a delta surface.
If the controlled sector cannot support the source, drop this exact-flat
strategy or use a nonflat exterior with a conserved matched stress.
The near-marginal blue shift motivates a separately specified finite beam,
loss and backreaction test; invoking [Kay–Radzikowski–Wald](https://arxiv.org/abs/gr-qc/9603012v2)
would require proving its global and regularity assumptions, not just
identifying a thin-shell radial equality.

This round uses three independent Codex reviews of the local/global
clock matching, proper/affine stress and prior art. No report of hardware
or a verified backward channel is made. The derived solution is a
classical source-and-timing benchmark, not the completed project.

From the workspace root:

    python -B chronos/chronos_next_drive/compensated_shell_loop.py --output research-mission/compensated-shell-loop-verification/results.json
    python -B research-mission/compensated-shell-loop-verification/loop_oracle.py
    python -B -m unittest discover -s chronos/chronos_next_drive -p test_compensated_shell_loop.py
