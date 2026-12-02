# MMP orbital clock bound and exact dynamical shell control

## Verdict

Ordinary circular inspiral is not an adequate clock-shift driver in the
controlled MMP branch. Equal mouths have no differential ageing if the
state and preparation preserve mouth exchange. Even granting small,
optimally signed mass asymmetry and pretending all exterior ageing
becomes a throat shift, the integrated exterior effect cannot supply
the leading return time. This is a conditional bound, not an exclusion
of new self-consistent geometries or independently driven redshifts.
For the latter, an exact neutral RN/RN shell cycle shows what a valid
local redshift control does produce: persistent calibrated one-way
clock phase and **no persistent change in the outside radar round trip**.

## Finite separation and the radiating inspiral

Use \(c=\hbar=1\). The [MMP stationary variational branch, Eq. (5.47)](https://arxiv.org/html/1807.04726v3)
with magnetic flux \(q\), coupling \(g\), \(r_e^2=\pi q^2G/g^2\),
separation \(d\), and \(\ell_0=16r_e^3/(Gq)\) has energy
\[
 E(\ell,d)=\frac{r_e^3}{G\ell^2}+\frac{q}{24\ell}
   -\frac{\pi q}{6}\left\langle\frac{1}{\pi\ell+d f(\nu)}\right\rangle,
 \qquad \langle X\rangle=\frac12\int_0^2 X(\nu)d\nu .
\]
Here \(f\ge1\) is the actual dipole line length divided by \(d\);
the bound does not assume an axial path for all the matter.
Stationarity implies \(\ell\ge\ell_0\), since the largest derivative
of the negative term is \(q/(6\ell^2)\); below \(\ell_0\) the total
derivative is strictly negative. With \(y=\pi\ell/d\), stationarity
also requires \(\langle[y/(y+f)]^2\rangle>1/4\), hence \(y>1\).
On the branch the throat optical length \(L=\pi\ell\) decreases as
\(d\) decreases: write \(L=3\pi\ell_0/(4B_y)\) where
\(B_y=\langle[y/(y+f)]^2\rangle-1/4\) increases with \(y\), and
\(y B_y=3\pi\ell_0/(4d)\). This separates the final threshold
from the initial one for wide-to-short inspiral. Using the positive
classical and anomaly terms gives the weakening
\[
 B(d)=-E_{\min}(d)\le \frac{\pi q}{6(L+d)}\le\frac{\pi q}{12d}.
\]

For equal masses, the spatial half-turn that exchanges the mouths
can be composed with charge conjugation. If the state, preparation
and radiation boundary conditions preserve this symmetry, paired
proper times are identical. This does not assume exact global helical
symmetry of an isolated radiating solution. For small mass difference
\(\Delta M=M_1-M_2\) at the same charge magnitude, the Newtonian potential
coefficient is \(G M_1 M_2+r_e^2/G\). With
\(\eta_m=r_e^2/(G^2M_1M_2)\), circular balance gives
\(\Omega^2=G(M_1+M_2)(1+\eta_m)/d^3\).
The leading redshift of the external point port (self field calibrated
out) is \(d\tau_i/dt=1-GM_j/d-v_i^2/2\). Subtracting the two gives
\[
 \frac{d(\tau_1-\tau_2)}{dt}
   = \frac{(3+\eta_m)G\Delta M}{2d}
   \simeq\frac{2G\Delta M}{d}.
\]
Gravitational redshift and orbital speeds contribute equally at
leading near-extremality; magnetic force acts on the latter.
[Le Tiec, Blanchet & Whiting, Eq. (35)](https://doi.org/10.1103/PhysRevD.85.064039)
is the usual circular redshift definition, not a derivation for
charged two-mouth interiors. Raw rates of local RN clocks at equal
areal radius include a different self lapse. Neither clock comparison
is a gluing prescription.

For the leading equal-background orbital radiation,
MMP Eq. (6.53) gives \(P_{\rm EM}=32r_e^4/(3Gd^4)\)
and \(E_{\rm orb}=-r_e^2/(Gd)\). With this luminosity and a chirping
stationary binding energy,
\[
 \left|\frac{dt}{dd}\right|=
 \frac{3d^2}{32r_e^2}(1+\zeta(d)),\qquad
 \zeta(d)=\frac{Gd^2}{r_e^2}\,\partial_d E_{\min}
 \le \frac{g^2}{24q}.
\]
The envelope theorem gives \(\partial_d E_{\min}=(\pi q/6)
\langle f/(\pi\ell+df)^2\rangle\); the last inequality uses
\(f/(y+f)^2\le1/(4y)\) and \(y>1\). This retains the conservative
binding-force correction. Extra positive flux can shorten the interval
in this balance, not enlarge it. Higher PN flux, response of the state,
absorption, and a dynamical actuator are not included. An adaptive
budget below is an optimistic envelope in this same leading orbital
balance, not a self-consistent controller. The estimate is cut off
at \(d_f\gg r_e\) while \(\Omega\ell\) stays small. Without \(\zeta\)
the elapsed time is \((d_i^3-d_f^3)/(32r_e^2)\), not the instantaneous
\(|E_{\rm orb}|/P_{\rm EM}\). Long life does not imply large clock bias.

### The integrated bound

Assume a small asymmetry within a fraction \(0\le\varepsilon\le1\) of
the binding budget. This is an explicit allowance, not a theorem that
a particular deficit or fixed-charge geometry survives that perturbation.
For fixed \(|\Delta M|\le\varepsilon B(d_i)\),
\[
 |\Delta\tau_{\rm ext}|\le
 (1+g^2/(24q))\frac{3G\varepsilon B(d_i)}{32r_e^2}
                    (d_i^2-d_f^2).
\]
The optimistic adaptive envelope replaces the factor
\(B(d_i)(d_i^2-d_f^2)/2\) by \(\int_{d_f}^{d_i} x\,B(x)\,dx\).
Let \(\chi_i=G\ell_i/r_e^3\) be the semiclassical control parameter,
and \(T_0=\pi\ell_0\) a lower floor on the leading traversal alone.
Using \(d_i<\pi\ell_i\), the bound on \(B(d)\), and
\(\ell_i/\ell_0=q\chi_i/16\), gives
\[
 \frac{|\Delta\tau_{\rm ext}|}{T_0}
 \le (1+g^2/(24q))\varepsilon\,g^2\chi_i
 \begin{cases}
     1/2048 & \text{fixed initial imbalance},\\
     1/1024 & \text{adaptive allowance}.
 \end{cases}
\]
This does not compare to the wrong endpoint in wide-to-short inspiral.
It grants all accumulated external ageing as an optimistic usable shift,
omits the positive return leg from the lower floor, and still fails
when \(\chi_i\ll1\) and \(g\) is perturbative. It does not constrain
unexpected near-throat lapse changes or powered clock control.
Even a postulated geometric advance first meets two different
thresholds: beating the exterior at \(L-d\), and closing a return at
\(L+d\) (leading stationary geometry). [Tomašević, §4](https://www.mdpi.com/2218-1997/9/4/159#sec4-universe-09-00159)
is a comparator with its own gluing and approximation, not a matched
backreaction result for this orbit.

## Observed branch and shell controls

| Approximation | Initial → final separation | Fixed exterior age / final loop | Adaptive / final loop | Initial binding / radiation |
| --- | --- | ---: | ---: | ---: |
| short | 1.1363e+07 → 6.8179e+06 r_e | 7.505e-15 | 7.678e-15 | 1.689e-10 |
| wide_to_short | 9.8775e+18 → 2.4694e+17 r_e | 2.333e-19 | 4.261e-19 | 1.186e-19 |

Both comparisons use \(g=.3\), \(\varepsilon=.1\); the wide case uses
\(q=2^{48}\) and follows \(20\pi\ell_0\) to \(0.5\pi\ell_0\). It does not
assume a larger relative bias than the budget permits. The quoted ratios
of initial binding to cumulative radiated energy are conservative
absorption-budget **scales**, not measured absorption fractions.
The wide formal inspiral lasts about \(2.70\times10^{27}\) seconds in
physical units; that is not a practical experiment.

### Local shell plateau versus driving cycle

A source outside a mouth is not bounded by the deposited asymmetric
mass allowance unless its energy is actually transferred to the throat.
A neutral static shell at \(R>r_e\) on an ordinary RN/RN branch has
\(f_\pm=1-2GM_\pm/R+r_e^2/R^2\). The interior RN clock multiplies
exterior time by \(\Gamma=\sqrt{f_+/f_-}\), with no change of the
interior mass parameter. The shell energy and pressure follow
[Israel's junction conditions](https://doi.org/10.1007/BF02710419);
their dynamical signs can be checked against
[Lobo & Crawford, Eqs. (20)–(26)](https://arxiv.org/abs/gr-qc/0507063).
With \(M_+>M_-\), define \(\delta=1-\Gamma\). The mass required to
support it at fixed R is \(R f_-\delta(1-\delta/2)/G\).
At \(R=30r_e\), even the shell bias that would *hypothetically* meet
\((L_f+d_f)/T_{\rm inspiral}\) has positive energy and
\(|p|/\sigma\approx 0.0172\) locally. The stored shell masses are
about \(8.05\times10^7\) (short) and \(3.65\) (wide) times
the initial binding budget. These are necessary local-source
comparators, not actual achievable mouth advances. The wide case's
very small classical shell energy is even below the illustrative
localization scale \(\hbar c/R\); this is a diagnostic about preparing a
source, not a universal lower bound on mass changes in a large apparatus.

To make the clock-rate test operational, use a timelike shell at
\(R(s)\) with fixed charge and masses, moving \(30r_e\to12r_e\to30r_e\)
and settling with \(\dot R=\ddot R=0\). Radius schedule is prescribed;
its stress is reconstructed, not assumed as an equation of state.
With increasing-radius normals, \(s\) shell proper time,
\(\beta_\pm=\sqrt{f_\pm+\dot R^2}\),
\[
 \dot T_\pm=\beta_\pm/f_\pm,\quad
 4\pi GR\,\sigma=\beta_--\beta_+,\quad
 8\pi G p=\frac{\ddot R+f_+'/2}{\beta_+}
         -\frac{\ddot R+f_-'/2}{\beta_-}
         +\frac{\beta_+-\beta_-}{R}.
\]
The radial Maxwell flux term through the comoving shell vanishes for
the same charge on both sides; the code independently checks
\(d(\sigma R^2)/ds+p\,d(R^2)/ds=0\) with second-order convergence.
This is an exact local weak solution of the Einstein-Maxwell junction
with surface matter. It says nothing about the stability of the
reconstructed shell's material response.

Normalize the two clocks at the starting plateau using
\(\Gamma_0=\dot T_-/\dot T_+\).
The cycle generally leaves \(\Phi=T_-/\Gamma_0-T_+\ne0\) on returning
to the original radius and rate. For this compression its sign can be
proved: \(Rf_-(R)\) increases for \(R>r_e\); when \(R<R_0\) the static
rate ratio decreases, and the velocity factor
\(\sqrt{(1+\dot R^2/f_-)/(1+\dot R^2/f_+)}\le1\) decreases it further.
A calibrated one-way pulse can observe this phase. It is **not** a
time holonomy. The continuous common function equal to \(t_+\)
outside and \(T_+\circ T_-^{-1}(t_-)\) inside increases along future
causal paths on both static sides. This construction applies to
the one-shell annulus, not a guarantee of global time in an imposed
two-mouth spacetime.

For the echo, send from \(R_{\rm out}=45r_e\) and reflect at
\(R_{\rm in}=5r_e\), with no second throat port. Define
\(r_{*,\pm}'=1/f_\pm\), \(v_+=T_++r_{*,+}\),
\(u_-=T_--r_{*,-}\). At crossings, these functions increase strictly
because \(\beta_\pm>|\dot R|\). Determine the ingoing shell crossing
from \(v_+(s_i)=t_e+r_{*,+}(R_{\rm out})\), then the outgoing crossing from
\(u_-(s_o)=T_-(s_i)+r_{*,-}(R(s_i))-2r_{*,-}(R_{\rm in})\).
This forces \(s_o>s_i\) and gives
\(t_r=T_+(s_o)-r_{*,+}(R(s_o))+r_{*,+}(R_{\rm out})>t_e\).
Both plateau crossings see the same radius and lapse relation, so
the additive phase cancels exactly and the after-cycle echo equals
the before-cycle echo. During motion their delay can differ, but the
order is preserved. Numerical measurement uses the proper-clock lapse
at the exterior station instead of comparing different clocks.

For the resolved shell example \((GM_-/r_e,G\Delta M/r_e)=(.98,.15)\)
the calibrated phase is -7.760523715 r_e/c, yet the same
outside clock reads 88.104055714 r_e/c for the echo both
before and after the cycle. The maximum \(|p|/\sigma\) is
0.07526; the minimum sampled arrival-map
slope is 0.99304. The small-mass check
\(G\Delta M/r_e=8	imes10^{-10}\) still resolves a nonzero phase
(-4.01687e-08 r_e/c) without changing the conclusion. That
case is a local matching benchmark, not an embedding in the actual
MMP mouth.

## Literature boundaries and next experiment

The exact local shell jump is standard. The useful new-to-project work
is the finite-separation integrated orbital budget with endpoint and
branch corrections, and the explicit discrimination between acquired
one-way phase and a same-clock return in the local source geometry.
[Maeda](https://doi.org/10.5281/zenodo.23917339) and
[Tsai v4](https://hexagonmath.org/2611.00646v4) treat different 2D
clock and exterior hypotheses (Tsai labels the latter AI-generated,
and it is neither a peer-reviewed 4D result nor a prerequisite here).
The [axial stability issue](https://arxiv.org/html/2610.09847v2#S9.SS2)
and retarded exterior matching are still open. No spectrum from a
frozen passive conduit is assumed to survive the orbit.

The next useful calculation is a **two-mouth** switch-on/switch-off
experiment with the full matched radiation and stress budget.
Transport both oriented clock maps from one common initial state and
compare \(A	o B	o A\) to an exterior-only control on the same proper
clock. Determine whether a nonzero post-cycle relative mouth mapping
survives when the shell's one-mouth phase is no longer the only
calibration. Bound actuator work, leakage, local absorption, and
positive lapse rather than inserting \(\Phi\) into a throat delay.
If an independent calculable matching route is absent, test a
different conserved source instead of extrapolating this phase.
This round used independent Codex checks of orbital PN/exchange,
the source/budget and primary prior art, and an extra analytic
check of the shell orientation and null radar map.

Reproduce from the workspace root:

    python -B chronos/chronos_next_drive/mmp_clock_budget.py --output research-mission/mmp-clock-budget-verification/results.json
    python -B chronos/chronos_next_drive/mmp_shell_phase.py --output research-mission/mmp-clock-budget-verification/shell-results.json
    python -B research-mission/mmp-clock-budget-verification/clock_oracle.py
