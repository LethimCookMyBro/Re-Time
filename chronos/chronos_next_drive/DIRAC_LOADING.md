# Can occupied neutral Dirac modes source a regular macroscopic throat?

**Scope.** Return from abstract process clocks to a concrete source in four-dimensional Einstein gravity. We test a static spherically symmetric neutral Dirac source with finitely occupied, positive-frequency, normalizable stationary modes. Angular multiplets are populated or mixed so that the summed stress is static and spherical. There are no cross-shell coherences, external electromagnetic fields, extra classical stresses, or vacuum RSET in this test. Set c=ℏ=1 and keep G explicit. This is a necessary source test before doing dynamics, mouth manipulation, or a two-choice time-travel trial.

## 1. An ANEC violation is not a matched source

[Weinbaum (2026), Eqs. (112)–(113)](https://doi.org/10.1103/g89c-gqyf) gives a held metric on which a normalized stationary positive-frequency mode violates averaged radial null energy. In the paper's affine coordinate x and mass units μ=1,
\[
ds^2=-f^2dt^2+f^{-2}dx^2+r^2d\Omega^2,\qquad
f=300[1-.8e^{-(x/300)^2}],\quad
r^{-1}=[1+(x/300)^2]^{-1/2}+f e^{-9x^2}.
\]
We independently shoot the even j=1/2 radial equation inward from both ends, terminating on the local decaying eigendirections. Write the real rescaled components as u=exp(a)cos φ and v=exp(a)sin φ. The system deduced from Eq. (60) is
\[
\phi_x=\frac{\cos(2\phi)}{fr}+\frac{\sin(2\phi)}f+\frac{\omega}{f^2},\qquad
a_x=\frac{\sin(2\phi)}{fr}-\frac{\cos(2\phi)}f .
\]
Match sin(φ_L−φ_R)=0 at x=0, align amplitude, normalize ∫S/f² dx=1, where S=u²+v², and integrate Eq. (113). At edge 4200 the solver gives ω=111.8833433 and ANEC=−3.59014595 in the paper's radial convention. Extending and refining from edge 2000 changes ANEC by 4.7e−5, with no change in its sign. The [Cartesian oracle](../../research-mission/dirac-loading-verification/cartesian_oracle.py) instead integrates the two original Cartesian spinor components, rescaling each step, and integrates the original Eq. (113) terms directly; it gives ω=111.8833433889 and ANEC=−3.590214740. This is an independent reimplementation from the published equations, not the author's simulation data. The Eq. (91) angular convention gives 4π times the isotropic one-particle mixture stress used below, so the same numerical ANEC for that single physical mixture is divided by 4π. The sign is unaffected.

**Independent Einstein check.** Use proper radial distance ds=dx/f. At the throat R=r(0)=1/61, r_s=0 and r_ss=−f(0)²(r⁻¹)_xx(0)/(61²)=1044.875259 in these units. Einstein's Hamiltonian constraint requires
\[
8\pi G R^2 \rho_\mathrm{geom}=1-2Rr_{ss}=-33.25820522 .
\]
This is a negative local energy density, but every positive-frequency excitation under the stated neutral model gives nonnegative local energy density. No rescaling or mixing of such excitations can source this held metric, even though its test-mode ANEC is genuinely negative. This does not contradict the paper, which constructs a test field and solves a separate coupled search. It explains precisely why this useful positive ANEC control is not itself a geometry to load with those modes.

## 2. Finite-occupation support bound for a different throat

For any regular static spherical geometry define the lapse N(s)>0 and areal radius r(s) in proper radial distance s. Let s=0 be a throat with radius R and assume r≥R for at least a proper distance R on either side. A global minimum satisfies this on a regular complete spherical slice. Define the nonnegative tidal parameter
\[
b=R\sqrt{\sup_{|s|\le R}(N_{ss}/N)_+}.
\]
No assumption of reflection symmetry or a minimum lapse is needed for the first bound. The magnitude of N_{ss}/N is a static orthonormal radial tidal component (sign depends on the curvature convention), not a coordinate acceleration. Use the side where the initial lapse derivative is nonpositive pointing away from the throat. Comparison of the lapse with its constant-coefficient second-order upper equation gives N(s)/N(0)≤cosh(bs/R) there. Indeed, start with a nonpositive initial linear term and solve the inhomogeneous equation N_{ss}−(b/R)²N≤0 using its nonnegative retarded Green kernel. If N_s(0)=0 the estimate holds on both sides.

Let each block j be a radial mode with angular Dirac eigenvalue magnitude κ_j=ℓ_j+1/2≥1, mass μ_j, positive Killing frequency ω_j and angularly summed physical occupation n_j (e.g. at most 2 for one j=1/2 shell of one parity and radial level of one species). Its local static energy is E_j=ω_j/N. For real radial components in the two parity sectors, Eq. (60) has a frequency contribution proportional to an antisymmetric matrix in proper s. The symmetric part has operator norm
\[
U_j(s)=\sqrt{\mu_j^2+(\kappa_j/r(s))^2},\qquad U_j(s)\le U_{0j}=\sqrt{\mu_j^2+(\kappa_j/R)^2}.
\]
It follows exactly that the rescaled squared amplitude satisfies |S_{j,s}|≤2U_{0j} S_j, regardless of how large the frequency or lapse gradient is. The physical radial occupation density p_j is proportional to S_j/N, and ∫p_j ds=n_j, from the conserved Dirac inner product (Eq. (62)). Its local three-density is p_j/(4πr²). Thus on the selected side, p_j(s)≥p_j(0)e^{−2U_{0j}s}/cosh(bs/R). Set D_j=R U_{0j} and
\[
I(D,b)=\int_0^1\frac{e^{-2D y}}{\cosh(by)}dy .
\]
Normalization gives p_j(0)≤n_j/[R I(D_j,b)], or p_j(0)≤n_j/[2R I(D_j,b)] if the comparison works on both sides. This prevents compensating for large geometry simply by multiplying a single bound state's amplitude.

Eq. (96) gives ρ_j=E_j p_j/(4πr²) and p_{r,j}≥(E_j−U_j)p_j/(4πr²), since the two pressure bilinears lie in the disk D²+P²≤S² (these bilinears are distinct from D_j above). Sums over independently occupied modes preserve the inequality. At r_s=0 the radial Einstein constraint for this **only** source is p_{r,tot}=−1/(8πGR²). Therefore a necessary one-sided condition is
\[
\frac{R^2}{2G}\le\sum_j\frac{n_j [D_j-E_j(0)R]_+}{I(D_j,b)}
              \le\sum_j \frac{n_j D_j}{I(D_j,b)} .
\]
For two-sided comparison the left side is R²/G. This exact normalized bound can reject asymmetric lapses as well as symmetric ones. It does not use the sign of the divergent parts of a vacuum stress, an assumption about another throat's asymptotic parity, or about how a mouth accelerates.

A simpler conservative estimate for implementation is
\[
I(D,b)\ge \frac{1-e^{-(2D+b)}}{2D+b},\qquad
b\ge\frac{(1-e^{-2D})R^2}{2G nD}-2D
\]
for one occupied shell, where the lower bound on b follows using 1−e^{−(2D+b)}≥1−e^{−2D}. A negative lower bound can be replaced by zero. At R=1 metre for a hypothetical **neutral electron-mass** field, one completely occupied κ=1 level (n=2), the pressure budget divided by the required throat pressure magnitude is at most 1.402e−44 when b≤1. Even allowing b=R/ℓ_P (Planck curvature in this component) gives at most 1.675e−22. Supporting that radius with just this shell would require ℓ_P sqrt(sup (N_{ss}/N)_+)≥5.97e21. These are bounds, not inferred real densities or a model of a charged electron. They scale with the specified populations; adding a second such filled shell can at most double the numerator at the same tidal scale. [CODATA 2022](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45) supplies the masses and ℓ_P.

### Additional exact filter when the throat has the lowest lapse

If N(0)=min N globally, a nontrivial bound state with the usual strict end gaps must have E_j(0)>μ_j. Integrate the first identity in Eq. (108) (or its parity partner) to get ∫(μ_j S_j+E_j P_j)ds=0. If E_j≤μ_j throughout, the integrand is nonnegative and strictly positive in a nontrivial asymptotic tail because of the strict gap. Thus a binding region needs E_j>μ_j. Independently, at a flaring throat the radial null Einstein source is negative, whereas each mode has ρ_j+p_{r,j}≥(2E_j−U_j)p_j/(4πR²). At least one occupation must satisfy 2E_j(0)<U_{0j}, and hence μ_j R<κ_j/√3 if the lapse has its global minimum at the throat. A heavy low-angular shell cannot be the negative-null contributor in that geometry. The same reasoning gives the necessary off-throat deeper-well ratio N(0)/N_min>2μ_j/U_{0j} for a contributing shell; this does not exclude off-throat wells.

The tension bound also simplifies in a minimum-lapse geometry. Write M=μ_j R, D=√(M²+κ²). The function (D−M)/I(D,b) decreases with M: ∂_M log(D−M)=−1/D, and −∂_D log I=2〈y〉≤1/D because on [0,1] the truncated exponential is multiplied by decreasing sech(by). Thus the total two-sided necessary bound becomes independent of μ and ω:
\[
R^2/G\le \sum_j n_j\kappa_j/I(\kappa_j,b).
\]
At b≤1, a single full κ=1 shell requires R≤2.513ℓ_P by the analytic exponential comparison (the direct quadrature is slightly tighter). This is not a reliable semiclassical construction near ℓ_P; it excludes the large-radius smooth branch in this source class.

## 3. What remains physically relevant

- [Weinbaum's fully coupled search](https://arxiv.org/html/2607.28738#S5) uses the free neutral field, omits vacuum stress by construction, and reports numerical one-frequency parity/continuation obstructions. Neither result constitutes an all-multi-shell no-go. Opposite-parity multiplets with different positive frequencies evade the same-frequency spectral-degeneracy assumption, but for small angular numbers and few occupations the normalized macroscopic budget above still applies. In an asymmetric two-ended solver the decay rate on the *same* affine x coordinate is q_±=sqrt(μ²f_±²−ω²)/f_±². At common μ, fixed strict gaps, the higher frequency is slower at both ends; changing lapse asymmetry does not by itself invert asymptotic dominance. This is not a statement about intermediate-radius stress dominance.
- [Konoplya–Zhidenko (2022)](https://doi.org/10.1103/PhysRevLett.128.091104) found smooth asymmetric classical charged EDM geometries, and [Kain's time evolutions](https://doi.org/10.1103/PhysRevD.108.044019) found trapping of through-throat rays in the cases studied. They do not demonstrate remote reception through all such geometries or a coupled QFT evolution. In [Kain's quantized-matter mean-field study](https://doi.org/10.1103/PhysRevD.108.084010), the gauge-invariant local energy factor is (ω+eA_t)/f; gauge-dependent bare ω alone is not a sector test. A radial Maxwell field gives zero radial null stress, but changes the radial pressure constraint. The charged model and a conserved renormalized interacting source are different from the neutral-only bound; dropping charged self-interaction in only one equation is not a conserving alternative.
- Many occupied radial levels, large angular degeneracy, external fields, and the nonlocal vacuum/Casimir contribution may change source capacity; none is licensed by treating a fitted stress as a state. For vacuum stress, require a specified Hadamard state, covariant fermionic renormalization and fixed gravitational counterterms, see [Zahn](https://doi.org/10.1142/S0129055X13300124). A static regular metric with positive lapse has a single-valued temporal t and no CTC. Even a successful sourced static bridge needs a separate stability and remote reception calculation before a common-exterior clock manipulation or a sealed-record bit test.

[Code](dirac_loading.py) · [results and parameter scan](../../research-mission/dirac-loading-verification/results.json) · [primary PDFs](../../PAPER/dirac-loading/MANIFEST.json).

**Decision.** Do not advance a few free low-angular occupied shells to a macroscopic two-mouth proposal, whether or not a microscopic positive-frequency BVP can be found. A defensible next source test is to quantify the state-dependent contribution that is missing (renormalized vacuum or a defined many-mode occupation), including both independent throat Einstein components before attempting a clock shift. Keep the held-metric ANEC example as the reproduction control, not a counterexample to chronology protection.
