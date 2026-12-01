# Retarded drive, detected response and winding leakage in the Galileon ramp

**Question.** Can the first geometric closure of the two-sector Galileon envelope be promoted to an observable, finite-duration signal? This test actually advances launched fields, not just rays. It uses the pre-horizon portion of the same [manufactured ramp](GALILEON_RAMP_DOMAIN.md), with a single prepared initial state and a pulse with two possible signs. It does not select data beyond the horizon.

## Drive and equations

Take the flat cylinder of circumference L=2π, dimensionless variables as before, and only the transverse-invariant sector (not a spatially compact 4D transmitter). The prescribed background has P=−a(t)cos(t+x), a_f=3.5, duration 80, η=.3. Let r=(cos α,−sin α), w=(sin α,cos α), with tan 2α=2η. Write bit b as the source
\[
f_b=b\,r\,B((t-50)/.045)B(x/.06),\quad b=\pm1,\quad B(u)=[\max(0,1-u^2)]^6 .
\]
Use common zero perturbations before the source; this is consistent with equal prepared data on t=0 because the background is fixed and the future problem is unique inside the initial domain. The read operator is χ=w·φ at x=0, projected from the two eigenmodes φ. The projected mass is M=m² wwᵀ; m=.4 by default and M₊₋=.0411596604342. The choice contrast equals twice the + trace by linearity, independently tested with two opposite finite writes in the flat control. The amplitude normalization is arbitrary and does not imply a detector's noise floor.

Use σ=t+.75x only on the nonperiodic cover, and A=−Z^{σσ}, B_c=Z^{σx}, C=Z^{xx}, diagonal by sector. With q=∂_xφ and p=A∂_σφ−B_c q, the local equations are
\[
u=\partial_\sigma\phi=(p+B_c q)/A,\qquad
\partial_\sigma p=\partial_x(B_c u+Cq)-M\phi+f_b.
\]
p is the canonical momentum. To monitor work use the exact identity
\[
H=\frac12\sum_\lambda(Au^2+Cq^2)+\frac12\phi^\top M\phi,\qquad
\partial_\sigma H-\partial_x\sum_\lambda u(B_c u+Cq)
=u^\top f_b+\sum_\lambda[-\tfrac12 A_\sigma u^2+(B_c)_\sigma u q+\tfrac12 C_\sigma q^2].
\]
Here H is not necessarily positive. Hyperbolicity instead gives A>0 and C+B_c²/A>0. A skew-adjoint difference with zero ghost degrees of freedom preserves the discrete work identity before time stepping; RK4 balance is a regression check and not a pointwise accuracy certificate. The propagation bounds allocate the domain before choosing a grid: +7.1 by K≥−1.55, and no left speed −5 or less since the null quadratic on (dt,dx)=(4.75,−5) is at most −2.4375+.0625(3.794)+22.5625(.00343)+2.375(.089)<0. The roots move continuously from flat spacetime, where −5 is outside. Wider boxes independently test numerical branch leakage; this is necessary because centered stencils do not preserve exact continuum support.

The flat control computes the unconverted π response to the same positive/negative source and checks the d'Alembert late value ½(.045)(.06)(∫B)². It also verifies exact sign reversal for the discretization and detects small numerical prefront leakage. Coefficient time-derivative checks stay off switches of the C² background, where the third derivative can jump. The readout is the causal one-pole linear probe dy/dt=ω_c(χ−y); it has no feedback on the pump or fields. The code integrates it exactly for linear interpolation of χ, not with a future-dependent filter. It cannot extend support; the gain applied to a discrete precursor is not evidence of continuum response.

## Applicable image sum and a two-conversion lower bound

Translate the detector, not the prescribed trajectory: one compact source on the base cover, copy n of the detector at x=nL read at σ=t+.75nL. This follows from the helical deck map (σ,x)↦(σ+.75L,x+L); do not impose periodic boundary conditions at fixed σ.

For the entire source rectangle, negative n cannot be causal in the sampled time window (Δσ<0). For n≥1 the earliest possible reach is the rightmost envelope from the corner (t_s,x_s)=(49.955,.06). Scalar comparison at fixed x for the rightmost ray, with dx/dθ≥.5, proves monotonicity in initial t. At t_s minimum the slope dt/dx is positive across the source aperture, proving that the right edge gives the earliest start. More general competing paths need not keep x or θ monotone; comparison at equal σ still bounds their right travel. In the direct lift, t<49.955 is also excluded: any earlier candidate with Δσ>0 would have to launch at x_s<0, and rightmost travel to x=0 cannot reduce t below 49.955 locally.

An [outward interval Euler oracle](../../research-mission/galileon-pulse-verification/frontend_oracle.py) verifies:
- n=1 is excluded through 50.19, with the rectangular edge between 50.19 and 50.20.
- n=2 is excluded through 50.43 and n=3 through 50.55. The fixed-station return map increases in time below t_H, so the same gates exclude every larger n. The n=0+1 sum therefore gives the full linear cylinder response through 50.43 **subject to numerical error**, whereas the .43–.55 extension is only a tagged one-winding trace.
- A single perturbative conversion is insufficient even through 50.55. Start a comparison ray at (t,x)=(49,1.20), σ=49.90. Its x is still ≥.25 at the latest possible σ launch (50.09), even with dx/dσ=−5; it is ahead of every source throughout launch. Every mode-constrained path is dominated in x by the rightmost curve with the same allowed switching sequence. That extremal has monotonically increasing θ in each sector, so optimize its single switch in θ. Propagating four interval states (each mode unswitched, each mode with at most one switch) on a grid of θ and minimizing each step gives the earliest discrete switch. For each mode |K|≤2.65, |K_t|<.063, |K_θ|<2.39. Propagating local Euler error gives <13Δθ; moving the continuous switch to a grid node contributes <9Δθ by Grönwall. At the detector deadline the discrepancy for the best allowed switch remains positive. No artifact of RK4 is used for either reachability exclusion.

Consequently, in the off-diagonal perturbation expansion the no-switch and one-switch responses of the first winding are exactly zero in this window. Keeping the diagonal mass terms in the reference evolution does not change its cones. The leading *possible* contribution is order (m²η/√(1+4η²))², i.e. O(m⁴) as m→0; this is a support statement, not a claim that the two-switch coefficient is nonzero at every event. The mass-off first-winding signal is exactly zero through 50.55. Any numerical mass-off trace is a discretization error.

## Bandwidth and applicability

For the compact separable launch, ∫(B′)²/∫B²=75/11. Thus source RMS angular frequency and spatial wavenumber in the matter frame are sqrt(75/11)/.045 and sqrt(75/11)/.06 respectively. This does not say what frequencies the evolving packet acquires. The proper-frame frequencies on the cover satisfy ω=Ω and k_x=K−.75Ω for phase −Ωσ+Kx. The probe bandwidth is ω_c=5,20,80; it is not a mode cutoff of the underlying PDE and does not make the compact drive exactly bandlimited. No controlled UV scale is assumed. Near H, the ideal ray multiplier ρ≈.92437 would imply a WKB frequency increase 1/ρ per return of closely spaced crests if they actually convert and remain coherent. Neither a multiplier nor a detector filter establishes a causal front or a physical UV continuation.

The [original Galileon chronology study](https://doi.org/10.1088/1475-7516/2012/07/004) addresses EFT validity and stability beyond naive geometric closure. Distinguish phase/eikonal resolution from exact support and local coupling, as explained by [de Rham & Tolley (2020)](https://doi.org/10.1103/PhysRevD.102.084048) and [Carrillo González et al. (2022), Eq. (14)](https://doi.org/10.1103/PhysRevD.106.105018). Those papers do not specify this ring's UV theory. [Open copies and checksums](../../PAPER/galileon-pulse/MANIFEST.json) are archived locally.

## Results and decision

See [solver](galileon_pulse.py), [resolution scan](../../research-mission/galileon-pulse-verification/results.json) and [wide/fine replay](../../research-mission/galileon-pulse-verification/wide-results.json). With the same data and same matter-clock readout (one unit of t is R/c in the existing normalization):

| Result | Measured magnitude in the linear numerical model |
|---|---:|
| False prefront first winding at N=280, fourth-order | 9.09217e−7 |
| False prefront first winding at N=1680, eighth-order | 1.22787e−12 |
| First-winding peak through t=50.43 at N=1680 (full cylinder has images 0 and 1) | 4.86872e−11 |
| Direct χ peak in the same window | 1.61618e−4 |
| Difference between fine fourth- and eighth-order winding traces in that window | 1.36475e−11 |
| Tagged first-winding trace at t=50.55 (not full sum) | 2.57944e−10 |
| Receiver ω_c=20, winding peak through t=50.43 | 2.35236e−11 |

N is the number of x cells per circumference. Widening the same-resolution eighth-order box leaves the station winding trace bit-identical. The fine canonical balance error relative to |source work|+|background work| is 2.48e−8. The compact pulse has ω_RMS≈58.03 and k_RMS≈43.52 in the matter frame. The observed delayed winding is consistent across the fine discretizations, at about 3e−7 of the direct peak in the full-image window. It is a resolved numerical feature compared with the fine prefront floor, not a validated continuum amplitude to all displayed digits. A coarse “early bit” can be larger than the genuine-looking delayed response by orders of magnitude. This remains true even with a signed work diagnostic; a receiver filter cannot repair a wrong numerical front.

**Decision.** Keep this as a delayed mode-conversion benchmark and a stringent rejection test for alleged earlier signals. Neither adding this passive probe nor improving the stencil specifies any post-horizon evolution. Reopen the Galileon branch as a time-travel candidate only with a derived local completion that fixes propagation and provides a controlled proper-frame cutoff including the pump and readout. Otherwise prioritize a different source whose dynamical equations govern the entire proposed route. Do not infer a universal no-go from this ring.
