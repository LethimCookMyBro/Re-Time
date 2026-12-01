# Driven Galileon ring: the initial-data boundary excludes every earlier same-clock return

**Question.** Does local hyperbolicity of the manufactured ramp in [GALILEON_MASS.md](GALILEON_MASS.md) give a retarded prediction for an earlier receive event? No: for the fixed ramp the joint cone envelope has an exact initial-data boundary, and every earlier same-station return of that envelope lies beyond it. This is not a no-go for all physical theories, and not a proof that a specified UV completion has multiple continuations.

## Model and scalar shooting reduction

Use the flat matter cylinder (t,x,y,z), x periodic with L=2π and transverse coordinates unbounded. Matter clocks fixed in x,y,z measure t up to an additive constant. In the dimensionless normalization the unit is R/c if the physical ring radius is R. The background is P=2π_field/Λ³=−a(t) cos θ, θ=t+x on the cover, with a=3.5 z³(10−15z+6z²), z=clamp(t/80,0,1). Use the published linear derivative mixing rescaled as η=.3 and rotate the two fields by the constant eigenbasis of [[1,η],[η,0]]. Let s=√(1+4η²) and λ±=(1±s)/2. A companion mass and fixed sources do not enter the principal symbol. The two diagonal tensors are
\[
Z_\lambda^{\mu\nu}=\eta^{\mu\nu}+\lambda[(\Box P)\eta^{\mu\nu}-P^{,\mu\nu}].
\]
In (t,θ), their longitudinal components are Z^{tt}=−1−λa cos θ, Z^{tθ}=−1+λa′ sin θ, Z^{θθ}=λa″ cos θ. The transverse block is [1+λ(a″ cos θ−2a′ sin θ)]I, positive by the earlier uniform bound. The timelike covector dσ=dt+.75 dx orients all cones, including the ordinary matter cone. σ is valid only on the cover; its increment per winding on the cylinder is .75L. Normalized future directions dσ=1 are uniformly bounded, including transverse speeds, by compactness of the phase/ramp and the flat/steady tails.

Use the closed convex hull of the future cones (including matter). Projection to t,x cannot exceed the extrema with zero transverse velocity, since the covariant transverse blocks are positive. The rightmost direction maximizes dx/dσ. Its slope w=dt/dθ solves
\[
\lambda a''\cos\theta\,w^2+2(1-\lambda a'\sin\theta)w-(1+\lambda a\cos\theta)=0
\]
on the root continuous from w=1/2 at λ=0. The stable formula is
\[
K_\lambda=\frac{1+\lambda a\cos\theta}
{q+\sqrt{q^2+\lambda a''\cos\theta(1+\lambda a\cos\theta)}},
\quad q=1-\lambda a'\sin\theta .
\]
At w=.5 the polynomial is −λ[(a−a″/4)cos θ+a′sin θ]; hence K=min(K₊,K₋)≤.5, so matter cannot extend this right boundary. Also K≥−1.55 and dσ/dθ=.75+.25K>0. The speed (1−K)/(.75+.25K) strictly decreases with K, proving the rightmost identification. Both slopes and their extrema are locally Lipschitz, including switches. For the active mode w=1 is inside its cone: if λa cos θ≤0, Z^{xx}≥1−.00343−2(.089)>0; otherwise the active-mode inequality gives λa cos θ≤.089+.00343/4 and leaves Z^{xx}>0. Vertical matter-clock motion is also interior of the envelope.

## Existence and uniqueness of the periodic graph

Let F_θ₀(t) advance dt/dθ=K(t,θ) from θ₀ by one turn. Scalar ODE uniqueness makes F strictly increasing. Far below the ramp F−t=π, and on an orbit entirely in the plateau F−t=π−3.5s<0. A fixed point exists by continuity and yields a periodic graph t=h(θ).

Here is a bound excluding additional fixed points. Define K₀=.5+min_λ(λa cos θ)/2. For the active ramp branch and the frozen winner, |w|≤1.55; for the latter λa cos θ≤0 and the same denominator bound applies. Rearranging their two quadratics bounds K−K₀ from either side by .089(1.55)|sin θ| + (.00343/2)(1.55)² |cos θ|, of mean <.091. For any periodic trajectory with minimum m and maximum M, K≤.5 gives M−m≤π. The frozen term has integral π−a s for constant a; as its coefficient in a is nonpositive pointwise, the zero integral of K implies a(M)≥π(1−.182)/s and a(m)≤π(1+.182)/s. Since a(40+π)<π(1−.182)/s and a(65−π)>π(1+.182)/s, every periodic graph lies in 40<t<65.

On this strip a′>.030; the active sign opposes cos θ wherever |cos θ|>.048 by the sign test at .5. For a differentiable active branch,
\[
2\sqrt D\,\partial_t K
=\lambda(a'\cos\theta+2a''K\sin\theta-a'''K^2\cos\theta),
\qquad D=q^2+\lambda a''\cos\theta(1+\lambda a\cos\theta).
\]
Uniform bounds are |λa|<3.794, |λa′|<.089, |λa″|<.00343, |λa‴|<.000445 where defined, and 1.8<2√D<2.20. Integrate an upper bound over a turn, retaining the negative λ₊ contribution on cos θ<−.048. With b=√(1−.048²) the bound is
\[
-\frac{\lambda_+(.030)}{2.20}\,2b+
\frac{.089}{1.8}\,4(1-b)+\frac{4[2(.00343)(1.55)+.000445(1.55)^2]}{1.8}
<-0.00327 .
\]
Absolute continuity in t makes the same θ-dependent majorant valid for secants at switches. The log separation of two ordered periodic trajectories would therefore decrease over the turn, contradicting periodicity. This proves uniqueness independently of RK4 or rounding. For every phase F(t)>t below h and F(t)<t above h. In an individual sector, the periodic function T_λ=t−λa(t) sin θ/2 has Z_λ(dT_λ,dT_λ)<−.72 by the same bounds, so that sector alone has no causal loops. This last test does not grant causality when one also permits relays through a different cone.

## Domain, strict loops and receivers

**Domain of dependence.** For Σ={t=0}, D⁺(Σ) is exactly 0≤t<h(t+x) in the combined cone. Compare curves at equal σ on the cover; no assumption that a competitor has monotone θ or x is needed. Integrating the rightmost ODE backward gives the smallest x, hence the largest t=σ−.75x, among past curves from the event. A past-inextendible curve has σ→−∞ by the uniform speed bounds. Below h the backward iterates F⁻¹ decrease without a lower fixed point, hence the rightmost path crosses t=0 in finite cover time. All past curves must cross it too. On or above h the rightmost path stays on or above the periodic graph forever and never reaches t=0. Thus H={t=h(t+x)} is the future boundary of D⁺; its generators are closed null envelope paths with fixed transverse coordinates. D⁺ here uses the every-past-curve definition, so does not contain H.

**Strict loops.** A closed strictly timelike envelope curve lifts with Δσ=.75nL>0, so n≥1. The rightmost trajectory from the same start has strictly greater x at the same final σ: the inequality is strict in the interior of the cone, and scalar comparison with a Lipschitz upper speed preserves a positive accumulated deficit. Its phase is strictly increasing (dθ/dσ>0); it reaches the terminal phase θ₀+nL earlier than the closed path and hence at smaller t=4(σ−.75θ). Therefore Fⁿ(t)<t, which by monotonicity requires t>h. Conversely, for t>h the turn with slope K finishes earlier. Interpolate to the vertical slope by w=(1−α)K+α, 0≤α≤1. The endpoint depends continuously on α and at α=1 finishes later; a root has 0<α<1 and produces a strictly interior closed curve at fixed transverse coordinates. At H the closed null generator alone does not give a strict earlier return. Both the infimum of the smallest t on a strict loop (min h) and the infimum of the largest t along a strict loop (max h) are limits, not attained. The second follows because a loop's net phase advance is nL, so it visits every phase above h; interpolation from starts approaching h gives α tending to 0 and paths converging to the generator.

**Response implication.** The joint principal system on the Cauchy region below H has a finite-propagation energy estimate (block wave principal part in a common spacelike time; mass and mixing potential are lower order). For two infinitesimal write settings, assume common data on Σ, the same background coefficients, and a local source difference supported in the ordinary chronological future of the read region. No such source lies in the read region's joint past while it is in D⁺: if it did, the ordinary forward path from the read event would close a causal loop through D⁺. The loop could not meet Σ, since t is future-increasing in a neighborhood of t=0. Repeating the loop backward would contradict membership in D⁺. Thus the field difference and the response difference of an identically initialized local detector there vanish. A later coordinate value at an arbitrary spatial point is not sufficient: the ordinary-future support condition matters. This is a support result for the linear model with local interventions, not a simulated detector amplitude. There is no Cauchy prescription for post-H responses from Σ by this argument; it does not prove global nonuniqueness or supply incoming horizon data. Enforcing spatial periodicity on the cover is not itself a propagation prescription.

## Numerical controls and what moves the physical question

[Solver](galileon_ramp_domain.py) and [results](../../research-mission/galileon-ramp-domain-verification/results.json) use the θ map plus a separate x marching equation from the original Z^{tt},Z^{tx},Z^{xx}. The latter computes the fastest return to x=L after writing at x=0, with detector at the same ordinary rest clock. The rightmost path is the earliest arrival for this winding even among nonmonotone x paths, by comparison at equal σ. Flat and eternal limits check both orientation and winding signs. The analytic Euler truncation bound for the independently sampled (52.21,52.24) bracket is <0.000504; floating-point rounding is not interval-enclosed in this replay. Existence/uniqueness above do not use numerical signs.

| Quantity | RK4, 8192 steps/turn |
|---|---:|
| Fixed point at phase θ=0 (not at x=0) | 52.220095946 |
| Minimum / maximum t on H | 51.46161676 / 52.98153748 |
| H on the station x=0 | 52.758671814 |
| Map derivative at the phase fixed point (finite difference) | 0.92437137 |

At station t_write=52.5 the earliest one-winding path arrives at 52.521573526 (later, inside D⁺). At t_write=53 it arrives at 52.982693346 (earlier, outside D⁺). As horizon is invariant but t is a specified clock only at fixed station, these are not frame-free differences between remote clocks. A geometric multiplier is not a detector gain.

### Classical source check: an actuator does not select a continuation

One action-level construction removes explicit external coordinate dependence without changing these linearized cone bounds. This is an analytic construction, not a tested apparatus. Introduce a clock Q^T and a compact phase Q^X with background (t,x). Write B^{IJ}=∂Q^I·∂Q^J and B₀=diag(−1,1). Add
\[
{\cal L}_Q=-\tfrac12 K_Q\delta_{IJ}B^{IJ}+
 C_{IJ}(Q)(B^{IJ}-B_0^{IJ})-J_A(Q)\phi_A ,
\]
where A labels the two original fields and J_A are the previously derived drives. The Q equations on the target reduce to ∂_T C_{IT}−∂_X C_{IX}=F_I=barφ_A∂_I J_A/2. With spatial averaging denoted by angle brackets, take C_TX=∫_{−∞}^T〈F_X〉dS, C_TT=∫_{−∞}^T F_T(S,X)dS and C_XX=∫₀^X(〈F_X〉−F_X(T,Y))dY. They are symmetric, bounded and periodic because the drives vanish off the ramp. K_Q>2 sup||C|| gives a positive target metric with ordinary spacetime principal cones; couplings to the original fields are lower order. Writing B−B₀ and φ−barφ(Q) in the exact Q equations before linearizing cancels possible junction distributions in this C² quintic background; remaining principal coefficients are Lipschitz and lower-order coefficients bounded. No smooth switching through the horizon is inferred.

The local total stress is conserved on shell by translation invariance of the dynamical action. For P=π_field/(Λ³/2) let A_π=Λ³/2. The final null wave carries average T_tt=T_tx=A_π² a_f²/2 in lower-index components while the controller has T_tt=K_Q−2C_TT+J_π barπ and T_tx=−2C_TX. In fact C_TX=A_π² a²/4 and 〈C_TT〉=−A_π²(aa″−(a′)²/2−a²)/4. The [controller oracle](../../research-mission/galileon-ramp-domain-verification/controller_oracle.py) integrates the forces independently and checks their divergence at 63 events (maximum residual 6.55e-10 at normalization A_π=1). A uniform row-sum bound gives a kinetic eigenvalue above 3.57 A_π² for K_Q=64 A_π². These exchange checks hold at fixed flat metric only; the initial energy is finite on a compact transverse torus, or per unit transverse area in R². Positive principal kinetics is not a global Hamiltonian or UV stability proof. The target clock/phase history preprograms the pump. Neither the action nor its exhibited solution demonstrates two independently selectable bits with common preparation through H.

**Decision.** Do not rank a negative winding delay, a convergent Born term, or local conservation as a physical signal. An actual extension must come from dynamics identified independently of final consistency, and must be tested with localized writes and unconditional detector records across both settings. One useful discriminator is finite-band mode conversion with explicit passive channels and an outgoing-noise completion, checked for unique continuation from the same preparation rather than from boundedness imposed at the horizon. If the front cannot be justified with a physical cutoff, keep this branch as a conditional exclusion and compare an independently sourced geometry or a measured forward-clock protocol.

**Primary sources.** The coupled Galileon setup and EFT warning are in [Burrage, de Rham, Heisenberg & Tolley, JCAP (2012), §§4–5](https://doi.org/10.1088/1475-7516/2012/07/004). [Evslin, JHEP (2012), §§2–3](https://doi.org/10.1007/JHEP03(2012)009) examines local WKB stability without the global constraint. Neither local WKB nor the eternal dispersion relation provides an initial-value prescription for this ramp. See [Minguzzi, Rev. Math. Phys. (2019), §2.9](https://arxiv.org/abs/1709.06494) for closed-cone domains, and [Bär, Commun. Math. Phys. (2015), Cor. 5.4](https://doi.org/10.1007/s00220-014-2097-7) for the symmetric-hyperbolic finite-propagation energy argument. The [local source manifest](../../PAPER/galileon-ramp-domain/MANIFEST.json) pins both open preprints. Neither is cited as proving a time machine or a universal no-go.
