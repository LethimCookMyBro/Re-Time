# A massive companion separates Galileon closure, spectral growth, and controllability

**Result.** For the stated derivative interaction on an eternal periodic
background, any finite companion mass and nonzero mixing produce an exact
spatially periodic growing mode if and only if the ideal combined cones
permit negative time per winding. At the threshold both individual
principal symbols are still Lorentzian. The growing modes escape every
fixed `|κ|` range as the threshold is approached; the unregulated result
does not establish an instability within an EFT cutoff. A finite-mass
conversion term also reaches an earlier event on the same already
supercritical ring, without an externally imposed perfect switch. It is
one term, not a uniquely selected global response. No controlled early bit
follows from either calculation.

The comparison is with [Burrage, de Rham, Heisenberg and Tolley (2012),
§4.4](https://arxiv.org/html/1111.5549#S4.SS4) and
[Evslin (2012), §§1,3](https://arxiv.org/abs/1112.1349).
The former estimates global periodic spectra with WKB and separately
considers quantum backreaction; the latter probes local WKB data in a
related coupled model and warns about the global constraint. Here the
finite-mass periodic claim is obtained from the original mode equation,
without adiabatically stitching eigenvalues. It extends the exact massless
control in [GLPV_VACUUM](GLPV_VACUUM.md).

## 1. Fixed action, real coupled cones and common time

Use c=1 and the matter frame −dt²+dx²+dy²+dz². Scale the ring to
L=2π, u=t+x, v=t−x. The deck shift is (u+L,v−L). Pick
f″(u)=a cos u with a≥0 and π₀=Λ³f/2. Fourier-transform the
linearized two-field equations with exp(−iκv+i k_perp·x_perp).
The explicit Galileon-invariant interaction preceding Eq. (81)
gives μ=−4ηκ²f″, with η=g/(2Λ) in the paper's convention:
∂^μu ∂_μ=−2∂_v and □π₀=0. On complex κ the formally adjoint
off-diagonal operator has the *same analytic symbol*, not the
complex conjugate of the evaluated κ². For κ≠0, Eq. (85) is

    Y′ = i[κ f″ M − D/(4κ)]Y,
    M=[[1,η],[η,0]],  D=diag(p²,p²+m²),  p=|k_perp|.

Mass m is a lower-order term. With s=sqrt(1+4η²), the
constant rotation diagonalizing M gives λ±=(1±s)/2 and
two Lorentzian characteristic metrics −du dv+λ±f″du²+d⊥².
Put q(u)=min(λ₊ f″, λ₋ f″), and B=a s/π. Future propagation
in either cone has du≥0, with dv≥q(u)du for du>0; if
du=0 a nonzero future null tangent has dv>0 and d⊥=0.
On one winding the optimal integrated slope is −2as=−L B.
At B=1 the optimally switched loop is piecewise null; at B>1
the cone envelope permits negative time around one winding.
This is a cone statement, not an assertion that a given source
prepares or reads the needed mixture.

For B<1 take a periodic h with h′=q−mean(q) and define
T=(u+v−h(u))/2 on the quotient. Along the two future cones,
2dT≥(1−B)du on du>0 and dT=dv/2>0 on du=0.
Smooth h, if necessary, within the strict margin. The ordinary
matter cone also fits inside the envelope, since q≤0. All these
signals share an increasing time function, even when the laboratory
t=constant slice ceases to be spacelike for one sector. On the
subcritical stationary ring the common slices are global Cauchy
slices: the ring is compact, coefficients are periodic, and transverse
speeds in T are bounded. The local mass coupling preserves the
domain of dependence. Retarded response over finite slabs is uniquely
defined and cannot change a readout before a localized choice on the
same matter worldline.

## 2. Exact periodic spectral statement

Let U(κ) propagate Eq. (85) over L, Q(κ)=exp(iκL)U(κ), and
impose QY(0)=Y(0). This is spatial single-valuedness, not a retarded
initial condition. Write Z=exp(iκu)Y, so its generator is
i[κ(I+f″M)−D/(4κ)]. For γ=Im κ>0 its Hermitian part is

    −γ [I+f″M + D/(4|κ|²)].

Integrating the largest Rayleigh rate gives

    ||Q|| ≤ exp{γ L[B−1−p²/(4|κ|²)]}.

At B=1 and mη≠0 the bound is strictly below 1 even at p=0:
when f″≠0 its extremal eigenvector without the mass term is
not in the kernel of the mass matrix. For γ<0 apply the same
bound to the inverse evolution with reversed u. Thus there
are no nonreal roots at or below closure. This also proves a
stronger finite-range statement: for any fixed K, replace
D/(4|κ|²) by the lower bound D/(4K²) for |κ|≤K in the
integrated Rayleigh bound. At B=1 the strict margin persists
by continuity for some interval B>1. Therefore *all* nonreal
periodic roots, not just purely imaginary roots, escape any
fixed |κ| range as B decreases to 1. This is not a conversion
of a κ range into a physical UV regulator.

For B>1, set κ=iγ. Rotate to the eigenbasis of M and flip
one basis sign so the off-diagonal mass term is positive.
After separating the scalar trace contribution, the real
generator is

    [[b(u), d],[d, −b(u)]],
    b(u)=−H cos u + m²/(8sγ), H=γ a s/2,
    d=m² |η|/(4sγ)>0.

This ODE is cooperative: expansion in the off-diagonal term is
a sum over ordered switches with nonnegative terms. Its
monodromy W is strictly positive with determinant 1. Its
Perron eigenvalue is positive and continuous.

For small γ the norm criterion excludes eigenvalue 1 if p>0.
It also does at p=0: in the original basis the largest
eigenvalue of −γ f″M−m² diag(0,1)/(4γ) is bounded by
−γ f″+O(γ³/m²) uniformly in u for fixed m>0.
Integrate, use mean(f″)=0, then include the deck factor e⁻ᵞᴸ.

For large γ the trace of W is dominated by a path that starts
in the second state, switches near π/2, and switches back near
3π/2. Its ordered two-switch term has exponent

    2H[sin(u₁)−sin(u₂)] + [2(u₂−u₁)−L]m²/(8sγ).

The saddle supplies e^(4H)π/H times d². The opposite starting
state has exponentially smaller two-switch weight, zero
switches give bounded exponent, and the sum from four or
more switches is O(d⁴ e^(4H)) for fixed parameters. Hence

    log ρ(Q) = L(B−1)γ − 3 log γ + log[π m⁴η²/(8 a s³)]
               −L(p²+m²/2)/(4γ) + O(1/γ).

For B>1 this tends to positive infinity. Continuity gives
at least one positive imaginary root for every p≥0, with no
uniqueness assumption. The spacetime mode at such a root is
e^(2γt) times a periodic function of u and a transverse Fourier
factor. The unregulated high-p growth scale satisfies
γ ≥ p/[2sqrt(B−1)] from the norm bound and
γ/p→1/[2sqrt(B−1)] on positive imaginary roots. In the
commuting m=0 or η=0 controls the monodromy is diagonal with
ordinary real dispersion, even if the *ideal* envelope would
allow an early ray. The m→0 and high-frequency limits do not
commute. At κ=0 use the original undivided equations: they give
D Y=0 and only allow the periodic null chiral sector at p=0
when m>0, not an exponentially growing mode of this kind.

At η=.3 and p=.9 the converged imaginary-axis bracket gave:

| B | m | γ | 8192-step minus 2048-step |
|---:|---:|---:|---:|
| 1.3 | .4 | 8.031380289 | −1.55e−5 |
| 1.3 | .1 | 11.51443044 | −2.09e−5 |
| 1.3 | .025 | 14.84805858 | −2.62e−5 |
| 1.1 | .4 | 29.91232546 | −1.43e−4 |
| 1.025 | .4 | 149.7339126 | −2.58e−3 |

These are numerical witnesses, not a census of the complex spectrum.
The solver uses positive midpoint matrix exponentials and rescales
the product; an independent RK4 control works directly in the
unrotated fields at moderate γ. A separate check compares the
large-γ asymptote and exact dependence on p². No frequency is
claimed as accessible in a physical Galileon EFT.

## 3. One actual mass-coupled response term, not the global Green function

Retain transverse momentum p=0 for this comparison. In the principal
basis each scalar has the cover coordinate w_i=v−λ_i f′(u), a flat
wave operator −4∂_u∂_(w_i). Its retarded Green function is
−Θ(Δu)Θ(Δw_i)/4 for a delta normalized in du dv. The rotated
mass gives off-diagonal magnitude m²|η|/s. Therefore the single
conversion term minus→plus between an impulse at (t,x)=(0,0)
and the stationary station at (t,0) has contributions

    (m²|η|/(16s)) ∫₀^(t+nL) [t−nL − λ₊ a sin(t+nL) + s a sin u]₊ du

from the finite contributing lifts n. This is a direct convolution
of the two individual retarded kernels, not a perfect-switch rule.
Below closure it is zero at t=−1.3 for a=2.25, and is
0.0001868381885 at t=.5. Above closure at a=3.5 it is
0.0001413808802 at t=−1.3 from lift n=1 (η=.3,m=.4).
Switching off m or η removes the term. A positive strict-volume
contribution also survives small smearing; it is still only this
term, not a prepared-channel measurement.

Globally the subcritical response can be built by Volterra
iteration with the common time. Above closure that construction
does not apply: winding in the envelope cover changes
w=v−∫q by L(B−1)>0 per wind, while u grows by L; enough winds
allow any finite transverse displacement. Thus merely requiring
support in the envelope future places no restriction between two
finite events on the eternal supercritical cylinder. The
periodic spectral calculation already gives homogeneous additions
available to an eternal forced solution. There is no validated
rule here fixing these additions from a normal precursor.

## 4. What a source-driven onset would still need

The cubic action and published derivative mixing do allow a
manufactured exact driven classical background in the decoupling
model. Take P=2π/Λ³=−a(t)cos(t+x), χ=0, with a(t) a C²
quintic ramp from 0 to a_f. Use external source terms −Jππ−Jχχ.
The action contains (g/2Λ⁴)χ[(□π)²−Π_μνΠ^μν]. Thus with
D_H=P_tt P_xx−P_tx² we require

    Jπ/(Λ³/2)=□P−D_H,    Jχ/(Λ³/2)=−η D_H,
    □P=a″ cos u−2a′ sin u,
    D_H=−a a″ cos²u−(a′)² sin²u.

The sources vanish on the stationary plateaus. They specify the
whole trajectory by construction; no dynamics for the actuators
or their energy and stress was supplied. The full linearized
principal matrix at this ramp keeps the same constant field
rotation and, for λ=λ±, gives

    Z_λ^{μν}=g^{μν}+λ[(□P)g^{μν}−P^{,μν}].

Its t,x block has determinant −1−λ□P+λ²D_H,
and transverse eigenvalue 1+λ□P. For a_f=3.5, η=.3, ramp
duration 80, uniform analytic derivative bounds in the code
give det≤−.79802735 and transverse eigenvalue≥.81888494 for
both sectors. The common **local** covector n=dt+.75 dx
has both n·Z·n≤−.16533144. This covector is closed but not
exact on the cylinder. Thus an exact externally driven profile
with a causal initial plateau and local well-posedness can reach
a plateau whose *combined* cones contain loops. This calculation
does not show where along the ramp the normal domain of dependence
ends, solve the driven perturbations through that boundary, or
select a physical quantum state. It also does not implement
the spatial periodic direction in an ordinary laboratory.
The independent source oracle checks the two source expressions
using finite differences of P at 144 events; the largest
normalized source residual is 1.59e−7 at that resolution.

The next useful test is to locate the boundary of the common
initial domain in this manufactured ramp and compute the two
localized source responses only as far as those data determine
them. Compare no-winding, mass-off and forward controls; assess
what independently specified physical controller and UV theory,
if any, can furnish an extension without choosing final data.
Count reliability over both intervention values and all trials,
including missed detections. Do not call the first-order early
term a successful intervention; changing a detector processing
rule cannot repair lost predictivity.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_galileon_mass.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/galileon_mass.py --output research-mission/galileon-mass-verification/results.json
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/galileon-mass-verification/source_oracle.py
```

[Computed data](../../research-mission/galileon-mass-verification/results.json) ·
[Verification](../../research-mission/galileon-mass-verification/VERIFICATION.txt) ·
[Open-paper archive](../../PAPER/glpv-vacuum/MANIFEST.json).
