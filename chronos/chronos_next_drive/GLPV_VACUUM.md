# The fixed GLPV wormhole does not approach a regular perturbative collar

**Result.** The metric of the fixed example tends to Minkowski. Along
its exact trajectory the tensor radial cone tends to the matter cone,
and the local scalar norm stays positive at every sufficiently far
finite point. But the limit is not a regular scalar–tensor vacuum in
an open set of small canonical data. With the *same physical metric*,
independent spacelike scalar derivative jets going to zero yield
different limiting radial tensor coefficients, one negative. This
also holds at the other end. A second argument rules out keeping
both the exact metric and the scalar profile in a regular analytic
GLPV action. Neither argument is a claim that the unperturbed
wormhole has a tensor gradient instability at finite radius, or a
measurement of a nonlinear scattering cutoff.

The fixed example is Sec. 4 of [Mironov, Rubakov and Volkova, arXiv
v1](https://arxiv.org/html/2212.05969#S4) ([journal version credited
to Mironov and Volkova](https://doi.org/10.1103/PhysRevD.107.104061)).
This continues [BH_SIGNAL_GATE](BH_SIGNAL_GATE.md), which already
established stationary principal-ray shortcuts relative to photons
and a common time in the ordinary hyperbolic patches. We test the
source and asymptotic vacuum, not another ray on the same metric.

## 1. Reconstruct the tensor couplings from the equations

Use c=1 and the matter metric g of the paper. Set ρ=|r|/τ,
q=exp(−ρ), j=J/τ, p=dj/dρ, and use a dot for d/dρ in
this note. Eqs. (70), (72), (73), (80), (81) imply

    j=ρ+log(1+q+q²),  p=(1−q²)/(1+q+q²),  B=1+sech ρ,
    A=1,  X_b=−B sech⁴ρ/(2τ²),  k=dot(X_b)/X_b.

The exact scalar tends to 0 at the right end, −2 at the left.
The same sign of π′ in the signed r coordinate does not change
the following reconstructed gradient-square products on the two
ends. Take the paper's chosen u=0, w=2, ℋ_b=𝒢_b=1, Ξ_b=Γ_b=0.
Let

    Aᵢ=g₄ᵢ(π) X_b^i,  i=0,1,2;
    C=f₄₀(π) X_b²,  E=f₄₁(π) X_b³.

Do not read the F₄ weights literally from printed Eq. (85); use
Eq. (80) and the stability reconstruction instead:

    F_b = B p² + j(B dot(p) + dot(B)p/2),  S=(F_b−1)/2,
    W=C+E=sechρ/4,   U=(S+4W)/2.

Here F_b denotes the **tensor** coefficient 𝓕 in Eqs. (9),(71),
not the scalar Lagrangian F(π,X). Equations (9),(27),(33) or
(76a–c),(76e) give

    A₀+A₁+A₂=S,          A₁+2A₂=U,
    A₁+6A₂−8C−12E=0,
    dot(A₀+3A₁+5A₂)=k(3A₁+10A₂).

For the last two equations, subtract the Γ and Ξ/J² equations to
eliminate their common J′ term; the remaining derivative with
respect to π is G₄,π+2X_b G₄,πX=0. Convert it to d/dρ including
the derivatives of the weights X_b^i. Hence

    A₂=[(dot(F_b)+4dot(W))/k−3U]/4,
    A₁=U−2A₂, A₀=S−U+A₂,
    E=(A₁+6A₂−8W)/4, C=W−E.

The derivation applies away from the center where k≠0 and p≠0.
Since F_b−1=O(ρq²), W=q/2+O(q³) and k→−4, the five ratios
(A₀,A₁,A₂,C,E)/q tend to (−13/8,9/4,−5/8,15/8,−11/8).
This agrees with the weighted asymptotic reconstruction; printing
unweighted f₄₀ and f₄₁X in Eq. (85) is not compatible with
Eq. (80). This calculation does not require f₀,f₁,f₂ of F.

## 2. Use the reduced scalar kinetic norm, not the bare F_X

Use the spherical gauge after eliminating the nondynamical fields
and retaining δπ (Eq. (23)). It is regular on the tested far
finite patches, not a proposed global gauge through the throat.
For ℓ≥2, put s₂=ℓ(ℓ+1), D=1−2sechρ and

    P₁=(√B/2) d[jD/(p√B)]/dρ,  Δ=2P₁−F_b.

Taking the ratio of Eqs. (26),(25) gives the time kinetic Schur
complement, in the paper's measure and scalar variable:

    Z_π = 2p²(s₂−2)F_b Δ / [j² sech⁴ρ (s₂ P₁−F_b)].

It is positive on the far tail. Its leading scaling is unchanged
by taking large ℓ; this uses a local coefficient, not an assumption
that fixed ℓ remains a high physical angular momentum at infinity.
The expansions give

    Δ=4(ρ−1)q+O(ρq²),
    Z_π~q⁻³/ρ,   X_b~−8q⁴/τ².

Normalize the local scalar using dχ/dπ=√Z_π on the branch. This
defines a point chart on each open tail since π is monotonic, and
χ tends to a finite value with |χ−χ_*| proportional to q¹ᐟ²/√ρ.
Any finite positive constant convention for the Schur norm leads
to the same result. Its background gradient square obeys
X_χ,b~−8q/(τ²ρ). Under a scalar point transformation that leaves
the metric fixed, F₄,χ=(dπ/dχ)⁴ F₄; Hessian terms added by the
chain rule in the antisymmetrized beyond-Horndeski operator vanish.
Thus F₄,χ X_χ,b²=W and

    F₄,χ ~ τ⁴ ρ²/(128q).

A finite raw coefficient in another singular scalar coordinate
would not resolve the problem. The next test uses the physical
tensor propagation relative to matter, not just this coefficient.

## 3. Finite, distinct limiting tensor cones at the same small-data endpoint

At the same field value change only the spacelike gradient to
X=v X_b. The exact polynomial ansatz gives

    𝓕(v) = 1+2(A₀+A₁v+A₂v²),
    ℋ(v) = 1+2[A₀−A₁v+(4C−3A₂)v²+4Ev³].

In the intended GLPV action these are coefficients of the local
radial transverse tensor polarization referenced to the matter
tetrad. One can check without the spherical scalar gauge: in a
spacelike Gaussian radial slicing set π=π(x) and consider a
transverse traceless h_yz(t,x). Its time-derivative coefficient
comes from the tangential Ricci term G₄R_γ. Its radial coefficient
comes from the combination K²−K_ab K^ab at fixed X, with coefficient
G₄−2XG₄X+4X²F₄. In particular, Hessian components along the
transverse slice are π′K_ab and no scalar is needed for the
helicity-2 part with wave vector along x. Hence the radial ratio
is ℋ/𝓕; a negative ratio changes the local tensor principal
equation. This check is local in the jet, not the evolution of
constraint-satisfying finite-amplitude initial data.

At v=1 the exact reconstructed ℋ is 1 and its derivative with
respect to v is zero. Along an independent small-data path take
v=c q⁻¹ᐟ³, with fixed positive c. In the χ chart

    X_χ=v X_χ,b ~ −8c q²ᐟ³/(τ²ρ) → 0.

Both the field and its orthonormal derivative go to their vacuum
values. One may take a locally affine canonical scalar and flat
metric jet for this coefficient test. The limit is

    𝓕 → 1,      ℋ → 1−11c³.

Thus c=0.25 gives ℋ→0.828125, while c=0.5 gives ℋ→−0.375.
The path with v=1 gives ℋ→1. These are inequivalent one-point
limits in a fixed metric matter frame despite vanishing independent
canonical data. This rules out a uniformly regular hyperbolic
vacuum neighborhood with those couplings. It does not say arbitrary
off-shell directions are possible on-shell perturbations. In
particular, neither the sign on the fixed branch nor its known
quadratic-mode calculation is contradicted.

As an independent convention check, the literal factor 2 on
G₄X in the Hessian term of arXiv (1) changes the local radial
coefficient to G₄−4XG₄X+4X²F₄, although the quoted equations
and the [standard convention in the 2019 action](https://arxiv.org/html/1812.07022#S2.E1)
use G₄−2XG₄X+4X²F₄. This difference is O(q¹ᐟ³) along the
test jet; the negative limit is carried by F₄ and persists.
Neither that check nor the canonical scaling provides the full
on-shell mixed scalar–graviton amplitudes. Formal tangential
scalar interaction power counting is a useful follow-up, but a
numerical scattering cutoff, even-mode slow instability, and
nonlinear response of finite source pulses remain unverified.

## 4. Independent fixed-profile obstruction from the background equation

In areal radius R=J the radial metric function is h=Bp². Expanding
the exact geometry yields

    h=1−5q²+O(q³),
    G_tt=(1−h−R dh/dR)/R² ~ −10 exp(−2R/τ)/(τR).

Meanwhile the exact profile deviates from its constant vacuum by
δπ~±2 exp(−2R/τ). In a smooth analytic GLPV action in this scalar
chart, an asymptotically flat constant-scalar vacuum requires
F(π_*,0)=F_π(π_*,0)=0 and G₄(π_*,0)>0. Around it the only
linear scalar term in the *metric* equation is proportional to
G₄,π(π_*,0)(g_tt □−∇_t∇_t)δπ. At A=1 its leading size is
exp(−2R/τ) with a nonzero coefficient if G₄,π≠0; metric
curvature from the prescribed geometry is down by 1/R.
Therefore G₄,π must vanish. All remaining scalar terms are at
least quadratic in the exponentially decaying field/derivative
data (and have regular coefficients), so cannot support the
nonzero G_tt with the prescribed falloff. This rules out a
regular analytic replacement keeping **both** exact profiles,
even if it alters quadratic perturbations. The argument assumes
the same physical metric and a nonsingular scalar chart, and
allows a different conclusion if the tail profile, action class,
fields or physical coupling are changed.

## 5. Consequence for a physical return channel

At ρ=60 the sampled negative path has 𝓕=0.999999999,
ℋ=−0.374999990 and X_χ=−2.79e−23 in the code's τ=100 units.
The background path has ℋ=1. The geometry uses A=1, so no
asymptotic static redshift converts this into a laboratory time
advantage. The result closes the **unchanged** analytic-vacuum
collar option. It does not close a finite curved match in a new,
independently specified source model. Such a replacement must
solve the field equations and radial data, check modes away from
one background curve, and change the common-time conclusion
before more GLPV ray fitting is useful. The [2025 follow-up](https://arxiv.org/abs/2404.06297v2)
derives sufficient full stability criteria and says the old
examples do not satisfy the full set; this is not a proof of
a particular tachyon.

## 6. First exact control for the alternative Galileon mechanism

The next high-value comparison changes the mechanism: use the
two coupled causal sectors of [Burrage et al.](https://arxiv.org/abs/1111.5549)
and [Evslin's counteranalysis](https://arxiv.org/abs/1112.1349).
One demonstrates a geometric combined-cone loop together with
formation and EFT obstructions; the other separates local WKB
behavior from global constraints. An executable discriminator is
to derive a one-parameter precursor and the two-converter response
up to the first loss of common chronology; compare the signed
first-pass path on one matter clock to the actual response allowed
by the coupled equations and boundary conditions. A globally
shared time excludes an early response; pointwise common hyperbolic
covectors are not enough to give a global common time. Require
converter-off and causal controls, and both independent interventions
without postselection. Spatially compact topology in a published
example is not an ordinary laboratory exterior.

One part of this comparison can be settled without an adiabatic
approximation. In Burrage et al. the explicit interaction preceding
Eq. (81) gives a Fourier-space coupling proportional to
κ² f″(u) on π₀=Λ³ f(u)/2. This follows from
∂^μu ∂_μ=−2∂_v with u=t+x, v=t−x. Let the real proportionality
coefficient be −4η, choose a **massless** second field for the
control, and let M=[[1,η],[η,0]]. For nonzero κ, their
two-channel Eq. (85) then reduces to

    dY/du = i[κ f″(u) M − k_perp² I/(4κ)] Y.

Matrices at distinct u commute exactly. Since f′ is periodic,
U(L)=exp[−i k_perp² L/(4κ)] I for **nonzero coupling** as well.
The periodicity condition is exp(iκL)U(L) with eigenvalue 1,
so κ−k_perp²/(4κ)=2πn/L. Its nonzero roots are real for real
k_perp. This excludes the complex-κ prediction derived by
stitching instantaneously sorted branches for this specific
interaction and massless comparator. The crossing at f″=0 is
exact (not avoided) and the constant eigenspecies do not switch
there. It does not rule out the broader paper's strong-coupling
or backreaction mechanisms, nor cover a massive or general
noncommuting interaction.

The eigenvalues λ± of M define two different plane-wave cones
with dv/du≥λ± f″ for du>0. With *ideal local conversion* allowed,
the fastest combined path minimizes the slope:
m(u)=min(λ₊f″,λ₋f″). A closed path winding once on the cylinder
requires Δu=L and Δv=−L. Since f″ has zero mean, the sharp
comparison is ∫m du=−sqrt(1+4η²)∫|f″|du/2. Below equality a
common time is T=u+v−h(u), where h is periodic with
h′=m−mean(m); wherever needed smooth h while preserving the
strict inequality. Above equality the fastest one-winding path
reaches x=L at t<0; the station may close it by ordinary waiting.
For f″=a cos(u), L=2π, η=.3, equality is a=2.69389347592.
At a=3.5 the idealized winding returns with Δt/L=−.252850447547,
while direct 8000-step integrations of Eq. (85) agree with the
exact diagonal monodromy to 2.9e−11 at the sampled real κ.

These results separate a **geometric path with converters** from
the **spectrum of an unforced, exactly diagonalizable system**.
The latter has no dynamical mode-swapping device; the former
inserts an ideal one. The outstanding task is a source and receiver
coupled locally to the action with the required conversion,
prepared in a common causal past. First break commutativity in
a named way (e.g. a massive companion and/or explicit localized
converters) and test the exact response and periodic condition,
rather than analytically continuing a sorted eigenvalue through
a crossing. Neither a real eternal spectrum nor a negative ideal
relay time is a controllable past-bit demonstration.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_glpv_vacuum.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/glpv_vacuum.py --output research-mission/glpv-vacuum-verification/results.json
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/glpv-vacuum-verification/oracle.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/glpv-vacuum-verification/galileon_control.py
```

[Data](../../research-mission/glpv-vacuum-verification/results.json) ·
[Run verification](../../research-mission/glpv-vacuum-verification/VERIFICATION.txt) ·
[Primary-paper archive](../../PAPER/glpv-vacuum/MANIFEST.json).
