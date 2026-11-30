# A smooth common-exterior flyby: an early ray, not a physical past bit

**Result.** A free null ray in an exact smooth Lorentzian metric returns to
the same static station earlier on its proper clock by 0.0406185082 R/c.
The stress required to make that metric violates both radial and angular
null energy conditions. There is also a compactly generated future
Cauchy horizon for the default geometry and the stated initial surface.
The ray is a geometric positive control, not a protocol for independently
writing a message to the past. The flyby idea is already in
[Thorne (1993), Fig. 3(c)](https://www.its.caltech.edu/~kip/scripts/PubScans/II-121.pdf);
[Kim and Thorne (1991), Sec. III](https://doi.org/10.1103/PhysRevD.43.3929)
and [Visser (1994)](https://doi.org/10.1103/PhysRevD.49.3963) provide
thin/short-throat and optical comparisons. The finite smooth benchmark does
not claim priority for the mechanism.

## Global construction and the limiting loop

Use c=1 and signature (−+++). In one Minkowski exterior, excise two timelike
tubes of round radius R measured in their inertial rest frames. Their center
worldlines are Z_A(s)=(s,0,0,0) and Z_B(s)=(γs,γβs−D,b,0), with γ=(1−β²)^−1/2.
They never meet when b>2R. Glue a single handle at both lips with metric

    g = −ds² + dl² + r(l)² dΩ²,   −H ≤ l ≤ H;   B at −H, A at +H.

Use equal proper labels s on the glued lips and a fixed isometry of their
spheres. The relative time lapse in the exterior comes from the moving
inertial frame, not a reset at emission. Set r even, r′(0)=0, and
r″(l)=χ(l/d)/(d∫₀¹χ(z)dz), where χ(z)=exp(−1/(1−z²)) for |z|<1 and
zero otherwise. Choose the integration constant so r=R−H+|l| for |l|≥d,
with 0<d<H<R. Then r(0)=R−H+∫₀ᵈ l r″(l)dl>0. The induced metric, both
open flat collars and all their jets match the inertial exterior charts:
there is no surface layer. This specifies a time-orientable metric and its
conserved Einstein stress, not a stable material action or a mechanism for
forming the topology.

The adjusted label T=s−l is nondecreasing on future causal curves in the
handle. An exterior A(T)→B(T) connection, for arbitrary lip angles, can be
extended by two radial null segments of rest-frame length R in the
*comparison* Minkowski space. Therefore

    C₊(T) = Z_B(T+R−H)−Z_A(T−R+H)

must be future causal. The reverse comparison is
C₋(T)=Z_A(T+R+H)−Z_B(T−R−H). Put C=(γ+1)/(γβ), K=2(γ−1),
s_c=DC/2, L₊=D/2+(R−H)C, L₋=D/2−(R+H)C. Then

    ||spatial C±||²−(C±⁰)² = K[(T−s_c)²−L±²]+b².

For D>2(R+H)C, L₋>0. Wherever the reverse squared norm is nonpositive,
|T−s_c|≤L₋ and C₋⁰=−γβ L₋−(γ−1)(T−s_c)<0. Forward equal-label
causality thus requires

    T₋ ≤ T ≤ T₊,      T± = s_c ± sqrt(L₊²−b²/K).

If the radicand is negative there is no equal-label connection. For an
actual future cross-exterior leg with final T no larger than its initial
T, appending or prepending motion along the relevant mouth worldline gives
the same-label comparison at both ends. Hence both labels must lie in
[T₋,T₊]. A same-mouth exterior leg strictly increases s. Any finite
transmitting loop needs a nonincreasing exterior leg; tracing back from a
minimum lip label through any constant-label bridge segment shows that
this minimum too must be in [T₋,T₊]. This is an enclosure for transmitting
loops, not a global slicing time or a location for the entire Cauchy horizon.

At a simple lower root C₊ is future null. Strip the two radial segments to
leave an exterior null chord. In each rest frame it departs/enters in the
radial direction; the inertial tube sections are convex, so the chord
does not re-enter their interiors. Choose a fixed orientation-reversing
angular isometry that maps the entry outward normal at B onto the exit
outward normal at A, preserving the transverse z direction. The bridge leg
is radial, lasts 2H, and closes the smooth null orbit. For slightly larger
T the same lip angles have timelike-separated exterior endpoints. For
example, the derivative of the lip squared norm at T₋ is the negative
derivative 2K(T₋−s_c) multiplied by the positive ratio of the lip chord to
C₊⁰. There is room to use a strictly timelike bridge leg as well. The
computed shooting witness below instead uses a free returning null ray
followed by timelike waiting at the station; the push-up property gives a
closed timelike curve through that station.

## Same-station measurement and optical control

The static station is on the critical chord at y=b/2. Its proper clock is
the exterior Minkowski t, with origin as fixed above. Shoot to the first
convex B hit in its own rest frame, propagate freely through the bridge
using conserved angular momentum per unit energy j, and solve for the
outgoing intersection at the original station:

    Δs = ∫ dl / sqrt(1−j²/r²)
    Δφ = ∫ j dl / [r² sqrt(1−j²/r²)].

With R=1, H=.5, d=.35, β=.6, b=5, D=15 the comparison interval is
[22.5−sqrt(31),22.5+sqrt(31)], and the closed null ray crosses the station
at 19.1112650918. A later emission at 19.2312650918 is received at
19.1906465837 on that same clock. A precritical control at 19.0712650918
returns at 19.0849864532 instead. An 80-node quadrature check on the
+0.08 offset case changes reception by −7.11e−15 in normalized units.
This compares two events on one worldline, not synchronized distant clocks.

The B-frame energy ratio at the periodic orbit is
λ=γ(1−βn_x)=1.51956916274. The first derivative of received time with respect
to emission time is 1/λ=0.6580812671, independently checked by shooting.
For the out-of-plane screen, J″=(r″/r)J in the bridge. Writing I=∫dl/r²,
the bridge transfer in (J,J′) is

    [[1+RI, R²I], [2/R+I, 1+RI]].

This follows by taking r and r∫dl/r² as independent solutions and using
the flat collar slopes −1,+1. The exterior chord of length L followed by
the rest-frame energy normalization gives [[1,L],[0,1/λ]]. The one-lap
eigenvalues in this screen are 0.03511168 and 18.74251735; independent RK4
agrees with the bridge matrix to 1.03e−11. This is not a stress or
stability calculation: one screen defocuses while the frequency increases.

At fixed dimensionless parameters the selected ray scales to a 13 s
advance at R=9.59489e10 m. The magnitude of its proper energy integral
divided by c² is 1.49891e38 kg. Neither is an optimized requirement, and
the proper energy integral is not the ADM mass of the flat exterior.

## The required source fails two independent tests

With zero cosmological constant, Einstein's equation gives, in the
orthonormal frame,

    8πG ρ       = (1−r′²−2rr″)/r²,
    8πG p_l     = (r′²−1)/r²,
    8πG p_Ω     = r″/r.

For one radial passage normalized to unit bridge energy, integration by
parts gives 4πG∫T_kk dλ_aff=−2/R−∫(r′/r)²dl (−3.042323445 here).
This is a finite passage integral, not an assertion about a complete
achronal null geodesic. The volume-weighted transverse identity is
G∫(ρ+p_Ω)dV=H−R (−.5 here), since
8πG r²(ρ+p_Ω)=1−(rr′)′. More generally, for any positive-radius
ultrastatic handle with these equal-radius flat jets, transverse NEC
everywhere would imply F″≤2 for F=r². The right-hand data then give
F(l)≤(R+l−H)². If 2H≥R this forces a zero at l=H−R; otherwise the bound
at the other lip contradicts F(−H)=R². This rules out a static radial
minimally coupled P(X,φ) scalar (even phantom), which saturates the
angular null contraction, plus ordinary radial Maxwell, which does not
violate it. It is not a result for general time-dependent matter.

For a static lapse N with flat jets the integrated identity instead reads
8πG∫Nr²(ρ+p_Ω)dl=∫Ndl−2R. Thus mean N≥R/H is a necessary condition for
angular NEC in that broader ansatz; it neither establishes a viable source
nor preserves this timing calculation. Optical transit then uses ∫dl/N.

A separate initial-state-independent test within the ultrastatic ansatz
uses the 4D conformal trace. For a neutral CFT alone, with no other trace
sources, external backgrounds, or boundaries, the semiclassical Einstein
trace with curvature-square counterterms has the form

    −𝓡 = (G/2π)(c_CFT W²−a E₄+b□𝓡).

Here ℏ=1 and b includes the finite local ambiguity. See [Duff, Sec. 3](https://arxiv.org/abs/hep-th/9308075).
For the metric above, the spatial sectional curvatures are K₁=−r″/r
twice and K₂=(1−r′²)/r² once, giving E₄=0, W²=4(K₁−K₂)²/3,
𝓡=4K₁+2K₂, □𝓡=𝓡″+2r′𝓡′/r. For b=0, the derivative of the trace
equation with respect to r″ at a flat jet is 4/r, so the implicit
second-order ODE uniquely continues the flat collar as long as r>0.
For b≠0, the equations for (r,r′,𝓡,𝓡′) are a regular first-order
system for r>0 and imply the same flat continuation by uniqueness.
Neither can join to the positive-radius throat. This excludes this source
and ansatz together; it says nothing universal about CFTs on nonultrastatic
or curved exteriors, traceful matter, or higher-derivative gravity.

## Initial surface, horizon and the limitation of semiclassical evolution

For the default geometry use s=0 inside and t=f(x) outside. Define f by
convolving the following function of u=x+D with an even nonnegative
normalized smooth bump supported in |u|<.25: βu for |u|≤2,
β sign(u)(4−|u|) for 2≤|u|≤4, and zero elsewhere. The smoothed f retains
|f′|≤β, matches the entire B s=0 cut and a collar (γR=1.25<1.75),
and vanishes at A. This is a smooth edgeless spacelike partial Cauchy
surface S: t−f is strictly increasing in the exterior on future causal
arcs, s is increasing inside, and their signs match on each seam (the
exterior time difference is strictly increasing on each material tube
generator and vanishes at s=0). The explicit station loop lies in I⁺(S),
outside D⁺(S), whereas the stationary station initially has a
neighborhood in D⁺(S). Thus H⁺(S) is nonempty.

To test compact generation, follow the null generators of H⁺(S) into
the past. There are no endpoints on an edge of S. A tail staying outside
has t→−∞, and one confined to the bridge has s→−∞, both incompatible
with staying above S. Tangent contacts in the flat collars do not switch
sides. Actual exterior legs connect distinct tubes by convexity, cannot
accumulate at a spacetime point (their transverse span is at least b−2R),
and must recur. Above U=29>T₊ every exterior leg strictly decreases T in
the past, and bridge legs do not increase T in the past. If the lip
itinerary never enters T≤29, the decreasing labels converge to L≥29.
Compactness of angular endpoints and closedness of the Minkowski causal
cone would then give an equal-label exterior connection at L, contrary
to the comparison interval. Once below 29 the past itinerary cannot
exit above 29: such an exterior leg would be nonincreasing in future T
with an endpoint outside the interval. All lip labels are ≥−H because
the generators stay above S. Bounded lip events, exterior null chords
in bounded Minkowski causal diamonds, and bounded bridge times with
compact spatial sections give one compact set which eventually contains
every generator traced to the past. This establishes compact generation
for this default construction, without identifying all base points with
the computed orbit.

[Kay–Radzikowski–Wald (1997), Theorem 2](https://arxiv.org/abs/gr-qc/9603012)
then obstructs a locally Hadamard extension of the two-point function of
an initially Hadamard linear Klein–Gordon field at the base points (if
extended as a distributional bisolution). Ordinary local point-split
stress is ill-defined there. This does not compute where or when
backreaction destroys the metric, nor show divergent stress along every
approach.

## Reproduce and decide

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_smooth_flyby.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/smooth_flyby.py --output research-mission/smooth-flyby-verification/results.json
```

[Data](../../research-mission/smooth-flyby-verification/results.json) ·
[Run record](../../research-mission/smooth-flyby-verification/VERIFICATION.txt) ·
[Primary-source metadata](../../PAPER/smooth-flyby/MANIFEST.json).
The numerical tests cover geometric and stress controls, not the QFT theorem.
Do not further optimize this metric's apparent head start while the source
and state both fail. The next model must specify independent matter dynamics,
its allowed state or a justified change to those hypotheses, before chasing
an earlier return. A past-bit test still needs two compatible interventions
with a common precursor and an unconditional detector.
