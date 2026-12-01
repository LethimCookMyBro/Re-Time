# A source test for the smooth flyby: static Einstein–scalar–Gauss–Bonnet

**Decision:** keep [the smooth flyby](SMOOTH_FLYBY.md) as a geometric
control, not as a candidate that can be sourced by this theory. For a
canonical static scalar with no potential or other matter, a smooth
spherical EsGB throat has negative squared radial and angular speeds
for a physical odd-parity gravitational polarization. Dropping the
exactly flat exterior does not remove this local obstruction. A
positive potential can remove the odd-parity obstruction locally;
it does not give a controlled weak-GB bridge, a stable global solution
or an earlier bit.

## Background equations and physical projection

Use c=1, signature (−+++), action

    S=(16πG_N)^−1 ∫√−g [𝓡−(∇φ)²/2−V(φ)+f(φ)𝓑] d⁴x,
    𝓑=R_abcd R^abcd−4R_ab R^ab+𝓡².

The scalar is dimensionless in this normalization; f has units L² and
V has units L⁻². The static metric is −N(x)²dt²+dx²+r(x)²dΩ², where x is
proper radial distance; r,N>0. Write p=r′, u=φ′, a=N′/N, w=f′=f_φ u,
where primes on spacetime profiles are x derivatives. For this ansatz

    Nr²𝓑 = −8[N′(1−p²)]′.

Removing total derivatives after angular integration gives

    L=2N(1+p²)+4r pN′−Nr²(u²/2+V)+8wN′(1−p²).

To vary the radial lapse, use dx=λ dξ and replace every x derivative
with λ⁻¹d/dξ before fixing λ=1. The constraint is the zero energy
condition for L. The radial-lapse and N equations, respectively, are

    C = p²−1+2rap+r²(V/2−u²/4)+4aw(1−3p²) = 0,
    E = 1−p²−2rr″−r²(u²/4+V/2)−4w′(1−p²)+8wp r″ = 0.

The code retains the angular equation and the scalar equation
u′+(a+2p/r)u−V_φ−8f_φ[(N″/N)(1−p²)−2ap r″]/r²=0.
The residuals and normal matrix are computed in proper distance,
not in the areal coordinate which degenerates at a throat.

The normalized odd-sector principal coefficients from
[Kobayashi–Motohashi–Suyama, Eqs. (39), (41)–(43), (50)](https://arxiv.org/abs/1202.4893v5)
are, in this action normalization,

    ℱ=1−4w′, 𝒢=1−4aw, ℋ=1−4pw/r;
    c²_r=𝒢/ℱ, c²_Ω=𝒢/ℋ.

Here c² is measured in the local static orthonormal frame, not a
coordinate time-of-flight. For a smooth arbitrary-radius chart use the
equivalent coefficients as in [Mironov–Rubakov–Volkova (2019),
Eqs. (19)–(21), (26)–(29)](https://arxiv.org/abs/1812.07022v2), then set
the beyond-Horndeski terms to zero and insert f𝓑. In particular the
background geometric Gauss–Bonnet scalar 𝓑 and tensor coefficient 𝒢
are different quantities. At a throat p=0 the two background equations
fix

    ℱ₀=2r₀r″₀+r₀²(u₀²/4+V₀/2),
    𝒢₀=r₀²(V₀/2−u₀²/4),     ℋ₀=1.

For V=0, the radial constraint requires 4a₀w₀=1+r₀²u₀²/4, so u₀≠0
for regular f and metric. At any smooth minimum (including r″₀=0),
ℱ₀>0 and 𝒢₀<0: both speeds squared are negative. This is a
high-frequency physical gravitational-mode failure, distinct from the
monopole-mode instability computed for the dilatonic family by
[Cuyubamba–Konoplya–Zhidenko (2018)](https://doi.org/10.1103/PhysRevD.98.044040).
For V≤0 the angular speed still fails; ℱ need not be positive in that
case. With V>u²/2 the throat can pass the odd sign tests; this condition
does not itself give even-mode stability or a viable EFT. In the V=0
case the orthonormal time-time Hessian of f also has |4∇₀∇₀f|≥1; it
cannot be treated as a uniformly small correction to the Einstein
principal coefficients. In a truncated EFT the negative formal
high-frequency speeds do not predict arbitrarily short wavelength
growth beyond the cutoff.

## Why tails and a potential do not provide a weakly corrected bridge

This second result uses only the background equations, not perturbative
health. It applies with any smooth V, from an exact cancellation
between C and E. Set

    K_Ω=(1−p²)/r², B=2(1−p²)w/r, U=p+B, z=U/N,
    A=[𝒢(U−2B)−p]/r,   ℒ=1−16𝒢(f_φ K_Ω)² .

First expand the derivative of rU/N. The exact off-shell identity is

    (rU/N)′−(𝒢 p²−r²u²/4)/N = −(C+E)/(2N).

Insert p=U−B to get the on-shell identity

    z′−Az = −[r u²/(4N)] ℒ .

If ℒ≥0 everywhere, exp(−∫A dx)z is nonincreasing. A two-ended
spherical bridge with p→−1 and +1 respectively, asymptotically
positive finite N and B→0 cannot obey that inequality: z has opposite
signs in the required order on two finite cuts deep in the ends.
The same test applies to flat opposite-slope lips. Thus such a bridge
requires ℒ<0 with u≠0 somewhere. A potential does not appear in the
identity. Extra minimally coupled matter contributing
8πG_N T_extra to the metric equation adds
−4πG_N r T_extra(k,k)/N to the right-hand side, with k=(1,1,0,0)
orthonormal; radial NEC therefore cannot reverse the conclusion
(ordinary radial Maxwell saturates that NEC). This extension is a
field-equation argument, not a coupled Maxwell stability calculation.

In particular define ε as the larger of 4|aw| and 4|f_φ K_Ω| at
each point. Since 𝒢≤1+ε, somewhere ε²(1+ε)>1, hence ε>0.754877666.
This is a necessary non-smallness bound for *these* invariant
corrections in the static ansatz, not a general EFT cutoff or a
bound on dynamic wormholes. It does not assume N≈1, an exponential
coupling, reflection symmetry or a strongly flaring throat.

There is a separate implication for a throat with ℒ₀<0. The static
normal matrix, using the code's rows (E, angle, scalar) and columns
(r″,N″,φ″), has determinant −2r₀²ℒ₀/N₀ at p=0. The angular row uses
the sign and normalization in the code. Standard weak ends with
aw, pw/r, f_φ K_Ω and the remaining normalized GB matrix corrections
vanishing have determinant of the opposite sign. By continuity a
branch with ℒ₀<0 must encounter loss of static normal-matrix rank
on the way to each such end. That does **not** prove that any
rank-changing point is a singular spacetime: compatibility could
permit a tuned crossing. It is also not a characteristic calculation
of the whole time-dependent system. Conversely the global identity
requires ℒ<0 somewhere, not necessarily at the throat, and does
not by itself prove a determinant crossing for every possible bridge.
For a local counterexample to inferring a rank loss from the sign
change of z, take r=N=1, p=u=1/3, a=−2/3, f_φ=−9/16 constant,
V=37/18 and V_φ=−202/75 at φ=0. The solved jet gives z=0,
z′=1/36, ℒ=−1 but determinant −73/8, with all four static residuals
below 5e−16. This is an open local crossing, not a two-ended solution.

## Independent issue: exact flat collars

When Riemann=0 the metric GB contribution vanishes. Canonical scalar
null stresses then force dφ=0 if no other sources are present, even
before assuming a static scalar on the flat side. V=V_φ=0 there.
At a smooth positive-radius lip with p=±1 and u=N′=0, the static
normal determinant is −2r²/N irrespective of finite f_φ. Local ODE
uniqueness for smooth coefficients continues Minkowski plus constant
φ inward. A first finite departure with r,N>0 is impossible in
this regular static spherical ansatz. This is not a statement about
all nonminimal stealth theories or timelike-boundary data in a
dynamical PDE.

## Numerical falsification and literature differences

An independent finite-difference variation of L checks the residual
signs and radial constraint. Fifty off-shell jets check the algebraic
mixing identity; an independent exponential-coupling throat
calculation checks the solver. Two-sided RK4 integrations use
regular normal jets, with 12 and 48 steps per side:

| Local control (r₀=N₀=1, u₀=.4) | (ℱ, 𝒢, ℋ) at the throat | ℒ₀ | Static determinant | Fine maximum defect |
| --- | --- | ---: | ---: | ---: |
| V=0, linear f_φ=.7, width .01 | (2.04, −.04, 1) | 1.3136 | −2.6272 | 7.712e−13 |
| V₀=.6, linear f_φ=.3, width .06 | (.58, .26, 1) | .6256 | −1.2512 | 1.299e−14 |
| V₀=.6, linear f_φ=.9, width .06 | (.58, .26, 1) | −2.3696 | +4.7392 | 3.837e−12 |

The nonnegative quadratic potential in each selected local example
has an independently specified slope and zero minimum. The latter
two cases have identical throat speeds squared (.448275862,.26)
but opposite signs of the mixing bracket and determinant. Thus a
local odd-parity pass does not decide the global weak-GB gate or
source completion. A pilot at f_φ=.5 became nonconvergent on the
chosen width .06; that pilot is not evidence of a global singularity.
Widths and parameters above delimit only the reported local patches.

The potential jets do not all pass the **even radial** sector.
For the linear coupling, insert X=−u²/2 and areal B_metric=p² in
[Kobayashi–Motohashi–Suyama II, Eqs. (34), (36), (39)–(46)](https://arxiv.org/abs/1402.6740).
For the R action their raw odd coefficients are twice ℱ,𝒢,ℋ
used here, so divide all coefficients, not only those three, by 2.
In the resulting common normalization,
Ξ=4f_φ(1−p²), Γ=−8f_φap/r, Σ=X/2.
For the signed proper-distance expression put
D=2rpℋ+4(1−p²)w, E₁=Nr²ℋ². Then
P₁=(E₁/D)′/N and the polar scalar ghost test has sign
K_eff=D²(2P₁−ℱ)/(r⁴u²). These expressions are taken by continuous
limit from either monotone side of the strict minima; u and D are
nonzero in these examples. At p=0 the squared scalar speed is ℒ/K_eff
and the kinetic factor reduces to 1−64f_φ²r″/r³−16ℱ(f_φ/r²)².
At f_φ=.3 and .9 the kinetic signs both fail: K_eff=−.5264 and
−12.7376, respectively. A third local jet keeps the same V₀ and
r″₀ but uses f_φ=.2; it gives K_eff=.3216 and c²=2.59204.
This is a local radial pass, not the full even angular or
low-frequency spectrum, a signal loop, or a UV front.

The ordinary two-ended stability obstruction can also be checked
directly for this action, without assuming its Horndeski G₅ itself
decays as X→0. For general f, the derivatives of ln|X| cancel in the
normalized Ξ=4f_φ(1−p²) (combine −X G₃X with G₄φY and G₄XY with
(XG₅φ)X in KMS II Eq. (36)). With D and E₁ as above, define Q=D/E₁.
On ordinary smooth patches with p,u,D nonzero, odd ℱ>0 and even
no-ghost require Q′<−Nℱ Q²/2. Where u=0 on an open interval,
the Einstein–potential equations give (p/N)′=0 and Q′=−NQ²/2.
Where p=0 on an open interval the background equations directly
give Q′=−u²/(2N). These cases and continuity give Q′≤0 while Q<0
if the necessary mode tests pass and r,N,ℋ stay positive and
regular. But for opposite standard weak ends Q is negative on
the left and positive on the right. It cannot first reach zero
from below. This is an EsGB specialization of the known
Horndeski obstruction, distinct from the background mixing bound:
it assumes the ordinary scalar/tensor perturbation framework and
positive regular odd coefficients, and does not cover extra matter,
shells, or time-dependent or non-spherical backgrounds.

| Primary work | What it establishes | Why it does not pass this task |
| --- | --- | --- |
| [Kanti–Kleihaus–Kunz (2012)](https://doi.org/10.1103/PhysRevD.85.044007); [Antoniou et al. (2020)](https://doi.org/10.1103/PhysRevD.101.024033) | Dilatonic and other static EsGB backgrounds; reflected two-sided construction with junction sources | Existence and matching do not imply healthy odd modes of a smooth source-only throat; shell conditions change our hypotheses |
| [Ibadov et al. (2020)](https://doi.org/10.1103/PhysRevD.102.064010) | Potentials enlarge the domain of static backgrounds | Does not establish globally stable controlled motion, or a common exterior. No contradiction with the potential gate |
| [Evseev–Melichev (2018)](https://doi.org/10.1103/PhysRevD.97.124040) | Global perturbative obstruction in static spherical Horndeski with its hypotheses | The present source/weak-mixing test is not their global even-sector stability proof |
| [Murodov et al. (2026 preprint)](https://arxiv.org/abs/2609.18475) | Perturbative slow-rotation background and explicit surface response | Not a smooth source-free result or a calculation of its full propagating-mode stability |
| [Kehagias–Riotto (2026 preprint)](https://arxiv.org/abs/2609.28456) | Euclidean complex EsGB saddles | Different signature and real-field assumptions; not a signal geometry |
| [Mironov–Rubakov–Volkova (2023)](https://doi.org/10.1103/PhysRevD.107.104061) | Explicit beyond-Horndeski wormhole passing its stated high-energy checks | Two asymptotic ends, nonzero scalar tail at finite radius, low-energy stability unresolved; Eq. (86) contains singular off-background variations as (π,X) approaches (0,0) |
| [Bakopoulos et al. (2026)](https://arxiv.org/abs/2510.09547) | Nontrivial scalar profiles on a stealth Minkowski metric with a different action | Flatness of the metric does not imply compatible scalar jets for two moving mouths, or a uniformly healthy principal symbol |

This is a derived model-discriminator, not a claim of priority or
of universal chronology protection. We did not solve extra matter,
general stationary rotation, or time-dependent throat dynamics.
To change the decision, exhibit an independently specified action
with finite, nondegenerate physical perturbations on a neighborhood
of the source and its matching data, rather than just on a background
orbit. The first test for the beyond-Horndeski branch is whether
its asymptotic limit is a regular perturbative vacuum of that same
action (including checks across field redefinitions), before
attempting a shared exterior. The success criterion remains a
physically selectable earlier bit on one station's proper clock,
not a faster reference ray.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_esgb_throat.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/esgb_throat.py --output research-mission/esgb-throat-verification/results.json
```

[Numerical data](../../research-mission/esgb-throat-verification/results.json) ·
[Independent controls](../../research-mission/esgb-throat-verification/contrarian.py) ·
[Run evidence](../../research-mission/esgb-throat-verification/VERIFICATION.txt) ·
[Archived papers](../../PAPER/esgb-throat/MANIFEST.json).
