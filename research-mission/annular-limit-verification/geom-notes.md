# First coupled geometry stop at ε=.03 (not a physical horizon test)

`annular_gh.cpp` now distinguishes first rejecting Gauss–Jordan pivot, determinant, inverse time normal, optical normalization, and conservative cell mass. It retains the same guards and writes the same accepted trajectory. On rejection it reports numerical stage/time, count and first node per cause, diagnostic scalars and the complete symmetric covariant metric before inversion. `det_accumulated` / `inv00_accumulated` are only partial when inversion rejects; `alpha` is the uncomputed default if rejection occurs before lapse evaluation. `optical_p` is uncomputed for a pre-optical rejection. The independent check diagonalizes the logged 4×4 metric and spatial 3×3 block from those actual stage values, and computes `inv(g)[0,0]` separately from the C++ inversion.

From `.`:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
wsl.exe -d Ubuntu --exec bash research-mission/annular-limit-verification/geom-build.sh
python -B research-mission/annular-limit-verification/geom-run.py original weak-plus weak-minus flat half-cfl box28 fine45 --threads 4
python -B research-mission/annular-limit-verification/geom-report.py
```

The runner saves the full launch command, literal solver stderr, `Exit: N`, seed bytes, accepted CSV, and independent eigenanalysis JSON in `geom-CASE.*`. The build uses portable Zig 0.17.1 / x86_64 Linux musl at `-O3` (verified archive hash in `geom-build.log`). `geom-check.cpp` executes manufactured flat, zero/nonfinite pivot, determinant, time-normal, optical-norm and negative/NaN mass controls. In particular, a zero leading pivot can arise in a finite Lorentzian matrix without that matrix being singular; the existing no-pivot guard is still retained. The first runner wrapper executions stopped after writing valid raw data for `original` and `box28` on a reporting-token bug. Those raw runs were **reopened**, not rerun, after fixing `count` parsing (`geom-batch-reopen.log`, `Exit: 0`); other cases ran after the fix.

## Rejections and coordinate interpretation

| Case | n, dx, CFL | Last accepted t | Rejected SSP step (0-index), stage, t | First reject node; full metric inertia |
|---|---|---:|---|---|
| Original | 24, .168, .08 | .4699530516431925 | 35, 2, .48338028169014086 | (21,21,1): `time_normal`; (1−,3+) |
| Half timestep | 24, .168, .04 | .4766666666666667 | 71, 2, .48338028169014086 | (21,21,1): `time_normal`; (1−,3+) |
| Enlarged box | 28, .168, .08 | .4162441314553991 | 31, 2, .42967136150234742 | (25,25,0): `determinant`; (2−,2+) |
| Matched evolved radius, half spacing | 45, .084, .08 | .4699530516431925 | 70, 2, .47666666666666668 | (42,42,0): `determinant`; (2−,2+) |

For the original run the rejected stage metric has four eigenvalues `[-.4146333996, .01800586494, 1.0069822515, 1.0487691729]`, spatial minimum eigenvalue `-.01813454878`, and independent inverse time component `g^tt=+2.428881449`. The stage metric is locally Lorentzian, but the coordinate-time normal is spacelike; the continued equations would no longer be the intended spacelike Cauchy evolution with that `t`. The half-step run finds the same sampled stage time and node but `g^tt=+5.122096584`; these are not converged near-failure metric values. The rejected point has transverse radius about 4.99, at the outermost evolved corner in x and y, with zero incoming averaged mass for both streams. It does not diagnose a fold on occupied dust.

Enlarging the box at fixed spacing and CFL makes the stop **earlier**, with two negative metric eigenvalues at the exterior corner. The first sample at z=0 has eigenvalues `[-.03884502301, -.02419632884, 1.0059489858, 4.8595887328]`. It is a rejected trial stage, not evidence that a physical spacetime acquires a second time direction.

Halving spacing at the same maximum evolved x/y coordinate `3.528` does not remove the stop. The first rejected corner shifts from z=.168 to z=0 and to a determinant failure (`+.010640712172748312`) instead of the original inverse time-normal failure. This control also halves the two-cell physical frozen layer width and changes the stage time step; it does not isolate a boundary-condition versus discretization cause. All first rejected nodes in the strong comparison are at outermost x/y values and have zero incoming seed matter.

The logged analytical pulse superposition is a diagnostic comparator, not the coupled overlap solution. Writing `H±=ε P f(t±z)` gives `g_zz(bg)=1+H−+H+`, `det(g_tz(bg))=−1+4H−H+` and `g^tt(bg)=g_zz(bg)/det(g_tz(bg))`. This comparator **still has a spacelike slice at the original rejection node/time** (`g^tt(bg)=-.5762665122`, spatial minimum `.2874120326`). The actual coordinate components differ from it by up to `1.33414769`; the stop is not the analytic superposition crossing at that same sample. For n=28 at its first rejected node the background superposition already has two negative eigenvalues; the nonlinear trial metric also has this inertia but differs from the ansatz by up to `4.26804038`. The exact initial **single active incoming pulse** lower bounds on spatial `g_zz` are positive on both full seeded boxes (`.3320856682` and `.2017590674`). This does not make a larger box a convergence test of the interaction or demonstrate a constraint-preserving exterior boundary.

The `.03/.08` trace prefix and complete flat / `.00075` ± traces are byte-identical to the prior archived binary. `Exit: 2` is the literal solver status on each numerical rejection, not a physical event. No guard was lowered or removed. A chart adapted to a physically specified finite exterior requires new matched data/conditions and must separately pass both a nonlinear evolution validation and an actual observer/generator test; overriding `g^tt` or continuing from the rejected stage would not do that.
