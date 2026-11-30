# Coupled occupied-ray optical screen

The additional rays are passive: the existing GH/FCT SSP stages evolve the metric, stream phases and cell means without a ray entering the RHS. The tracer consumes the actual stage velocity field, using trilinear interpolation inside the active grid and the solver's transverse/vector and longitudinal/stream reflection rules. The 24 central labels (12 mirrored per stream) start at four transverse points (2.394, 0), (2.325, .65), (1.6, 1.8), (0, 2.394), with longitudinal phase labels .3, .5, .7. All sampled central initial densities must be positive. Each central ray has four companion rays initially offset by ±δ in x and y.

At common coordinate t, form the centered label derivatives from the companion rays. Let $\gamma$ be the spatial metric, $p_i$ the stream phase gradient and $w=\gamma^{-1}p$. Project a label derivative $a$ to $a-(p\cdot a)w/(p\cdot w)$. The smallest singular value comes from the two-vector screen Gram matrix, and the sign of their oriented area is normalized to positive at launch for each stream. An orientation change brackets rank loss; small singular value alone is not a fold. For a physical connection between screen singularity and focusing of neighboring null rays, see [Harte–Drivas, Phys. Rev. D 85, 124039](https://doi.org/10.1103/PhysRevD.85.124039).

The C++ self-check tests flat transport through the longitudinal reflection, the exact SSP update on a manufactured linear transverse compression field, and a manufactured zero screen rank with orientation reversal. This is not the claim that the two-arm spacetime or all occupied trajectories are regular.

## Exact commands

Run from `.`:

```powershell
wsl.exe -d Ubuntu --exec bash ./research-mission/annular-ricci-verification/screen-build.sh
wsl.exe -d Ubuntu --exec bash ./research-mission/annular-ricci-verification/screen-run.sh
wsl.exe -d Ubuntu --exec bash ./research-mission/annular-ricci-verification/screen-run-amplitudes.sh
wsl.exe -d Ubuntu --exec bash ./research-mission/annular-ricci-verification/screen-run-amplitudes.sh .03
wsl.exe -d Ubuntu --exec bash ./research-mission/annular-ricci-verification/screen-run-cfl.sh
python -B research-mission/annular-ricci-verification/screen-report.py
```

Build log records the underlying canonical GH source SHA-256 `5a8abe2a42218dd0bf73bdb114492b4f72b57d8a90c3372c934e375276db8a6b`, local Zig archive SHA-256 and Zig 0.17.1. Compile flags: `c++ -O2 -DNDEBUG -std=c++17 -pthread -target x86_64-linux-musl`. First build wrapper attempt exited 127 when PowerShell's char replacement rejected an empty replacement; after switching to string-regex replacement the built self-check exposed a manufactured interleaved velocity fixture bug (exit 2). The fixture was corrected to assign matching x and y components to both streams. Successful rebuild reports PASS and exit 0. Both earlier logs were retained.

Every run uses norm 0.00702985840660968, damping 1, CFL .32 (except the labeled .16 retest), target coordinate time 2.86 and four threads. Inputs come from the already measured annular-feedback verification folder and the numerical seed arrays are independent of the new amplitude.

| Case | Seed under annular-feedback-verification | n | dx | ε | δ |
|---|---|---:|---:|---:|---:|
| coarse-weak | coarse-f1/plus.bin | 24 | .168 | .00075 | .01 |
| coarse-moderate | coarse-f1/plus.bin | 24 | .168 | .006 | .01 |
| coarse-moderate-small | coarse-f1/plus.bin | 24 | .168 | .006 | .005 |
| coarse-minus | coarse-f1/minus.bin | 24 | .168 | .006 | .01 |
| fine-moderate | fine-f1/plus.bin | 51 | .084 | .006 | .01 |
| amp.012 | coarse-f1/plus.bin | 24 | .168 | .012 | .01 |
| amp.018 | coarse-f1/plus.bin | 24 | .168 | .018 | .01 |
| amp.03 | coarse-f1/plus.bin | 24 | .168 | .03 | .01 |
| amp.03-cfl.16 | coarse-f1/plus.bin | 24 | .168 | .03 | .01 |

The raw `screen-*.csv` contain coordinate time, label, stream, three coordinates, sampled central density, smallest singular value, area and oriented area at every accepted time snapshot. The matching logs record exact process output and exit. The summary script checks initial occupancy, stream-reflection agreement, finite values and orientation brackets, then writes `screen-summary.json`.

## Observed results

| Case | Exit | Last complete t | Minimum screen singular value | Orientation brackets |
|---|---:|---:|---:|---:|
| coarse-weak | 0 | 2.86 | 0.969036500663 | 0 |
| coarse-moderate | 0 | 2.86 | 0.772012106361 | 0 |
| coarse-moderate-small | 0 | 2.86 | 0.772012105725 | 0 |
| coarse-minus | 0 | 2.86 | 0.772169901306 | 0 |
| fine-moderate | 0 | 2.86 | 0.685157227076 | 0 |
| amp.012 | 0 | 2.86 | 0.578319874568 | 0 |
| amp.018 | 0 | 2.86 | 0.420890619849 | 0 |
| amp.03 | 2 | 0 | 0.999999999999979 | 0 |
| amp.03-cfl.16 | 2 | 0.454392523364486 | 0.970823107485 | 0 |

The corrected-input ε=.03 run stopped before the first nonzero-time snapshot with `positivity baseline failed its outgoing CFL or mass test`. The exception does not distinguish those two numerical conditions and the traced screen does not establish a fold there. A prior ε=.03 wrapper attempt had mistakenly reused the seed variable for a status value; its distinct `wrong seed file` log was retained and is not the numerical result.

The otherwise identical ε=.03 retest with CFL=.16 completed 18 snapshots, then stopped with the same exception. Its least sampled singular value was 0.970823107485, with area 0.967872004921, positive density and no orientation bracket. Halving the step-size target therefore delayed but did not resolve this numerical stop. No CFL .08 run was launched because CFL .16 did not stop at (t=0).

All central sampled densities remained positive in reported snapshots. Reflection across z=0 paired both streams exactly to the stored precision. On coarse ε=.006, the maximum difference along all sampled trajectories at δ=.01 vs .005 was 6.7032e-8 in minimum singular value. The coarse/fine maximum difference across labels at t=2.86 was 0.0868549, far larger than the offset effect. The fine run has 24 labels at 108 complete snapshots; the fine minimum area was 0.662434740892. The ε=.012 and .018 coarse minima moved from axis label 0 to off-axis label 1. Neither this amplitude sweep nor the offset result is a mesh-convergence claim.

Limits: this checks selected occupied labels only, not a continuum of initial labels or all times between steps. A coarse/fine comparison changes the active box as well as dx. Tidal consistency of the solver is a separate gate. Finite differences of advected ray positions are not a parallel-propagated Riemann measurement, an invariant horizon test or evidence for a return path.
