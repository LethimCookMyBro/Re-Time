# CHRONOS-X checkpoint

CHRONOS-X is a theoretical and computational causality workbench. The +13 s preset is a hypothetical time-budget example, not evidence for physical backward time travel.

## Run the simulation
Open a shell in the checkout:
```sh
cd chronos-x
npm ci
npm run dev -- --host 127.0.0.1
```

Start in **Chronology** for the +13 s preset and the equality slider. In **Discovery Center**, select **FKZ finite core: matter obstruction** for the new mathematical result and the separate, forward-only Maxwell benchmark.

## Reproduce this checkpoint's FKZ calculation

From the checkout root, with Python 3 and NumPy:
```sh
python chronos/chronos_next_drive/fkz_finite_core.py --output chronos/results/fkz_finite_core.json
python -m unittest discover -s chronos/chronos_next_drive -p test_fkz_finite_core.py
```

[Derivation and primary sources](chronos/FKZ_FINITE_CORE.md) · [Results](chronos/results/fkz_finite_core.json) · [Research log](research-mission/RESEARCH_LOG.md).

## Reproduce the self-consistent static cavity benchmark

From the checkout root (Python 3 with NumPy):

```sh
python -B chronos/chronos_next_drive/semiclassical_cavity.py --output chronos/chronos_next_drive/semiclassical_cavity_results.json
python -B -m unittest discover -s chronos/chronos_next_drive -p test_semiclassical_cavity.py
```

[Model, derivation and limits](chronos/chronos_next_drive/SEMICLASSICAL_CAVITY.md) |
[Computed results](chronos/chronos_next_drive/semiclassical_cavity_results.json) |
[Source manifest](PAPER/semiclassical-cavity/MANIFEST.json).

This is a static forward-propagation benchmark in a reduced model with ideal mirrors. It does not demonstrate travel or signaling into the past.

## Reproduce the chronology-gate benchmarks

From the checkout root, with Python 3 and NumPy:

```sh
python -B research-mission/helical-vacuum-verification/run.py
python -B -m unittest discover -s chronos/chronos_next_drive -p test_helical_vacuum.py
```

- [Helical quotient](chronos/chronos_next_drive/HELICAL_VACUUM.md) and [numerical results](research-mission/helical-vacuum-verification/helical_results.json): tuned mean stress on the spacelike family does not restore a locally Hadamard state on the exact null quotient.
- [Untrapped annular collar](chronos/chronos_next_drive/ANNULAR_SPHERE.md) and [classical causal gate](research-mission/annular-sphere-verification/CLASSICAL_CAUSAL_GATE.md): a local collar is not a constructed earlier return. The no-go result is conditional on its stated hypotheses.
- [Same-state junction analysis](research-mission/fgm-state-junction-verification/STATE_FIT.md) and [anomaly audit](research-mission/fgm-state-junction-verification/ANOMALY_AUDIT.md) are in-progress analytical notes, not a coupled semiclassical solver or a physical time-travel result.

Public copies of verification notes use repository-relative paths where appropriate. Full local run logs, native binaries, large work arrays, and rollback workspaces are not part of this checkpoint.

## Reproduce the state-junction and MMP pump checkpoint

The [same-state Bondi junction](chronos/chronos_next_drive/FGM_STATE_JUNCTION.md)
is a classical comparator and a conditional semiclassical consistency test, not
a coupled semiclassical evolution. The MMP series separates
[passive mixing](chronos/chronos_next_drive/MMP_PASSIVE_MIXER.md),
[a coherent Maxwell drive](chronos/chronos_next_drive/MMP_ACTIVE_PORT.md), and
[a reduced squeezed scalar pump](chronos/chronos_next_drive/MMP_SQUEEZED_PUMP.md).
The reduced pump has a negative two-field mean in a finite window, but its
occupation is too low for the modeled classical actuator to be controlled.
Neither a four-dimensional backreaction nor an earlier bit is demonstrated.

From the checkout root (Python 3.11+ and NumPy; POSIX shell):

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_mmp_*.py'
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/mmp-squeezed-pump-verification/run.py
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/mmp-squeezed-pump-verification/linear_oracle.py
```

The pump runner regenerates [the checked-in data](research-mission/mmp-squeezed-pump-verification/pump-results.json).
[Original run notes and results](research-mission/mmp-squeezed-pump-verification/VERIFICATION.txt) |
[Primary-source metadata](PAPER/mmp-squeezed-pump/MANIFEST.json).

## Reproduce the smooth flyby and causal-source checkpoint

The [smooth flyby](chronos/chronos_next_drive/SMOOTH_FLYBY.md) returns a free
null ray to the same station 0.0406185082 R/c before emission **in an imposed
metric**. Its exotic source and Hadamard-state obstruction are distinct from
the ray calculation. No physical source or independently selectable past
bit is demonstrated.

This checkpoint also includes the
[quantized pump](chronos/chronos_next_drive/MMP_QUANTUM_PUMP.md),
[fixed-clock response](chronos/chronos_next_drive/FGM_CLOCK_RESPONSE.md),
and [finite angular collar](chronos/chronos_next_drive/FGM_ANGULAR_COLLAR.md).
These are progressively stricter locality and matching controls, not a
coupled semiclassical time machine.

From the checkout root (Python 3.11+ and NumPy; POSIX shell):

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_smooth_flyby.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/smooth_flyby.py --output research-mission/smooth-flyby-verification/results.json
```

[Flyby results](research-mission/smooth-flyby-verification/results.json) |
[Run notes](research-mission/smooth-flyby-verification/VERIFICATION.txt) |
[Primary-source metadata](PAPER/smooth-flyby/MANIFEST.json).

## Reproduce the modified-gravity and Galileon checkpoint

- [EsGB throat](chronos/chronos_next_drive/ESGB_THROAT.md): the specified static no-potential branch fails the odd-mode stability gate.
- [GLPV vacuum](chronos/chronos_next_drive/GLPV_VACUUM.md): the fixed quadratic tail and the direction-dependent canonical vacuum limit are separate checks.
- [Massive Galileon](chronos/chronos_next_drive/GALILEON_MASS.md): on the eternal ring with nonzero mass and mixing, growing periodic modes occur exactly above the loop threshold in the unregulated model. An advanced first-conversion term is not a retarded signal computed from common initial data.

From the repository root (Python 3.11+ and NumPy; POSIX shell):

```sh
OPENBLAS_NUM_THREADS=1 python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_galileon_mass.py'
OPENBLAS_NUM_THREADS=1 python -B chronos/chronos_next_drive/galileon_mass.py --output /tmp/galileon-results.json
OPENBLAS_NUM_THREADS=1 PYTHONPATH=chronos/chronos_next_drive python -B research-mission/galileon-mass-verification/source_oracle.py
```

[EsGB results](research-mission/esgb-throat-verification/results.json) |
[GLPV results](research-mission/glpv-vacuum-verification/results.json) |
[Galileon results](research-mission/galileon-mass-verification/results.json) |
[EsGB sources](PAPER/esgb-throat/MANIFEST.json) |
[GLPV and Galileon sources](PAPER/glpv-vacuum/MANIFEST.json).

## Reproduce the retarded-response and Dirac source checkpoint

| Benchmark | What the calculation establishes | Results |
| --- | --- | --- |
| [Driven Galileon ramp](chronos/chronos_next_drive/GALILEON_RAMP_DOMAIN.md) | Earlier geometric returns lie beyond the domain of dependence of the shared preparation. | [JSON](research-mission/galileon-ramp-domain-verification/results.json) |
| [Finite Galileon pulse](chronos/chronos_next_drive/GALILEON_PULSE.md) | The retarded winding is delayed; the apparent numerical prefront vanishes under refinement and appears in an exactly excluded control. | [JSON](research-mission/galileon-pulse-verification/results.json) |
| [Finite-clock Lugano process](chronos/chronos_next_drive/PROCESS_CLOCK.md) | Fixed-point consistency does not enforce a physical dynamics. Future conditioning differs from an independently sealed early record. | [JSON](research-mission/process-clock-verification/results.json) |
| [Neutral Dirac loading](chronos/chronos_next_drive/DIRAC_LOADING.md) | The positive-frequency test reproduces negative ANEC on a prescribed metric, but does not supply the required local stress. | [JSON](research-mission/dirac-loading-verification/results.json) |
| [Dirac winding](chronos/chronos_next_drive/DIRAC_WINDING.md) | Relative winding stress on a compact product does not solve the one-species Einstein-Maxwell support test merely by tuning the phase. | [JSON](research-mission/dirac-winding-verification/results.json) |

Run from the repository root with Python 3.11+ and NumPy (POSIX shell):

    export OPENBLAS_NUM_THREADS=1
    for module in galileon_ramp_domain galileon_pulse process_clock dirac_loading dirac_winding; do
      python -B -m unittest discover -s chronos/chronos_next_drive -p "test_$module.py" || exit
      python -B "chronos/chronos_next_drive/$module.py" --output "/tmp/chronos-$module.json" || exit
    done

Complete-suite replay also needs the ignored fixture described in the [Maeda replication instructions](chronos/maeda_replication/README.md). Paper metadata and download links are in the [ramp](PAPER/galileon-ramp-domain/MANIFEST.json), [pulse](PAPER/galileon-pulse/MANIFEST.json), [process clock](PAPER/process-clock/MANIFEST.json), [Dirac loading](PAPER/dirac-loading/MANIFEST.json), and [Dirac winding](PAPER/dirac-winding/MANIFEST.json) manifests. These are analytical and numerical benchmarks, not physical demonstrations of backward signaling.

## Reproduce the MMP and compensated shell-loop checkpoint

| Benchmark | Result and limit |
| --- | --- |
| [Massive magnetic return](chronos/chronos_next_drive/MMP_MASSIVE_RETURN.md) | High transmission does not imply appreciable winding stress. |
| [Neutral readout](chronos/chronos_next_drive/MMP_NEUTRAL_READOUT.md) | Stationary first-return coding is a forward control, not a driven clock offset. |
| [Axial ambient audit](chronos/chronos_next_drive/MMP_AXIAL_AMBIENT.md) | The isolated leading operator is nonnegative; the full co-rotating matching is not solved. |
| [Orbital clock budget and shell cycle](chronos/chronos_next_drive/MMP_CLOCK_BUDGET.md) | The modeled shell cycle gives a calibrated one-way phase but no persistent same-clock echo offset. |
| [Compensated shell loop](chronos/chronos_next_drive/COMPENSATED_SHELL_LOOP.md) | A preassigned thin-shell geometry has an earlier null return on the same outside clock, but requires negative stress and fails the tested barotropic radial stability gate. |

From the repository root, with Python and NumPy:

```sh
python -B -m unittest discover -s chronos/chronos_next_drive -p test_compensated_shell_loop.py
python -B chronos/chronos_next_drive/compensated_shell_loop.py --output compensated-loop-replay.json
```

[Shell-loop reference results](research-mission/compensated-shell-loop-verification/results.json) |
[Verification notes](research-mission/compensated-shell-loop-verification/VERIFICATION.txt) |
[Primary-source metadata](PAPER/compensated-shell-loop/MANIFEST.json) |
[Full research log](research-mission/RESEARCH_LOG.md).

This is a classical calculation with exotic supports, not experimental backward signaling.

## Vacuum-source checkpoint

Three source tests follow the [compensated shell loop](chronos/chronos_next_drive/COMPENSATED_SHELL_LOOP.md):
[finite-width compensation](chronos/chronos_next_drive/COMPENSATED_SMOOTH_SOURCE.md),
[optical Ellis tails](chronos/chronos_next_drive/OPTICAL_ELLIS_SOURCE.md), and the
[open-neck vacuum](chronos/chronos_next_drive/OPEN_NECK_VACUUM.md).
At L=4a and d=a the computed center null stress is negative for a minimally coupled scalar
and positive for a conformally coupled scalar on the fixed ultrastatic neck.
This is not a self-consistent spacetime or evidence of a signal returning before emission.

With Python and NumPy, from the repository root:

    python -B -m unittest discover -s chronos/chronos_next_drive -p test_open_neck_vacuum.py
    python -B chronos/chronos_next_drive/open_neck_vacuum.py --output replay.json

[Reference output](research-mission/open-neck-vacuum-verification/results.json) ·
[Flat and RN controls](research-mission/open-neck-vacuum-verification/rn-results.json) ·
[Sources](research-mission/open-neck-vacuum-verification/PRIMARY_SOURCES.md) ·
[Next experiment and physical gates](research-mission/NEXT_EXPERIMENT.md).

## RN checkpoint: curved core, moving overlap and reference diagnostics

The [curved-core calculation](chronos/chronos_next_drive/CURVED_CORE_VACUUM.md) and
[moving matching-region tests](chronos/chronos_next_drive/MOVING_RN_OVERLAP.md) are complete
for the prescribed geometries. They do not establish a self-consistent traversable throat.

The [dressed Reissner–Nordström reference notes](research-mission/dressed-rn-reference-verification/PRIMARY_SOURCES.md)
and accompanying scripts are a **work-in-progress checkpoint**, not a completed solver.
The [conformal trace check](research-mission/dressed-rn-reference-verification/conformal-results.json) tests
one prescribed metric family; the [exterior state difference](research-mission/dressed-rn-reference-verification/exterior-results.json)
is restricted to a common Reissner–Nordström patch. No earlier signal arrival was observed.

From the repository root, using Python and NumPy:

    python -B -m unittest discover -s chronos/chronos_next_drive -p test_curved_core_vacuum.py
    python -B -m unittest discover -s chronos/chronos_next_drive -p test_moving_rn_overlap.py
    python -B research-mission/dressed-rn-reference-verification/conformal_gate.py

To rerun the optional vector-figure extraction, install PyMuPDF and NumPy. Place the
three original figure PDFs named in figure_oracle.py from the [authors' versioned source](https://arxiv.org/src/2409.04528v2)
alongside the script, and place the [1995 arXiv PDF](https://arxiv.org/pdf/gr-qc/9504019) there as
`Anderson_Hiscock_Loranz_1995.pdf`. The extracted [figure data](research-mission/dressed-rn-reference-verification/figure-results.json)
record the input hashes. The optional Ward identity calculation uses SymPy; these diagnostics are not physical experiments.

## Scalar source and magnetic-return checkpoint

- [Dressed RN reference](chronos/chronos_next_drive/DRESSED_RN_REFERENCE.md) and [trace shoot](research-mission/optical-rn-gate-verification/TRACE_SHOOT.md): a trace-matched trial does not establish convergence of both Einstein equations.
- [Scalar throat source](chronos/chronos_next_drive/THROAT_SOURCE.md): the sampled neutral-scalar ground states miss the opening requirement on the prescribed backgrounds. [Sweep data](research-mission/throat-source-verification/results.json).
- [Spinful magnetic return](chronos/chronos_next_drive/MAGNETIC_RETURN.md): the central channel has near-unit modeled transmission, but the outer real channels are not all converged. The [passive NEC bound](research-mission/magnetic-return-verification/ANALYTIC.md) applies to the stated fixed chiral geometry. These are not a self-consistent clock drive or an observation of earlier receipt.

Run from the repository root using Python 3.11+, NumPy, and SciPy for the numerical return. Optional independent solvers and package versions are documented with each result.

    python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_magnetic_return.py'
    python -B research-mission/magnetic-return-verification/clock_gate.py

[Exterior data](research-mission/magnetic-return-verification/exterior-results.json) |
[Source manifest](PAPER/magnetic-return/MANIFEST.json) |
[Next gate](research-mission/NEXT_EXPERIMENT.md).

## Finite RN–BR ports and charged recoil checkpoint

- [Finite magnetic RN–BR ports and driven-clock controls](chronos/chronos_next_drive/RN_DIRAC_PORT.md): adding the collars made little difference to the sampled real-mode returns at fixed discretization, while fringe cutoff sensitivity remains. The sourced RN–Vaidya annulus tests flux conservation and clock normalization, not a wormhole crossing.
- [Charged recoil collar](chronos/chronos_next_drive/RECOIL_DRIVE.md): the corrected Maxwell field is locally source-free, and the finite positive-dust strokes separate two outcomes under the stipulated near-extremal mass budget. The compact boost estimate compares auxiliary clocks, not a same-clock round trip through a driven wormhole.

Replay from the repository root. Numerical inputs are pinned in the commands; the full suite additionally uses the Maeda fixture described below.

    python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_rn_dirac_port.py'
    python -B -m unittest discover -s chronos/chronos_next_drive -p 'test_recoil_drive.py'
    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/rn-port-verification/verify_model.py vaidya --output vaidya-replay.json
    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/rn-port-verification/verify_model.py exterior --output exterior-replay.json
    uv run --no-project --with sympy==1.13.3 --python 3.11 python -B research-mission/recoil-drive-verification/derive_bv.py
    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/recoil-drive-verification/verify_drive.py --output recoil-replay.json

[Port data](research-mission/rn-port-verification/exterior-results.json) ·
[Recoil data](research-mission/recoil-drive-verification/drive-results.json) ·
[Port references](PAPER/rn-port/MANIFEST.json) ·
[Recoil references](PAPER/recoil-drive/MANIFEST.json) ·
[Next experiment](research-mission/NEXT_EXPERIMENT.md).

Neither study establishes self-consistent two-mouth backreaction or backward signaling.

## Retarded dipole, balanced current, and Krasnikov wall checkpoint

- [Retarded magnetic dipole and matter matching](chronos/chronos_next_drive/DIPOLE_JUNCTION.md): the tested dust-loaded cut cannot match electrovac without a surface source. The separate positive-dust control shortens a forward echo. [Verification](research-mission/dipole-junction-verification/VERIFICATION.txt).
- [Balanced current on one extremal RN arm](chronos/chronos_next_drive/CURRENT_DRIVE.md): the model includes the current's mechanical reaction and checks the retarded response at two cut depths. The supported synchronized control still gives a forward echo. [Current data](research-mission/current-drive-verification/current-results.json).
- [Finite Krasnikov pair](chronos/chronos_next_drive/KRASNIKOV_WALL.md): the modeled same-clock interval of -5.5 in the prescribed formed geometry requires negative wall energy. [Wall data](research-mission/current-drive-verification/krasnikov-results.json). No physical formation or earlier signal was demonstrated.

Run from the repository root with Python 3.11. The full tests use NumPy and the external Maeda fixture. To replay the numerical data, prefix each script and its arguments with:

    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B

- [Dipole pulse](research-mission/dipole-junction-verification/verify_pulse.py): pass --output pulse.json.
- [Matter gate](research-mission/dipole-junction-verification/matter_gate.py): pass --pulse pulse.json --output matter.json.
- [Current gate](research-mission/current-drive-verification/verify_current.py) and [wall gate](research-mission/current-drive-verification/krasnikov_gate.py): pass --output with a separate JSON path for each.
- Symbolic checks: use uv with --with sympy==1.13.3 instead, and run [dipole](research-mission/dipole-junction-verification/symbolic.py) or [current/wall](research-mission/current-drive-verification/symbolic.py) without arguments.

[Dipole references](PAPER/dipole-junction/MANIFEST.json) · [Current/wall references](PAPER/current-drive/MANIFEST.json) · [Next experiment](research-mission/NEXT_EXPERIMENT.md).

## Krasnikov QEI and pp null-momentum checkpoint

- [Krasnikov wall source audit](chronos/chronos_next_drive/KRASNIKOV_QEI.md): the trace equation rules out the stated trace-free source class; the pre-onset QEI gives a conditional scaling constraint, not a computed numerical cutoff. The pp comparator has a noncompact vacuum stress tail. [Data](research-mission/krasnikov-qei-verification/results.json) · [Verification](research-mission/krasnikov-qei-verification/VERIFICATION.txt).
- [Incoming pp null momentum](chronos/chronos_next_drive/PP_NULL_MOMENTUM.md): finite nonvacuum in-Fock packets can produce negative local stress but have positive total null momentum. They cannot satisfy the exact pp source constraint with separately NEC ordinary matter under the tested assumptions. The separate exact Maxwell example retains optical memory, not an earlier signal. [Data](research-mission/pp-null-momentum-verification/results.json) · [Verification](research-mission/pp-null-momentum-verification/VERIFICATION.txt).

From the repository root, replay the numerical results using Python 3.11 (use a separate output file for each run):

    uv run --no-project --with sympy==1.13.3 --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/krasnikov-qei-verification/verify_wall.py --output wall-replay.json
    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/pp-null-momentum-verification/verify_packet.py --output packet-replay.json

For the symbolic checks, use uv with only sympy==1.13.3 and run [wall](research-mission/krasnikov-qei-verification/symbolic.py) or [pp](research-mission/pp-null-momentum-verification/symbolic.py). See the [wall references](PAPER/krasnikov-qei/MANIFEST.json), [pp references](PAPER/pp-null-momentum/MANIFEST.json), and [next experiment](research-mission/NEXT_EXPERIMENT.md).

## Finite-aperture source and closed scalar pump checkpoint

- [Finite-aperture retarded source](chronos/chronos_next_drive/FINITE_APERTURE_SOURCE.md): the explicitly conserved source changes the sign of the on/off echo contrast in the tested range; the proper-time return still occurs after emission. [Data](research-mission/finite-aperture-source-verification/results.json) · [Verification](research-mission/finite-aperture-source-verification/VERIFICATION.txt).
- [Closed scalar pump](chronos/chronos_next_drive/CLOSED_SCALAR_PUMP.md): the order-g conformal response does not tilt metric light cones in the stated linearized model. The Gaussian pair-production energy matches the independent retarded pump-loss calculation. Neither is a demonstration of backward transmission. [Data](research-mission/closed-scalar-pump-verification/results.json) · [Verification](research-mission/closed-scalar-pump-verification/VERIFICATION.txt).

Replay the numerical results from the repository root with Python 3.11; supply separate output paths:

    uv run --no-project --with numpy==2.2.6 --python 3.11 python -B research-mission/finite-aperture-source-verification/verify_source.py --output aperture-replay.json
    uv run --no-project --with scipy==1.15.3 --with numpy==2.2.6 --python 3.11 python -B research-mission/closed-scalar-pump-verification/verify_pump.py --output pump-replay.json

Use uv with sympy==1.13.3 for the [aperture symbolic audit](research-mission/finite-aperture-source-verification/symbolic.py) and the [pump symbolic audit](research-mission/closed-scalar-pump-verification/symbolic.py). See the [aperture references](PAPER/finite-aperture-source/MANIFEST.json), [pump references](PAPER/closed-scalar-pump/MANIFEST.json), and [next experiment](research-mission/NEXT_EXPERIMENT.md).

## Compact-horizon, ribbon, and Kerr research checkpoint

Twelve verified computational studies, including unsuccessful physical-route checks. The results do not demonstrate transmission to an earlier time.

- [Late Scalar Stress](chronos/chronos_next_drive/LATE_SCALAR_STRESS.md) · [Compact Horizon Station](chronos/chronos_next_drive/COMPACT_HORIZON_STATION.md) · [Results](research-mission/late-scalar-stress-verification/results.json) · [Verification](research-mission/late-scalar-stress-verification/VERIFICATION.txt) · [References](PAPER/late-scalar-stress/MANIFEST.json)
- [Slit Source](chronos/chronos_next_drive/SLIT_SOURCE.md) · [Results](research-mission/slit-source-verification/results.json) · [Verification](research-mission/slit-source-verification/VERIFICATION.txt) · [References](PAPER/slit-source/MANIFEST.json)
- [Finite Gott](chronos/chronos_next_drive/FINITE_GOTT.md) · [Results](research-mission/finite-gott-verification/results.json) · [Verification](research-mission/finite-gott-verification/VERIFICATION.txt) · [References](PAPER/finite-gott/MANIFEST.json)
- [Cross Ribbon](chronos/chronos_next_drive/CROSS_RIBBON.md) · [Results](research-mission/cross-ribbon-verification/results.json) · [Verification](research-mission/cross-ribbon-verification/VERIFICATION.txt)
- [Af Ribbon](chronos/chronos_next_drive/AF_RIBBON.md) · [Results](research-mission/af-ribbon-verification/results.json) · [Verification](research-mission/af-ribbon-verification/VERIFICATION.txt) · [References](PAPER/af-ribbon/MANIFEST.json)
- [Kerr Packet Gate](chronos/chronos_next_drive/KERR_PACKET_GATE.md) · [Results](research-mission/kerr-packet-verification/results.json) · [Verification](research-mission/kerr-packet-verification/VERIFICATION.txt) · [References](PAPER/kerr-packet/MANIFEST.json)
- [Finite V Retarded Gate](chronos/chronos_next_drive/FINITE_V_RETARDED_GATE.md) · [Results](research-mission/finite-v-collapse-verification/results.json) · [Verification](research-mission/finite-v-collapse-verification/VERIFICATION.txt) · [References](PAPER/finite-v-collapse/MANIFEST.json)
- [Incoming Kerr Corner](chronos/chronos_next_drive/INCOMING_KERR_CORNER.md) · [Results](research-mission/incoming-kerr-verification/results.json) · [Verification](research-mission/incoming-kerr-verification/VERIFICATION.txt) · [References](PAPER/incoming-kerr/MANIFEST.json)
- [Inner Vertex Cap](chronos/chronos_next_drive/INNER_VERTEX_CAP.md) · [Results](research-mission/inner-cap-verification/results.json) · [Verification](research-mission/inner-cap-verification/VERIFICATION.txt) · [References](PAPER/inner-cap/MANIFEST.json)
- [Kerr Shoulder](chronos/chronos_next_drive/KERR_SHOULDER.md) · [Results](research-mission/kerr-shoulder-verification/results.json) · [Verification](research-mission/kerr-shoulder-verification/VERIFICATION.txt) · [References](PAPER/kerr-shoulder/MANIFEST.json)
- [Kerr Null Shoot](chronos/chronos_next_drive/KERR_NULL_SHOOT.md) · [Results](research-mission/kerr-null-shoot-verification/results.json) · [Verification](research-mission/kerr-null-shoot-verification/VERIFICATION.txt) · [References](PAPER/kerr-null-shoot/MANIFEST.json)
- [Kerr Distributed Gate](chronos/chronos_next_drive/KERR_DISTRIBUTED_GATE.md) · [Results](research-mission/kerr-distributed-verification/results.json) · [Verification](research-mission/kerr-distributed-verification/VERIFICATION.txt) · [References](PAPER/kerr-distributed/MANIFEST.json)

The latest [Kerr replay](research-mission/kerr-distributed-verification/replay.py) runs with Python 3.11 and NumPy 2.4.6 from the repository root:

    python -X utf8 -B research-mission/kerr-distributed-verification/replay.py --output kerr-replay.json

The cross-ribbon unit tests do not need a native binary. For a numerical replay on Linux, build the included C++17 source (the originating verification used Zig 0.17.1 for x86_64 Linux/musl), for example:

    zig c++ -O3 -DNDEBUG -std=c++17 -pthread -target x86_64-linux-musl chronos/chronos_next_drive/cross_ribbon.cpp -o cross-ribbon-linux
    python -B research-mission/cross-ribbon-verification/replay.py --binary cross-ribbon-linux --runs cross-ribbon-runs --output cross-ribbon-replay.json

See the [next experiment](research-mission/NEXT_EXPERIMENT.md) and [research log](research-mission/RESEARCH_LOG.md).

## Kerr and Cauchy-boundary research checkpoint

Three verified computational studies: a fixed-congruence Kerr-Schild energy-condition bound, the outward front of Kerr-subset data, and a same-clock Vaidya comparison across an exposed Cauchy boundary. The negative interval in the comparison uses imposed gluing; it is not a demonstrated physical signal to the past.

- [Kerr Schild Core](chronos/chronos_next_drive/KERR_SCHILD_CORE.md) · [Results](research-mission/kerr-schild-core-verification/results.json) · [Verification](research-mission/kerr-schild-core-verification/VERIFICATION.txt) · [References](PAPER/kerr-schild-core/MANIFEST.json)
- [Li Yu Causal Front](chronos/chronos_next_drive/LI_YU_CAUSAL_FRONT.md) · [Results](research-mission/li-yu-causal-front-verification/results.json) · [Verification](research-mission/li-yu-causal-front-verification/VERIFICATION.txt) · [References](PAPER/li-yu-causal-front/MANIFEST.json)
- [Visible Cauchy Gate](chronos/chronos_next_drive/VISIBLE_CAUCHY_GATE.md) · [Results](research-mission/visible-cauchy-gate-verification/results.json) · [Verification](research-mission/visible-cauchy-gate-verification/VERIFICATION.txt) · [References](PAPER/visible-cauchy-gate/MANIFEST.json)

Run the replays from the repository root (Python 3.11 and NumPy 2.4.6 for the Kerr studies):

    python -X utf8 -B research-mission/kerr-schild-core-verification/replay.py --output kerr-schild-replay.json
    python -X utf8 -B research-mission/li-yu-causal-front-verification/replay.py --output li-yu-replay.json
    python -X utf8 -B research-mission/visible-cauchy-gate-verification/replay.py --output visible-cauchy-replay.json

See the [next experiment](research-mission/NEXT_EXPERIMENT.md) and [research log](research-mission/RESEARCH_LOG.md).

## December 3 research closeout

[Accumulated results, unresolved constraints, and paused work](research-mission/RESEARCH_CLOSEOUT_2026-12-03.md).

- [Ori Hybrid Gate](chronos/chronos_next_drive/ORI_HYBRID_GATE.md) · [Results](research-mission/ori-hybrid-junction-verification/results.json) · [Verification](research-mission/ori-hybrid-junction-verification/VERIFICATION.txt) · [References](PAPER/ori-hybrid-junction/MANIFEST.json)

Replay the literal Ori-hybrid seam and reference-core check (the script uses Python's standard library):

    python -X utf8 -B research-mission/ori-hybrid-junction-verification/replay.py --output ori-hybrid-replay.json

The primary-source audit tests a specific preprint and a restricted repair. It does not demonstrate physical transmission to the past.

## Public checkpoint scope

This snapshot contains original project source, documentation, and generated research results. It does not redistribute third-party PDFs or the external Maeda and PTB archives. The preset and dashboard use the included readouts. For offline PDFs and the full `npm test` / `data:check`, place originals in `PAPER/` using the download URLs, exact names and hashes in the [PDF manifest](PAPER/CHRONOS_PDF_MANIFEST.md), then run `npm run data:sync` from `chronos-x`. Offline PDF links require this step; publisher links do not. Obtain the external archives using the linked [Maeda](chronos/maeda_replication/README.md) and [PTB](chronos/real_clock_evidence/README.md) instructions for their replay tests. The full scratch rollback snapshots remain in the original local workspace.
