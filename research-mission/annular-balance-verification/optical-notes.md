# Split the coupled annulus positivity stop

The production diagnostic now reports outgoing CFL and negative low-order mass **separately**. It changes no accepted arithmetic, condition, input, CSV format, or fallback. For each rejection it reports the SSP stage, step/stage times, global CFL margin, counts by reason, and the first failing cell and stream in deterministic spatial order. The node reported for one reason is not necessarily the global-extremum node.

At fixed $n=24$, $h=.168$, $T=2.86$, and $\varepsilon=.03$, and with the same plus member of the positive paired seeds, the CFL input is the only changed input. The solver uses $\Delta t=T/\lceil T/(h\,\mathrm{CFL})\rceil$, so the tabulated input is not the exact effective ratio.

| CFL input | Last complete $t$ | Exact diagnosis |
|---:|---:|---|
| .32 | 0 | SSP2 at $t_s=.052962963$: four outgoing CFL failures, global margin −.088477698, zero mass failures. First reported cell `(20,20,2)` has zero stage mass, base, and flux. |
| .16 | .4543925233644859 | SSP2 at $t_s=.48112149532710274$: four outgoing CFL failures and one low-order mass failure. At `(21,21,1)`, stream 1, outgoing speed 15.618431608 and margin −1.484908456; $M_\mathrm{base}=2.39387\times10^{-38}$, net outward flux $3.71769\times10^{-38}$, and $M_\mathrm{low}=-1.32382\times10^{-38}$. |
| .08 | .4699530516431925 | Different guard: `non-Lorentzian or invalid optical state`; solver exit 2. Minimum reported CFL margin after the last accepted step is **+.525952510421**. |

Both reported outer nodes have **exactly zero input background density coefficient**. The .16 mass failure occurs in the tiny numerical tail, where an actual CFL failure is recorded in the same stream and the outgoing low-order flux exceeds its mass budget. It is not a negative *physical* incoming density. The .08 guard label aggregates metric inversion, coordinate-slice, eikonal and density checks—it does not identify which of those tests failed. The unchanged separate screen harness observed 24 occupied labels over 36 snapshots at .08, with minimum singular value **.96531602356**, positive sampled density and no orientation reversal. No sampled fold precedes that stop; this is not a global or continuum no-caustic statement.

## Replay

Run from `.`:

```powershell
wsl -d Ubuntu --exec bash research-mission/annular-balance-verification/optical-build.sh
wsl -d Ubuntu --exec bash research-mission/annular-balance-verification/optical-run.sh
wsl -d Ubuntu --exec bash research-mission/annular-balance-verification/optical-run.sh .08
wsl -d Ubuntu --exec bash research-mission/annular-balance-verification/optical-screen.sh
python -B research-mission/annular-balance-verification/optical-report.py
```

The build tests manufactured CFL-only, mass-only, concurrent, and zero controls. With the archived Ricci binary as the previous implementation, flat and both weak seed variants (`epsilon=.00075`) complete all 54 accepted steps, with **byte-identical complete trajectories**; the stopped .32/.16 prefixes are also byte-identical. The wrappers exit 0 after verifying/capturing the expected stops without suppressing the **solver's exit 2** in each matching log. The independent report reopens all logs and trajectories and checks the measured mass budget. Exact solver arguments, outputs, and exit codes are archived in `optical-*.log`; the structured result is `optical-summary.json`.

This diagnostic does not license removing the CFL guard, clipping the negative tail or asserting a physical high-amplitude continuation. At .08 a separate guard fails before strong-field qualification. This run does not establish an exterior return path or any earlier signal.
