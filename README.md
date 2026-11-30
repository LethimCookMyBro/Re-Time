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

## Public checkpoint scope

This snapshot contains original project source, documentation, and generated research results. It does not redistribute third-party PDFs or the external Maeda and PTB archives. The preset and dashboard use the included readouts. For offline PDFs and the full `npm test` / `data:check`, place originals in `PAPER/` using the download URLs, exact names and hashes in the [PDF manifest](PAPER/CHRONOS_PDF_MANIFEST.md), then run `npm run data:sync` from `chronos-x`. Offline PDF links require this step; publisher links do not. Obtain the external archives using the linked [Maeda](chronos/maeda_replication/README.md) and [PTB](chronos/real_clock_evidence/README.md) instructions for their replay tests. The full scratch rollback snapshots remain in the original local workspace.
