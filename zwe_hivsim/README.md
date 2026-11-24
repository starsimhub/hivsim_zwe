# Zimbabwe HIVsim model

The EMOD-HIV MIHPSA Zimbabwe model ported to HIVsim. The design and the source of every input are in
the [project README](../README.md#model-design-and-data-provenance).

## Run

Use the `hivsim-v4` conda env, from this folder (not from the `IDM/` root, where the `starsim/` and
`stisim/` checkouts shadow the installed packages):

```bash
python make_data.py         # Rebuild data/ and data/targets/ from data/raw/ and ../context (seconds)
python calibrate.py         # optuna, 300 trials x 2 seeds, 20,000 agents -> params/calibrated.json (~45 min)
python run_baseline.py      # baseline and baseline_2025, 10 seeds, 30,000 agents, 1980-2035 -> results/ (~3 min)
python dashboards.py        # PDFs -> figures/
```

`run_baseline.py --quick` and `dashboards.py --quick` (2 seeds, 3,000 agents; `results/quick/`,
`figures/quick/`) check the pipeline in about 20 seconds. `calibrate.py --dry-run` runs 2 trials at
2,000 agents and writes nothing to `params/`.

Until `params/calibrated.json` exists, every run uses the starting values in `model.PARS` and the
dashboards are stamped UNCALIBRATED.

```python
from model import make_sim
sim = make_sim(scenario='baseline_2025', seed=1)   # or 'baseline'
sim.run()
```

## Files

| File | Contents |
|---|---|
| `model.py` | `make_sim()`; parameters (`PARS`) with their EMOD sources, calibration bounds (`BOUNDS`); network and HIV set-up |
| `interventions.py` | Testing, ART, viral suppression, PMTCT, VMMC, PrEP; the scenarios (`SCENARIOS`) |
| `analyzers.py` | Counts by sex and 5-year age: population, infections, the cascade, circumcision |
| `targets.py` | Model outputs matching each target; the calibration loss |
| `calibrate.py` | optuna calibration |
| `run_baseline.py` | Runs both scenarios for the dashboards |
| `dashboards.py` | The PDFs |
| `make_data.py` | Builds every input and target file |
| `data/raw/` | Downloaded and transcribed sources ([README](data/raw/README.md)) |
