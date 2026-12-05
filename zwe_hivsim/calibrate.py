"""Calibrate the Zimbabwe model's transmission, network and testing parameters with optuna.

Fits the parameters in model.BOUNDS to the targets in targets.py (DHS 2005-06,
2010-11 and 2015 and ZIMPHIA 2015-16 prevalence by age and sex; ZIMPHIA
2015-16 incidence; adults on ART by sex 2004-2017; population by age and sex
in 2010; at least 1.36M HIV tests in 2024), with ZIMPHIA 2020 held out.
The number on ART is an output of the care cascade, as in EMOD; the
programme inputs (VMMC, PrEP, the cascade's fixed parameters) are fixed.
Targets end in 2024, before any scenario differs, so baseline and
baseline_2025 share the calibrated values.

Search: optuna TPE (multivariate), BATCH trials at a time in parallel, each on
SEEDS seeds (scored on the seed-mean of each output), the starting values in
model.PARS enqueued as the first trial. The best TOP trials are then re-run on
FINAL_SEEDS fresh seeds and the best of those is written to
params/calibrated.json. Every trial is saved to results/calibration/.

Run with the hivsim-v4 env, from this folder (about 40 minutes with the
defaults on a 10-core laptop):
    python calibrate.py                  # 300 trials, 20,000 agents
    python calibrate.py --trials 500 --agents 30000
    python calibrate.py --dry-run        # 2 trials, 2,000 agents: checks the pipeline only
"""

import argparse
import os
import time
from pathlib import Path

import numpy as np
import optuna
import pandas as pd
import sciris as sc

import model
import targets as tg

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results' / 'calibration'
STOP = 2025  # Through 2024: the last fitted target is the 2024 HIV-test floor
NAMES = list(model.BOUNDS)


def run_point(pid, x, seed, n_agents):
    sim = model.make_sim(pars=x, seed=seed, n_agents=n_agents, stop=STOP)
    sim.run()
    return pid, seed, tg.compare(sim.to_df(resample='year', use_years=True, sep='.'))


def evaluate(points, seeds, n_agents, ncpus):
    """points: [(pid, pars)]. Returns a DataFrame of score() rows, one per pid, from seed-mean outputs."""
    args = [(pid, x, s, n_agents) for pid, x in points for s in seeds]
    res = sc.parallelize(run_point, iterarg=args, ncpus=ncpus) if ncpus > 1 else [run_point(*a) for a in args]
    by_pid = {}
    for pid, _, table in res:
        by_pid.setdefault(pid, []).append(table)
    return pd.DataFrame([dict(pid=pid, **tg.score(tg.mean_table(tabs))) for pid, tabs in by_pid.items()])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--trials', type=int, default=300)
    ap.add_argument('--agents', type=int, default=20_000)
    ap.add_argument('--seeds', type=int, default=2, help='seeds per trial in the search')
    ap.add_argument('--top', type=int, default=10, help='trials re-run on fresh seeds')
    ap.add_argument('--final-seeds', type=int, default=5)
    ap.add_argument('--ncpus', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--dry-run', action='store_true', help='2 trials x 1 seed, 2,000 agents; writes nothing to params/')
    a = ap.parse_args()
    if a.dry_run:
        a.trials, a.agents, a.seeds, a.top, a.final_seeds, a.ncpus = 2, 2_000, 1, 1, 1, min(a.ncpus, 2)
    batch = a.ncpus if a.ncpus > 1 else 1
    out = OUT / ('dry_run' if a.dry_run else '')
    out.mkdir(parents=True, exist_ok=True)

    optuna.logging.set_verbosity(optuna.logging.WARNING)
    t0 = time.time()
    study = optuna.create_study(direction='minimize', sampler=optuna.samplers.TPESampler(
        seed=20261124, multivariate=True, constant_liar=True, n_startup_trials=min(40, a.trials)))
    study.enqueue_trial({k: model.PARS[k] for k in NAMES})
    if model.CALIBRATED.exists():  # Also start from the previous calibration (parameters new since then at PARS)
        prev = model.load_pars()
        study.enqueue_trial({k: min(max(prev[k], model.BOUNDS[k][0]), model.BOUNDS[k][1]) for k in NAMES})
    records = []
    while len(study.trials) < a.trials:
        trials = [study.ask() for _ in range(min(batch, a.trials - len(study.trials)))]
        xs = [{k: t.suggest_float(k, *model.BOUNDS[k], log=k in model.LOG_SCALE) for k in NAMES} for t in trials]
        s = evaluate([(t.number, x) for t, x in zip(trials, xs)], range(1, a.seeds + 1), a.agents, a.ncpus)
        for t, x in zip(trials, xs):
            r = s[s.pid == t.number].iloc[0]
            study.tell(t, float(r.loss))
            records.append({**x, **r.to_dict()})
        best = min(records, key=lambda d: d['loss'])
        print(f"trials {len(study.trials):4d}  {time.time() - t0:6.0f}s  best loss {best['loss']:.2f} "
              f"(prev {best['loss_prevalence']:.2f}, onart {best['loss_onart']:.2f}, pop {best['loss_population']:.2f}, "
              f"inc {best['loss_incidence']:.2f}, tests {best['loss_tests']:.2f}, unaids {best['loss_unaids']:.2f}; prevalence MAE {best['mae_prev_fit']:.3f})", flush=True)
        pd.DataFrame(records).to_csv(out / 'search.csv', index=False)  # Saved as it goes
    search = pd.DataFrame(records)

    # Re-run the best on fresh seeds, with the starting values alongside for reference
    top = search.nsmallest(a.top, 'loss')
    pts = [(10_000 + i, {k: float(r[k]) for k in NAMES}) for i, (_, r) in enumerate(top.iterrows())]
    pts.append((19_999, {k: model.PARS[k] for k in NAMES}))
    fin = evaluate(pts, range(101, 101 + a.final_seeds), a.agents, a.ncpus)
    fin = pd.DataFrame([{**x, 'pid': pid} for pid, x in pts]).merge(fin, on='pid')
    fin.to_csv(out / 'final.csv', index=False)
    chosen = fin[fin.pid != 19_999].nsmallest(1, 'loss').iloc[0]

    result = {**{k: float(chosen[k]) for k in NAMES},
              **{k: chosen[k] for k in ('loss', 'mae_prev_fit', 'bias_prev_fit', 'n_within_ci_fit',
                                        'mae_prev_holdout', 'n_within_ci_holdout')},
              'trials': a.trials, 'agents': a.agents, 'search_seeds': a.seeds, 'final_seeds': a.final_seeds,
              'date': sc.getdate(dateformat='%Y-%m-%d')}
    if a.dry_run:
        print('Dry run: not writing params/calibrated.json. Chosen:', result)
    else:
        sc.savejson(model.CALIBRATED, result)
        print(f'Wrote {model.CALIBRATED.relative_to(HERE)}')
    with pd.option_context('display.width', 250, 'display.float_format', '{:.4g}'.format):
        cols = NAMES + ['loss', 'loss_prevalence', 'loss_onart', 'loss_population', 'loss_incidence', 'loss_tests', 'loss_unaids',
                        'mae_prev_fit', 'n_within_ci_fit', 'mae_prev_holdout']
        print('\nFinal re-runs (pid 19999 = starting values):')
        print(fin.sort_values('loss')[['pid'] + cols].to_string(index=False))
    print(f'done in {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
