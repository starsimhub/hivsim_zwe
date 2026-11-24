"""Run the calibrated model, baseline and baseline_2025, and save the results the dashboards read.

    python run_baseline.py                 # 10 seeds x 2 scenarios, 30,000 agents, 1980-2035
    python run_baseline.py --quick         # 2 seeds, 3,000 agents, to results/quick/ (checks the pipeline)

Writes, to results/ (or results/quick/):
    annual.obj   annual results of every run (sciris object: a DataFrame with 'scenario' and 'seed' columns)
    compare.csv  every target with each run's matching output (targets.compare), by scenario and seed
"""

import argparse
import os
from pathlib import Path

import pandas as pd
import sciris as sc

import model
import targets as tg
from interventions import SCENARIOS

HERE = Path(__file__).resolve().parent


def run_one(scenario, seed, n_agents):
    sim = model.make_sim(scenario=scenario, seed=seed, n_agents=n_agents)
    sim.run()
    df = sim.to_df(resample='year', use_years=True, sep='.')
    table = tg.compare(df)
    for d in (df, table):
        d.insert(0, 'seed', seed)
        d.insert(0, 'scenario', scenario)
    return df, table


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--seeds', type=int, default=10)
    ap.add_argument('--agents', type=int, default=model.N_AGENTS)
    ap.add_argument('--ncpus', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--quick', action='store_true', help='2 seeds, 3,000 agents, saved to results/quick/')
    a = ap.parse_args()
    out = HERE / 'results'
    if a.quick:
        a.seeds, a.agents, out = 2, 3_000, out / 'quick'
    out.mkdir(parents=True, exist_ok=True)

    args = [(scen, seed, a.agents) for scen in SCENARIOS for seed in range(1, a.seeds + 1)]
    res = sc.parallelize(run_one, iterarg=args, ncpus=min(a.ncpus, len(args)))
    annual = pd.concat([r[0] for r in res], ignore_index=True)
    compare = pd.concat([r[1] for r in res], ignore_index=True)
    sc.saveobj(out / 'annual.obj', annual)
    compare.to_csv(out / 'compare.csv', index=False)

    pars = model.load_pars()
    print(f'Parameters: {"calibrated" if model.CALIBRATED.exists() else "UNCALIBRATED starting values"}')
    for scen in SCENARIOS:
        tabs = [compare[(compare.scenario == scen) & (compare.seed == s)].reset_index(drop=True)
                for s in range(1, a.seeds + 1)]
        print(scen, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in tg.score(tg.mean_table(tabs)).items()})
    print(f'Saved {len(args)} runs to {out.relative_to(HERE)}/')
    return pars


if __name__ == '__main__':
    main()
