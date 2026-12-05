"""Calibration targets, the model's matching outputs, and the calibration loss.

Model outputs come from one run's annual results (sim.to_df(resample='year',
use_years=True, sep='.')) of the PopByAgeSex and CascadeByAgeSex analyzers:
stocks are annual means and flows annual totals, both centred on mid-year, so
a value at any time t (e.g. a survey's fieldwork midpoint) is interpolated
between the annual values placed at year + 0.5.

Channels and weights follow the EMOD calibration ingest form (Analyzers
sheet): prevalence 0.75, number on ART 0.10, population 0.10, incidence 0.05.
Within a channel each target's squared z-score is averaged; the loss is the
weighted sum. One more channel, 'tests', is a one-sided floor: HIV tests in
2024 should not fall below TESTS_FLOOR (project README goal 1.1.12: PEPFAR's
1.46M tests in 2024 count PEPFAR-supported sites only, so they are a lower
bound on national testing; the floor is 1.36M). It adds nothing at or above
the floor. A last channel, 'unaids', is a weak target on the epidemic before
the first survey: UNAIDS all-ages prevalence 1990-2004 (Spectrum estimates, not
data), with a 15% relative SD, so that the surveys (from late 2005) are not the
only constraint on the size and timing of the peak (README goal 1.1.8).
ZIMPHIA 2020 is never fitted (holdout); the 90-90-90 and circumcision are
reported but not fitted.
"""

from pathlib import Path

import numpy as np
import pandas as pd

TARGETS = Path(__file__).resolve().parent / 'data' / 'targets'
WEIGHTS = dict(prevalence=0.75, onart=0.10, population=0.10, incidence=0.05, tests=0.10, unaids=0.10)
DISC_STRATUM = 0.02  # Model-discrepancy allowance added to the survey SE, 5-year prevalence strata
DISC_AGG = 0.01      # ... aggregates (e.g. 15-49)
DISC_INC = 0.05      # ... incidence, in percentage points
REL_SD_ONART = 0.10  # Ingest form: OnART two_sigma = 20% of the count
REL_SD_POP = 0.05    # Population, 2010 by sex and 5-year age 0-64 (WPP 2024)
TESTS_FLOOR = 1_360_000  # HIV tests in 2024, lower bound (README goal 1.1.12)
REL_SD_TESTS = 0.05      # z = shortfall / (5% of the floor)
TEST_MODULES = ('testing_f', 'testing_m', 'testing_symptomatic', 'testing_anc')
UNAIDS_YEARS = (1990, 2004)  # Before the first survey (DHS 2005-06)
REL_SD_UNAIDS = 0.15         # Weak: UNAIDS estimates are model output, not data


def load(name):
    return pd.read_csv(TARGETS / f'{name}.csv')


# %% Model outputs from one run's annual results

def band_sum(df, prefix, stem, sex, lo, hi):
    """Sum of an analyzer's 5-year-band results over ages [lo, hi), for 'f', 'm' or 'both', as a Series by year."""
    hi = min(hi, 100)
    sexes = ('f', 'm') if sex == 'both' else (sex,)
    cols = [f'{prefix}.{stem}_{s}_{a}_{a + 5}' for s in sexes for a in range(lo, hi, 5)]
    return df.set_index('time')[cols].sum(axis=1)


def pop(df, sex, lo, hi, stem='n_alive'):
    return band_sum(df, 'popagesex', stem, sex, lo, hi)


def casc(df, stem, sex, lo, hi):
    return band_sum(df, 'cascadeagesex', stem, sex, lo, hi)


def prevalence(df, sex, lo, hi):
    return pop(df, sex, lo, hi, 'n_infected') / pop(df, sex, lo, hi)


def incidence_pct(df, sex, lo, hi):
    """Annual incidence (%) among the uninfected."""
    return 100 * pop(df, sex, lo, hi, 'new_infections') / (pop(df, sex, lo, hi) - pop(df, sex, lo, hi, 'n_infected'))


def cascade(df, indicator, sex, lo, hi):
    """Conditional 90-90-90: diagnosed / PLHIV, on ART / diagnosed, suppressed / on ART."""
    num, den = dict(diagnosed=('n_diagnosed', 'n_infected'), art_given_dx=('n_on_art', 'n_diagnosed'),
                    vls_given_art=('n_effective_art', 'n_on_art'))[indicator]
    return casc(df, num, sex, lo, hi) / casc(df, den, sex, lo, hi)


def circumcision(df, kind, lo, hi):
    """Share of men circumcised, kind 'medical' or 'traditional'."""
    return casc(df, f'n_circ_{kind}', 'm', lo, hi) / pop(df, 'm', lo, hi)


def tests(df):
    """HIV tests per year, all testing modules (general population, symptomatic, ANC)."""
    d = df.set_index('time')
    return sum(d[f'{n}.new_tests'] for n in TEST_MODULES)


def at(series, t):
    """Value of an annual series (means centred on year + 0.5) at time t."""
    return float(np.interp(t, series.index.values + 0.5, series.values))


# %% Comparison table

def compare(df):
    """Every target (fitted, holdout and reported-only) with the model's value, as a DataFrame.

    Columns: channel, survey, year (time compared), sex, age, data, lb, ub, model, sigma, fit.
    """
    rows = []

    def add(**kw):
        rows.append(kw)

    p = load('prevalence')
    for t in p.itertuples():
        agg = (t.age_high - t.age_low) > 5
        se = (t.ub - t.lb) / 3.92
        add(channel='prevalence', survey=t.survey, year=t.year, sex=t.sex, age=t.age, data=t.prev, lb=t.lb, ub=t.ub,
            model=at(prevalence(df, t.sex, t.age_low, t.age_high), t.year),
            sigma=np.hypot(se, DISC_AGG if agg else DISC_STRATUM), fit=not t.holdout)

    for t in load('incidence').itertuples():
        se = (t.ub_pct - t.lb_pct) / 3.92
        add(channel='incidence', survey=t.survey, year=t.year, sex=t.sex, age=t.age, data=t.inc_pct, lb=t.lb_pct,
            ub=t.ub_pct, model=at(incidence_pct(df, t.sex, t.age_low, t.age_high), t.year),
            sigma=np.hypot(se, DISC_INC), fit=not t.holdout)

    for t in load('cascade').itertuples():
        d = t.pct / 100
        se = np.sqrt(d * (1 - d) * 2 / t.n)  # design effect 2; ZIMPHIA prints no CIs for these
        add(channel=f'cascade_{t.indicator}', survey=t.survey, year=t.year, sex=t.sex, age=t.age, data=d,
            lb=max(d - 1.96 * se, 0), ub=min(d + 1.96 * se, 1),
            model=at(cascade(df, t.indicator, t.sex, t.age_low, t.age_high), t.year), sigma=se, fit=False)

    for t in load('circumcision').itertuples():
        for kind, col in (('medical', t.medical_pct), ('traditional', t.nonmedical_pct)):
            d = col / 100
            se = np.sqrt(max(d * (1 - d), 1e-4) * 2 / t.n)
            add(channel=f'circ_{kind}', survey=t.survey, year=t.year, sex='m', age=t.age, data=d,
                lb=max(d - 1.96 * se, 0), ub=d + 1.96 * se,
                model=at(circumcision(df, kind, t.age_low, t.age_high), t.year), sigma=se, fit=False)

    for t in load('onart_by_sex').itertuples():
        add(channel='onart', survey='Ingest form OnART', year=t.year + 1.0, sex=t.sex, age='15+', data=t.n_art,
            lb=t.n_art * (1 - 2 * REL_SD_ONART), ub=t.n_art * (1 + 2 * REL_SD_ONART),
            model=at(casc(df, 'n_on_art', t.sex, 15, 100), t.year + 1.0), sigma=REL_SD_ONART * t.n_art, fit=True)

    # Ages 0-64 only: AIDS mortality shapes these, and older bands hold too few agents
    # (e.g. ~20 aged 80-84 of 20,000) for their counts to be more than noise
    w = load('population_wpp2024')
    for t in w[w.year == 2010].itertuples():
        if t.age_low >= 65:
            continue
        add(channel='population', survey='WPP 2024', year=2010.5, sex=t.sex, age=f'{t.age_low}-{t.age_low + 4}',
            data=t.pop, lb=t.pop * (1 - 2 * REL_SD_POP), ub=t.pop * (1 + 2 * REL_SD_POP),
            model=at(pop(df, t.sex, t.age_low, t.age_low + 5), 2010.5), sigma=REL_SD_POP * t.pop, fit=True)

    # UNAIDS all-ages prevalence before the first survey: a weak target (model estimates, not data)
    u = load('unaids_reference').dropna(subset=['prevalence'])
    for t in u[u.year.between(*UNAIDS_YEARS)].itertuples():
        add(channel='unaids', survey='UNAIDS estimate', year=t.year + 0.5, sex='both', age='all', data=t.prevalence,
            lb=t.prevalence * (1 - 2 * REL_SD_UNAIDS), ub=t.prevalence * (1 + 2 * REL_SD_UNAIDS),
            model=at(prevalence(df, 'both', 0, 100), t.year + 0.5), sigma=REL_SD_UNAIDS * t.prevalence, fit=True)

    # HIV tests in 2024: a floor, not a point target
    n_tests = tests(df)
    if 2024 in n_tests.index:
        add(channel='tests', survey='Floor (README goal 1.1.12)', year=2024.5, sex='both', age='all',
            data=TESTS_FLOOR, lb=TESTS_FLOOR, ub=np.nan, model=float(n_tests.loc[2024]),
            sigma=REL_SD_TESTS * TESTS_FLOOR, fit=True)

    return zscores(pd.DataFrame(rows))


def zscores(table):
    """Add z = (model - data) / sigma; for the one-sided 'tests' floor, 0 at or above it."""
    table['z'] = (table.model - table.data) / table.sigma
    above = (table.channel == 'tests') & (table.model >= table.data)
    table.loc[above, 'z'] = 0.0
    return table


def score(table):
    """Loss and diagnostics from a compare() table (or the mean of several seeds' tables)."""
    fit = table[table.fit]
    r = {f'loss_{c}': float(np.mean(np.square(fit[fit.channel == c].z))) if (fit.channel == c).any() else 0.0
         for c in WEIGHTS}
    r['loss'] = sum(WEIGHTS[c] * r[f'loss_{c}'] for c in WEIGHTS)
    strata = table[(table.channel == 'prevalence') & table.age.str.match(r'^\d+-\d+$')]
    strata = strata[strata.age.map(lambda a: int(a.split('-')[1]) - int(a.split('-')[0]) == 4)]
    for name, sub in (('fit', strata[strata.fit]), ('holdout', strata[~strata.fit])):
        r[f'mae_prev_{name}'] = float((sub.model - sub.data).abs().mean())
        r[f'bias_prev_{name}'] = float((sub.model - sub.data).mean())
        r[f'n_within_ci_{name}'] = f'{int(((sub.model >= sub.lb) & (sub.model <= sub.ub)).sum())}/{len(sub)}'
    return r


def mean_table(tables):
    """Average the model column of several seeds' compare() tables (identical rows)."""
    out = tables[0].copy()
    out['model'] = np.mean([t.model.values for t in tables], axis=0)
    return zscores(out)
