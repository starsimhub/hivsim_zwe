"""Build the Zimbabwe model's inputs (data/) and calibration targets (data/targets/).

Everything the model reads is made here from the files in data/raw/ and the
EMOD MIHPSA configuration in ../context/ZWE_MIHPSA, so each input can be traced
to its source. The sources are listed in the README's Model Design and Data
Provenance table; data/raw/README.md says how each raw file was obtained.

Run with the hivsim-v4 env, from this folder:  python make_data.py
"""

import json
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / 'data' / 'raw'
OUT = HERE / 'data'
TARGETS = OUT / 'targets'
EMOD = HERE.parent / 'context' / 'ZWE_MIHPSA'
INGEST = EMOD / 'Data' / 'calibration_ingest_form_ZWE_2022-07-15.xlsm'
CAMPAIGN = EMOD / 'InputFiles' / 'Templates' / 'campaign_ZWE_MIHPSA_2023.json'
START_YEAR = 1980

# Survey fieldwork midpoints (decimal years). The model is compared with each
# survey averaged over the 12 months centred here (see targets.py).
SURVEY_YEARS = {
    'DHS 2005-06': 2005.9,      # Aug 2005 - Mar 2006
    'DHS 2010-11': 2010.9,      # Sep 2010 - Mar 2011
    'DHS 2015': 2015.7,         # Jul - Dec 2015
    'ZIMPHIA 2015-16': 2016.2,  # Oct 2015 - Aug 2016
    'ZIMPHIA 2020': 2020.1,     # Nov 2019 - Mar 2020
}
HOLDOUT = {'ZIMPHIA 2020'}  # Validation only: never a calibration target or a model input
DEFF = 2.0  # Design effect for surveys that report sample sizes but no CIs (ZIMPHIA prevalence)


def save(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    print(f'  {path.relative_to(HERE)}: {len(df)} rows')


def read_sheet(name):
    """Rows of one sheet of the EMOD calibration ingest form, as tuples."""
    wb = openpyxl.load_workbook(INGEST, read_only=True, data_only=True)
    return list(wb[name].iter_rows(values_only=True))


def ingest_obs(sheet, value_col):
    """The observation table of an ingest-form 'Obs-' sheet (Year, Gender, AgeBin, value, ...)."""
    rows = read_sheet(sheet)
    hdr = next(i for i, r in enumerate(rows) if r[:2] == ('Year', 'Province'))
    out = []
    for r in rows[hdr + 1:]:
        if isinstance(r[0], (int, float)) and r[4] is not None:
            out.append(dict(year=int(r[0]), sex={'Male': 'm', 'Female': 'f'}[r[2]], AgeBin=r[3], **{value_col: float(r[4])}))
    return pd.DataFrame(out)


# %% Demography

def make_demography():
    """Initial age structure and migration (UN WPP 2024); fertility and mortality (UN WPP, via stisim).

    Fertility and mortality come from the Zimbabwe files bundled with stisim
    (tests/test_data: UN WPP age-specific fertility per 1,000 women and annual
    death probabilities by sex and 5-year age, at 10-year intervals 1970-2030),
    copied to data/raw/stisim_wpp/. The WPP 2024 bulk files for these are
    ~150-300 MB each and could not be downloaded here in reasonable time.
    """
    print('Demography')
    pop = pd.read_csv(RAW / 'wpp2024' / 'WPP2024_PopulationByAge5GroupSex_Medium_ZWE.csv', encoding='utf-8-sig')
    pop = pop[['Time', 'AgeGrpStart', 'PopMale', 'PopFemale', 'PopTotal']]

    # Initial population (both sexes, persons), read by sti.Sim as zimbabwe_age_<start>.csv
    p0 = pop[pop.Time == START_YEAR]
    age = pd.DataFrame(dict(Time=START_YEAR, Sex='Both sexes', AgeStart=p0.AgeGrpStart, Value=p0.PopTotal * 1e3))
    save(age, OUT / f'zimbabwe_age_{START_YEAR}.csv')

    # Population by sex and 5-year age, 1980-2035, for the demography check (not fitted)
    long = pop[pop.Time.between(START_YEAR, 2035)].melt(id_vars=['Time', 'AgeGrpStart'], value_vars=['PopMale', 'PopFemale'],
                                                        var_name='sex', value_name='pop')
    long['sex'] = long.sex.map({'PopMale': 'm', 'PopFemale': 'f'})
    long['pop'] *= 1e3
    save(long.rename(columns={'Time': 'year', 'AgeGrpStart': 'age_low'}), TARGETS / 'population_wpp2024.csv')

    # Census totals (ZIMSTAT), for the same check
    census = pd.DataFrame(dict(source=['Census 2012', 'Census 2022 (preliminary)'], year=[2012.6, 2022.3],
                               pop=[13_061_239, 15_178_979]))
    save(census, TARGETS / 'population_census.csv')

    # Fertility: as bundled (Time, AgeStart, Value per 1,000 women)
    asfr = pd.read_csv(RAW / 'stisim_wpp' / 'zimbabwe_asfr.csv')[['Time', 'AgeStart', 'Value']]
    save(asfr, OUT / 'zimbabwe_asfr.csv')

    # Mortality: all-cause, with the AIDS excess removed (HIVsim models AIDS deaths itself).
    # dedup_deaths replaces each (sex, age) rate between the anchors by a log-linear
    # interpolation of them, lowering rates only: 1980 is before the epidemic and
    # 2030 is WPP's projection, by which AIDS mortality is small.
    from stisim.data.data_utils import dedup_deaths
    deaths_all = pd.read_csv(RAW / 'stisim_wpp' / 'zimbabwe_deaths.csv')
    save(deaths_all, OUT / 'zimbabwe_deaths_all_cause.csv')
    save(dedup_deaths(deaths_all, base_year=1980, end_year=2030), OUT / 'zimbabwe_deaths.csv')

    # Net migration (persons per year), WPP 2024
    ind = pd.read_csv(RAW / 'wpp2024' / 'WPP2024_Demographic_Indicators_Medium_ZWE.csv', encoding='utf-8-sig')
    ind = ind[ind.Time.between(START_YEAR, 2040)]
    mig = pd.DataFrame(dict(Time=ind.Time, Sex='Both sexes', AgeStart=0, Value=ind.NetMigrations * 1e3))
    save(mig, OUT / 'zimbabwe_migration.csv')
    save(migration_age_profile(long, deaths_all), OUT / 'migration_age_profile.csv')
    return


def migration_age_profile(pop, deaths, windows=(2000, 2005, 2010, 2015)):
    """Who emigrates: net migration per 1,000 per year by sex and 5-year age, back-calculated from WPP 2024.

    Residual method: for each 5-year window, a cohort's net migrants are its WPP
    population at the end minus its population at the start times its survival
    (WPP all-cause death probabilities, averaged over the cohort's two age bands
    and interpolated between the 10-yearly anchors). Summed over 2000-2020 and
    assigned to the cohort's age band at the end. model.AgeMigration draws
    emigrants in proportion to the emigration rate (`weight`); bands with net
    immigration (45+, partly survival error from the coarse mortality anchors)
    get weight 0, and 0-4 takes the 5-9 rate (children leave with parents).
    """
    deaths = deaths.assign(sex=deaths.Sex.str[0].str.lower())

    def q(year, sex, a):  # Annual death probability; the 0-4 band uses ages 1-4
        d = deaths[(deaths.sex == sex) & (deaths.AgeStart == max(a, 1))]
        return np.interp(year, d.Time, d.Value)

    rows = []
    for t0 in windows:
        for sex in 'mf':
            p0 = pop[(pop.year == t0) & (pop.sex == sex)].set_index('age_low')['pop']
            p1 = pop[(pop.year == t0 + 5) & (pop.sex == sex)].set_index('age_low')['pop']
            for a in range(0, 75, 5):
                surv = np.prod([1 - (q(t0 + k, sex, a) + q(t0 + k, sex, a + 5)) / 2 for k in range(5)])
                rows.append(dict(sex=sex, age_low=a + 5, net=p1[a + 5] - p0[a] * surv, pop=(p0[a] + p1[a + 5]) / 2))
    g = pd.DataFrame(rows).groupby(['sex', 'age_low'], as_index=False)[['net', 'pop']].sum()
    g['rate'] = 1e3 * g.net / g['pop'] / 5
    under5 = g[g.age_low == 5].assign(age_low=0)
    g = pd.concat([under5, g]).sort_values(['sex', 'age_low'])
    g['weight'] = (-g.rate).clip(lower=0)
    return g[['sex', 'age_low', 'rate', 'weight']].round(3)


# %% Programme data (model inputs)

def emod_nchooser(event_name):
    """{year: count} from one of the campaign's NChooser events (counts are per Start_Year..End_Year window)."""
    camp = json.loads(CAMPAIGN.read_text())
    ev = next(e for e in camp['Events'] if e.get('Event_Name', '').startswith(event_name))
    out = {}
    for d in ev['Event_Coordinator_Config']['Distributions']:
        n = sum(d['Num_Targeted_Males']) + sum(d['Num_Targeted_Females'])
        span = d['End_Year'] - d['Start_Year']
        if span > 1.5:  # The open-ended future window (e.g. 2021.5-2073.5) is an assumption, not data
            continue
        out[int(np.floor(d['Start_Year'] + 0.5))] = n  # 2008.5-2009.5 -> 2009; 2016-2017 -> 2016
    return out


def make_art():
    """Adults on ART by sex, 2004-2017: a calibration target, not an input.

    In EMOD the number on ART comes out of the care cascade (testing, staging,
    linkage, dropout and re-engagement in the campaign), and the ingest form's
    Obs-OnART counts are what the calibration fits it to. The port does the
    same (interventions.ARTCascade), so there is no ART input file. Later
    national and PEPFAR counts are reference points on the dashboards only
    (make_targets, programme_volumes.csv).
    """
    print('ART')
    onart = ingest_obs('Obs-OnART', 'n_art')
    # 'year' is the data year; the counts are taken to be at the end of it, so targets.py compares
    # each with the model at year + 1. 2015 is missing in the ingest form.
    save(onart[onart.year <= 2017], TARGETS / 'onart_by_sex.csv')
    return


def make_vmmc():
    """Programme VMMC procedures per year.

    2009-2019: the EMOD campaign's NChooser counts (ages 10-24; its mid-year
    windows, e.g. 2008.5-2009.5, are labelled by the year they centre on).
    2020-2021: National AIDS Council (82,060 and 151,037; these replace EMOD's
    COVID-era placeholder of 53,743). 2024: PEPFAR VMMC_CIRC (114,769; Tram et
    al. 2026). 2022-2023: interpolated (no national total found). After 2024
    the baseline holds the 2024 count; baseline_2025 scales it
    (interventions.SCENARIOS).
    """
    print('VMMC')
    n = pd.Series(emod_nchooser('NChooser to produce specified number of program VMMCs'))
    n = n[n.index <= 2019]
    n = pd.concat([n, pd.Series({2020: 82_060, 2021: 151_037, 2024: 114_769})]).sort_index()
    n = n.reindex(range(n.index.min(), 2025)).interpolate().round()
    save(pd.DataFrame(dict(year=n.index, n_vmmc=n.values)), OUT / 'vmmc_annual.csv')
    save(vmmc_age_shares(), OUT / 'vmmc_age_shares.csv')
    return


def vmmc_age_shares(last_year=2040):
    """Share of each year's VMMCs by client age (5-year bands 10-14 ... 50-54), 2009-`last_year`.

    2009-2014: national counts by age (MoHCC, via Kripke et al. 2016 S1 Table;
    its 30-49 split is Malawi's, its 50+ goes in 50-54). 2018-2021: PEPFAR-
    supported VMMCs by age (Peck et al. 2023 Table 1), US fiscal years labelled
    by the calendar year they end in; their 25+ is split as the 2014 national
    counts were. 2015-2017: linear between 2014 and 2018. 2022 on: FY2021, the
    first full year of the 2020 minimum age of 15.
    """
    bands = list(range(10, 55, 5))
    rows = read_xlsx_rows(RAW / 'vmmc' / 'kripke2016_s1_vmmc_by_age_zwe.xlsx')
    kripke = {int(r[1]): np.array(r[2:11], dtype=float) for r in rows[1:] if r[1] is not None}
    shares = {y: n / n.sum() for y, n in kripke.items()}

    over25 = kripke[2014][3:] / kripke[2014][3:].sum()  # 2014 split of ages 25+
    peck = pd.read_csv(RAW / 'vmmc' / 'peck2023_table1_zwe.csv').pivot(index='fiscal_year', columns='age', values='pct') / 100
    for y, r in peck.iterrows():
        s = np.concatenate([[r['10-14'], r['15-19'], r['20-24']], r['25+'] * over25])
        shares[int(y)] = s / s.sum()

    table = pd.DataFrame(shares, index=bands).T.reindex(range(2009, last_year + 1))
    table.loc[2015:2017] = np.nan
    table = table.interpolate(limit_area='inside').ffill()
    out = table.rename_axis('year').reset_index().melt(id_vars='year', var_name='age_low', value_name='share')
    return out.sort_values(['year', 'age_low']).round(4)


def read_xlsx_rows(path):
    """Rows of the first sheet of an .xlsx, as tuples, with empty rows dropped."""
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).worksheets[0]
    return [r for r in ws.iter_rows(values_only=True) if any(c is not None for c in r)]


def make_prep():
    """Oral PrEP initiations per year.

    2016-2020: the EMOD campaign's NChooser counts (AGYW). 2021: ~31,000 and
    2022: 79,500 (PrEPWatch situation analysis: 79,500 in 2022, a 155% increase
    on 2021). 2024: 130,600, PEPFAR PrEP_NEW implied by the amfAR factsheet
    (a fall of 34.0k = 27% at continuous facilities, 73 = 25% at intermittent
    ones, 3.2k = 73% at dropped ones). 2023 interpolated. After 2024 the
    baseline holds the 2024 count; baseline_2025 scales it.
    """
    print('PrEP')
    n = pd.Series(emod_nchooser('NChooser to implement specified number of PrEP uptake'))
    n = n[n.index <= 2020]
    pepfar_2024 = 34_000 / 0.27 + 73 / 0.25 + 3_200 / 0.73
    n = pd.concat([n, pd.Series({2021: 31_000, 2022: 79_500, 2024: pepfar_2024})]).sort_index()
    n = n.reindex(range(n.index.min(), 2025)).interpolate().round()
    save(pd.DataFrame(dict(year=n.index, n_prep=n.values)), OUT / 'prep_initiations.csv')
    return


def make_condoms():
    """Condom use per act by risk-group pairing, from EMOD's per-relationship-type sigmoids.

    EMOD sets condom use by relationship type, Min + (Max - Min) / (1 + exp(-Rate (t - Mid))),
    with Max/Mid/Rate calibrated (the best-likelihood row of resampled_parameter_sets.csv) and
    COMMERCIAL fixed in PFA_Overlay.json. StructuredSexual sets it by the partners' risk groups,
    so each pairing takes the curve of the relationship type it mostly forms:
    low-low (0,0) -> MARITAL; pairs of low/medium -> INFORMAL; any high-risk partner -> TRANSITORY;
    sex work -> COMMERCIAL.
    """
    print('Condoms')
    p = pd.read_csv(EMOD / 'resampled_parameter_sets.csv')
    best = p.loc[p.likelihood.idxmax()]
    curves = {
        'MARITAL': (0, best['Mrtl Condom Max'], best['Mrtl Condom Mid'], best['Mrtl Condom Rate']),
        'INFORMAL': (0, best['Infrml Condoms Max'], best['Infrml Condom Mid'], best['Infrml Condom Rate']),
        'TRANSITORY': (0, best['Trns Condoms Max'], best['Trns Condom Mid'], best['Trns Condom Rate']),
        'COMMERCIAL': (0.5, 0.85, 1999.5, 1.0),
    }
    pairs = {'(0,0)': 'MARITAL', '(0,1)': 'INFORMAL', '(1,0)': 'INFORMAL', '(1,1)': 'INFORMAL',
             '(0,2)': 'TRANSITORY', '(2,0)': 'TRANSITORY', '(1,2)': 'TRANSITORY', '(2,1)': 'TRANSITORY',
             '(2,2)': 'TRANSITORY', '(fsw,client)': 'COMMERCIAL'}
    years = np.arange(START_YEAR, 2041)
    rows = []
    for pair, rel in pairs.items():
        lo, hi, mid, rate = curves[rel]
        rows.append(dict(partnership=pair, **{str(y): round(lo + (hi - lo) / (1 + np.exp(-rate * (y - mid))), 4) for y in years}))
    save(pd.DataFrame(rows), OUT / 'condom_use.csv')
    return


def make_init_prev():
    """HIV prevalence at the 1980 start, by risk group, sex and sex work (scaled in calibration by rel_init_prev).

    EMOD seeded its epidemic in the 1970s in the high-risk group and 15-24 year
    olds; HIVsim starts in 1980 with a small prevalence concentrated in the same
    groups instead.
    """
    rows = []
    for sex in ('female', 'male'):
        for rg, p in enumerate((0.0005, 0.003, 0.01)):
            rows.append(dict(risk_group=rg, sex=sex, sw=0, init_prev=p))
            rows.append(dict(risk_group=rg, sex=sex, sw=1, init_prev=0.03))
    save(pd.DataFrame(rows), OUT / 'init_prev_hiv.csv')
    return


# %% Calibration and validation targets

def age_bounds(age):
    """'15-19' -> (15, 20); '15+' -> (15, 100); '50+' -> (50, 100)."""
    if age.endswith('+'):
        return int(age[:-1]), 100
    lo, hi = age.split('-')
    return int(lo), int(hi) + 1


def make_targets():
    print('Targets')
    s = RAW / 'surveys'

    # Prevalence: DHS (STATcompiler, with CIs) and ZIMPHIA (sample sizes only: binomial CI with a design effect)
    dhs = pd.read_csv(s / 'dhs_statcompiler_prevalence.csv')
    dhs = dhs.assign(prev=dhs.prev_pct / 100, lb=dhs.lb_pct / 100, ub=dhs.ub_pct / 100)
    zp = pd.read_csv(s / 'zimphia_prevalence.csv')
    zp['prev'] = zp.prev_pct / 100
    se = np.sqrt(zp.prev * (1 - zp.prev) * DEFF / zp.n)
    zp['lb'], zp['ub'] = (zp.prev - 1.96 * se).clip(lower=0), zp.prev + 1.96 * se
    prev = pd.concat([dhs, zp])[['survey', 'sex', 'age', 'prev', 'lb', 'ub']]

    # Check the DHS STATcompiler export against the ingest form's prevalence table (they should agree)
    ing = ingest_obs('Obs-Prevalence', 'prev')
    for survey, year in (('DHS 2005-06', 2006), ('DHS 2010-11', 2011), ('DHS 2015', 2015)):
        a = dhs[dhs.survey == survey].set_index(['sex', 'age']).prev
        b = ing[ing.year == year].assign(age=lambda d: d.AgeBin.str.extract(r'\[(\d+):(\d+)\)').apply(
            lambda r: f'{r[0]}-{int(r[1]) - 1}', axis=1)).set_index(['sex', 'age']).prev
        common = a.index.intersection(b.index)
        diff = float((a[common] - b[common]).abs().max())
        print(f'  {survey}: STATcompiler vs ingest form, {len(common)} strata, max |difference| = {diff:.4f}')
        assert diff < 0.002, f'{survey} differs from the ingest form'

    for df in (prev,):
        df['year'] = df.survey.map(SURVEY_YEARS)
        df['holdout'] = df.survey.isin(HOLDOUT)
        df[['age_low', 'age_high']] = df.age.apply(lambda a: pd.Series(age_bounds(a)))
    save(prev, TARGETS / 'prevalence.csv')

    inc = pd.read_csv(s / 'zimphia_incidence.csv')
    inc['year'] = inc.survey.map(SURVEY_YEARS)
    inc['holdout'] = inc.survey.isin(HOLDOUT)
    inc[['age_low', 'age_high']] = inc.age.apply(lambda a: pd.Series(age_bounds(a)))
    save(inc, TARGETS / 'incidence.csv')

    for name in ('cascade', 'circumcision'):
        d = pd.read_csv(s / f'zimphia_{name}.csv')
        d['year'] = d.survey.map(SURVEY_YEARS)
        d['holdout'] = d.survey.isin(HOLDOUT)
        d[['age_low', 'age_high']] = d.age.apply(lambda a: pd.Series(age_bounds(a)))
        save(d, TARGETS / f'{name}.csv')

    # UNAIDS estimates (as bundled with stisim, tests/test_data/zimbabwe_calib.csv), plus 2024 AIDS deaths
    un = pd.read_csv(RAW / 'stisim_wpp' / 'zimbabwe_calib.csv')
    un = un.rename(columns={'time': 'year', 'hiv.n_infected': 'plhiv', 'hiv.new_infections': 'new_infections',
                            'hiv.new_deaths': 'aids_deaths', 'hiv.prevalence': 'prevalence'})
    un = un[['year', 'plhiv', 'new_infections', 'aids_deaths', 'prevalence']]
    un = pd.concat([un, pd.DataFrame([dict(year=2019, aids_deaths=23_970), dict(year=2024, aids_deaths=17_100)])])
    un = un.groupby('year', as_index=False).first()
    save(un, TARGETS / 'unaids_reference.csv')

    # Programme volumes, 2024 (PEPFAR via Tram et al. 2026 and the amfAR factsheet), for the intervention dashboard
    prog = pd.DataFrame([
        dict(year=2024, indicator='hiv_tests', value=1_460_000, source='PEPFAR HTS_TST 2024 (Tram et al. 2026)'),
        dict(year=2024, indicator='new_diagnoses', value=57_305, source='PEPFAR HTS_TST_POS 2024 (Tram et al. 2026)'),
        dict(year=2024, indicator='n_vmmc', value=114_769, source='PEPFAR VMMC_CIRC 2024 (Tram et al. 2026)'),
        dict(year=2024, indicator='n_on_prep', value=72_473, source='PEPFAR PrEP_CURR, end-2024 (Tram et al. 2026)'),
        dict(year=2023, indicator='n_on_art', value=1_226_400, source='UNDP-Global Fund 2024 report, national end-2023'),
        dict(year=2024, indicator='n_on_art', value=1_214_535, source='PEPFAR TX_CURR Q4 2024 (amfAR factsheet)'),
        dict(year=2025, indicator='n_on_art', value=1_211_326, source='PEPFAR TX_CURR Q4 2025 (amfAR factsheet)'),
        dict(year=2025, indicator='n_on_art', value=1_230_298, source='UNDP-Global Fund 2025 report, national end-2025'),
    ])
    save(prog, TARGETS / 'programme_volumes.csv')
    return


if __name__ == '__main__':
    make_demography()
    make_art()
    make_vmmc()
    make_prep()
    make_condoms()
    make_init_prev()
    make_targets()
