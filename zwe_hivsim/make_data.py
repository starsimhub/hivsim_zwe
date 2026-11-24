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
    return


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
    """Number on ART, all ages: the ingest form (adults, 2004-2017) then national totals 2023-2025.

    The ingest form's OnART counts are adults 15+ by sex (Obs-OnART). Children
    are added as CHILD_SHARE of the total, an assumption (UNAIDS puts children at
    roughly 5-8% of people on ART in Zimbabwe over this period). 2018-2022 are
    interpolated between 2017 and the 2023 total. After the last data year, the
    model holds the proportion of PLHIV on ART fixed (interventions.make_art).
    """
    print('ART')
    CHILD_SHARE = 0.065
    onart = ingest_obs('Obs-OnART', 'n_art')
    adults = onart.groupby('year').n_art.sum()
    adults = adults.reindex(range(2004, 2018)).interpolate()  # 2015 is missing in the ingest form
    total = (adults / (1 - CHILD_SHARE)).round()
    later = pd.Series({
        2023: 1_226_400,  # UNDP-Global Fund Zimbabwe annual report 2024: people on ART, end-2023
        2024: 1_214_535,  # amfAR PEPFAR 2025 factsheet: TX_CURR Q4 2024, all reporting facilities
    })
    n_art = pd.concat([pd.Series({2003: 0}), total, later]).sort_index()
    n_art = n_art.reindex(range(2003, 2025)).interpolate().round()
    # The counts are at the end of each year (UNAIDS and PEPFAR TX_CURR Q4 are; the ingest
    # form's are taken to be), so each is placed at 1 January of the next year: 'year' in
    # n_art.csv is a point in time, which is how sti.ART interpolates it.
    save(pd.DataFrame(dict(year=n_art.index + 1, n_art=n_art.values)), OUT / 'n_art.csv')

    # Adults on ART by sex: a calibration target (the total is an input, so this tests the sex
    # split). 'year' is the data year; targets.py compares it with the model at year + 1.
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
    return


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
