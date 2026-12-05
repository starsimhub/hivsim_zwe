"""The Zimbabwe HIVsim model, ported from the EMOD-HIV MIHPSA Zimbabwe model.

    from model import make_sim
    sim = make_sim(scenario='baseline', seed=1)        # or scenario='baseline_2025'
    sim.run()

Parameters: PARS holds every parameter that make_sim reads, with its starting
value (from the EMOD calibration where there is an equivalent) and, for those
that are calibrated, bounds in BOUNDS. make_sim uses params/calibrated.json
when it exists (written by calibrate.py), else PARS. The README's Model Design
and Data Provenance table describes each component.

How EMOD's pair-formation structure maps onto stisim's StructuredSexual network:
  - EMOD's Risk property (LOW / MEDIUM / HIGH) -> risk groups 0 / 1 / 2.
    EMOD calibrated the LOW share ("All: LOW Risk", 0.73) and had no HIGH
    group outside commercial sex, so risk group 2 is kept small (stisim's
    defaults) and sex work is the separate FSW/client layer.
  - MARITAL / INFORMAL / TRANSITORY relationships -> stable / casual /
    one-off partnerships, which stisim forms by the partners' risk groups.
    Condom use per act follows EMOD's per-type curves (condom_data), with
    their Max and Mid calibrated as in EMOD.
  - COMMERCIAL -> the sex-work layer: 12.5% of women ever sex workers and
    19.5% of men ever clients (EMOD's campaign), with EMOD's timing.
  - Coital acts, coital dilution and EMOD's age-bin joint-probability matrices
    have no direct equivalent; stisim's defaults are kept for acts, and
    partner age gaps are shifted by the calibrated age_gap_shift.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
import stisim as sti

import interventions as zi
from analyzers import PopByAgeSex, CascadeByAgeSex

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
CALIBRATED = HERE / 'params' / 'calibrated.json'
START, STOP = 1980, 2036  # Results run to the end of 2035
N_AGENTS = 30_000

# Every parameter make_sim reads. Comments give the EMOD equivalent.
PARS = dict(
    # Transmission
    beta_m2f=0.010,        # Per-act male-to-female probability. EMOD Base_Infectivity 0.0030 at 120 acts/yr (all types, 0.33/day); stisim has ~80 acts/yr and no coital dilution
    rel_beta_f2m=0.57,     # Female-to-male relative to male-to-female. EMOD: Male_To_Female multipliers 1.83 (young) / 1.62 (old) -> ~1/1.75
    s_f_young=1.13,        # Extra susceptibility of women 15-24. EMOD: ratio of its young/old male-to-female multipliers, 1.83/1.62
    rel_init_prev=1.0,     # Scales data/init_prev_hiv.csv (prevalence in 1980)
    # Network
    prop_f0=0.73,          # Women in the low-risk group. EMOD "All: LOW Risk" 0.728
    prop_m0=0.73,          # Men in the low-risk group. Same EMOD parameter (EMOD had one for both sexes)
    f1_conc=0.15,          # Concurrency, medium-risk women. EMOD: Prob_Extra_Relationship MEDIUM ~0.3-0.6
    m1_conc=0.30,          # Concurrency, medium-risk men. EMOD: ~0.3-0.8
    age_gap_shift=0.0,     # Years added to stisim's mean partner age gaps
    # Testing (EMOD HCT uptake ramp; see interventions.make_testing)
    test_max=0.25,         # EMOD "HCT Uptake Post Debut Max" (calibrated by EMOD, 0.5). Mapped to an annual test probability,
                           # 0.5 gives ~7M tests a year by 2024 against PEPFAR's 1.46M (HTS_TST, PEPFAR-supported tests only;
                           # no national total found), so the start is 0.25 (~2-3M). The project README allows tuning toward 1.46M
    test_mid=2010.4,       # EMOD "HCT Uptake Post Debut Mid" (calibrated by EMOD, 2010.4)
    test_boost_2016=1.5,   # EMOD "Consider increased testing uptake (after 2016?)": an assumption, EMOD re-offers uptake
    rel_test_m=0.7,        # Men's testing relative to women's (EMOD: 1, with ANC on top for women)
    # HIV mortality (calibration iteration 3: AIDS deaths were about a third of UNAIDS's)
    rel_death=1.0,         # Multiplies stisim's CD4-stratified HIV death rates, off and on ART (EMOD: its own Weibull survival)
    # Condom use per act: EMOD's calibrated Max and Mid for each relationship type (data/condom_curves.csv;
    # Rate stays at EMOD's best, COMMERCIAL is fixed as in EMOD). Starting values: EMOD's best-likelihood set
    condom_max_marital=0.2932, condom_mid_marital=1991.50,
    condom_max_informal=0.2806, condom_mid_informal=2006.14,
    condom_max_transitory=0.0257, condom_mid_transitory=1990.00,
    # Care before Treat All (calibration iteration 3: ART too low from 2010)
    preart_ltfu=0.25,      # Loss to follow-up per 182 days in pre-ART (EMOD "OnPreART: state 1", 0.25)
    rel_retest=1.0,        # Diagnosed people out of care re-present for staging at rel_retest x the general test rate, before 2016.5 (EMOD: 1)
)

BOUNDS = dict(
    beta_m2f=(0.002, 0.03),       # Lower bound 0.003 -> 0.002: the first search ended at it
    rel_beta_f2m=(0.25, 1.0),
    s_f_young=(0.8, 3.0),
    rel_init_prev=(0.2, 10.0),    # Upper 5 -> 10: the first search ended near it; the UNAIDS pre-2005 target asks for an earlier, larger epidemic
    prop_f0=(0.5, 0.9),
    prop_m0=(0.5, 0.9),
    f1_conc=(0.02, 0.5),
    m1_conc=(0.05, 0.8),
    age_gap_shift=(-2.0, 3.0),
    # Testing, as in EMOD's ingest form (HCT Uptake Post Debut Max/Mid). ART numbers are forced,
    # so testing must diagnose enough people to fill them: the adults-on-ART-by-sex target constrains these
    test_max=(0.1, 0.6),
    test_mid=(2004.0, 2014.0),
    rel_test_m=(0.3, 1.2),
    rel_death=(0.5, 3.0),
    # Condom ranges: EMOD's ingest form (Model Parameters sheet)
    condom_max_marital=(0.0, 0.4), condom_mid_marital=(1990.0, 2010.0),
    condom_max_informal=(0.0, 0.4), condom_mid_informal=(1990.0, 2010.0),
    condom_max_transitory=(0.0, 0.5), condom_mid_transitory=(1990.0, 2010.0),
    preart_ltfu=(0.02, 0.5),
    rel_retest=(0.5, 10.0),
)
LOG_SCALE = {'beta_m2f', 's_f_young', 'rel_init_prev', 'f1_conc', 'm1_conc', 'rel_death', 'rel_retest'}


def load_pars(path=CALIBRATED):
    """PARS updated with the calibrated values in `path`, if it exists."""
    pars = dict(PARS)
    if Path(path).exists():
        pars.update({k: v for k, v in sc.loadjson(path).items() if k in PARS})
    else:
        print(f'Note: {Path(path).name} not found; using the uncalibrated starting values in model.PARS')
    return pars


def condom_data(p):
    """Condom use per act by risk-group pairing and year, from EMOD's curves by relationship type.

    StructuredSexual sets condom use by the partners' risk groups, so each
    pairing takes the curve of the relationship type it mostly forms: low-low
    (0,0) -> MARITAL; pairs of low/medium -> INFORMAL; any high-risk partner ->
    TRANSITORY; sex work -> COMMERCIAL.
    """
    curves = pd.read_csv(DATA / 'condom_curves.csv').set_index('type')
    for rel in ('marital', 'informal', 'transitory'):
        curves.loc[rel.upper(), ['hi', 'mid']] = p[f'condom_max_{rel}'], p[f'condom_mid_{rel}']
    pairs = {'(0,0)': 'MARITAL', '(0,1)': 'INFORMAL', '(1,0)': 'INFORMAL', '(1,1)': 'INFORMAL',
             '(0,2)': 'TRANSITORY', '(2,0)': 'TRANSITORY', '(1,2)': 'TRANSITORY', '(2,1)': 'TRANSITORY',
             '(2,2)': 'TRANSITORY', '(fsw,client)': 'COMMERCIAL'}
    years = np.arange(START, STOP + 5)
    rows = []
    for pair, rel in pairs.items():
        c = curves.loc[rel]
        rows.append(dict(partnership=pair, **dict(zip(years.astype(str), zi.logistic(years, c.lo, c.hi, c.mid, c.rate).round(4)))))
    return pd.DataFrame(rows)


def make_network(p):
    """StructuredSexual with EMOD's risk-group, sex-work and condom inputs."""
    age_diff = {'teens': [(7, 3), (6, 3), (5, 1)],  # stisim's defaults, shifted
                'young': [(8, 3), (7, 3), (5, 2)],
                'adult': [(8, 3), (7, 3), (5, 2)]}
    return sti.StructuredSexual(
        prop_f0=p['prop_f0'], prop_m0=p['prop_m0'], prop_f2=0.01, prop_m2=0.02,
        f1_conc=p['f1_conc'], m1_conc=p['m1_conc'], f2_conc=0.25, m2_conc=0.5,
        age_diff_pars={g: [(max(m + p['age_gap_shift'], 1.0), s) for m, s in v] for g, v in age_diff.items()},
        # Sexual debut: ZIMPHIA 2015-16 Table 15.3.A (age at first sex) gives medians of ~18.6 (women)
        # and ~19.7 (men), with 3.6% / 5.4% before 15. (EMOD's STIDebut, Weibull scale 15.9 / 16.9,
        # is eligibility for EMOD's age-binned pair formation, which starts at 17.5.)
        debut_f=ss.lognormal(18.9, 2.3),
        debut_m=ss.lognormal(20.0, 2.8),
        condom_data=condom_data(p),
        # Sex work, EMOD campaign: 12.5% of women at debut will ever sell sex, starting 0-5 years after
        # debut, for a Weibull(lambda 2215 d, kappa 3.3) ~5.4 years; 19.5% of men will ever be clients,
        # starting 0-10 years after debut, for 2-30 years
        fsw_shares=ss.bernoulli(p=0.125),
        client_shares=ss.bernoulli(p=0.195),
        age_sw_start=ss.normal(21, 2),
        dur_sw=ss.lognormal(5.4, 1.8),
        age_client_start=ss.normal(25, 3.5),
        dur_client=ss.lognormal(16, 8),
    )


def make_hiv(p):
    """HIV with EMOD's natural-history multipliers where they differ from stisim's."""
    return sti.HIV(
        beta_m2f=p['beta_m2f'],
        rel_death=p['rel_death'],
        rel_beta_f2m=p['rel_beta_f2m'],
        rel_sus_age=[(15, 25, 'f', p['s_f_young']), (25, 50, 'f', 1.0), (15, 50, 'm', 1.0)],
        eff_condom=0.8,  # EMOD Condom_Transmission_Blocking_Probability
        rel_trans_falling=ss.normal(4.5, 0.5),  # EMOD AIDS_Stage_Infectivity_Multiplier (stisim: 8). Acute 5.3 and 1.7 months match EMOD already
        dur_on_art=ss.expon(ss.years(20)),  # EMOD "OnART: state 2": time to dropout exponential, 7,300 days (stisim: lognormal, mean 3 years)
        init_prev_data=pd.read_csv(DATA / 'init_prev_hiv.csv'),
        rel_init_prev=p['rel_init_prev'],
    )


class AgeMigration(sti.Migration):
    """sti.Migration with migrants drawn by WPP's age and sex profile of net emigration.

    sti.Migration takes the agents with the highest fixed propensity, so its
    emigrants have the population's age structure; Zimbabwe's 2000-2020
    emigrants were mostly aged 10-40 (make_data.migration_age_profile). Each
    step the propensity is redrawn as log(u)/w (Efraimidis-Spirakis weighted
    sampling), so the top k are k agents drawn with probability proportional to
    w(sex, age). Immigrants (1980, 1992) are twinned from agents drawn the same way.
    """
    def __init__(self, profile, **kwargs):
        super().__init__(**kwargs)
        self.define_pars(u_mig=ss.random())
        w = profile.pivot(index='sex', columns='age_low', values='weight').sort_index(axis=1)
        self.w_f, self.w_m = w.loc['f'].values, w.loc['m'].values

    def init_migration_propensity(self):
        ppl = self.sim.people
        uids = ppl.alive.uids
        band = np.minimum(ppl.age[uids] // 5, len(self.w_f) - 1).astype(int)
        w = np.where(ppl.female[uids], self.w_f[band], self.w_m[band])
        self.migration_propensity[uids] = np.log(self.pars.u_mig.rvs(uids)) / np.maximum(w, 1e-6)


class Sim(sti.Sim):
    """sti.Sim with AgeMigration in place of sti.Migration."""
    def process_demographics(self):
        demographics, people, total_pop = super().process_demographics()
        for i, mod in enumerate(demographics):
            if type(mod) is sti.Migration:
                demographics[i] = AgeMigration(profile=pd.read_csv(DATA / 'migration_age_profile.csv'),
                                               migration_data=mod.migration_data)
        return demographics, people, total_pop


def make_sim(pars=None, scenario='baseline', seed=1, n_agents=N_AGENTS, start=START, stop=STOP,
             analyzers=None, use_zimphia2020=False, verbose=0):
    """Make the Zimbabwe sim.

    Args:
        pars (dict): parameter values; missing keys come from load_pars() (calibrated, else PARS)
        scenario (str): 'baseline' (pre-2025 trends continue) or 'baseline_2025' (2025 PEPFAR changes);
            see interventions.SCENARIOS
        seed (int): random seed
        n_agents (int): agents at the start; the population is scaled to UN WPP's 1980 total
        start, stop: years
        analyzers (list): replaces the default analyzers (PopByAgeSex, CascadeByAgeSex)
        use_zimphia2020 (bool): use ZIMPHIA 2020 viral suppression as an input (off: it is the hold-out)
    """
    p = load_pars()
    if pars:
        p.update(pars)
    if analyzers is None:
        analyzers = [PopByAgeSex(), CascadeByAgeSex()]
    sim = Sim(
        pars=dict(n_agents=n_agents, start=start, stop=stop, rand_seed=seed, verbose=verbose, use_migration=True),
        datafolder=str(DATA) + '/',
        demographics='zimbabwe',
        diseases=[make_hiv(p)],
        networks=[make_network(p), ss.PrenatalNet()],
        interventions=zi.make_interventions(p, scenario=scenario, use_zimphia2020=use_zimphia2020),
        analyzers=analyzers,
    )
    return sim


if __name__ == '__main__':
    sim = make_sim(seed=1, verbose=1/10)
    sim.run()
    df = sim.to_df(resample='year', use_years=True, sep='.')
    print(df[['time', 'n_alive', 'hiv.prevalence', 'hiv.new_infections', 'hiv.n_on_art']].iloc[::5].to_string())
