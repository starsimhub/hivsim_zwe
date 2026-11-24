"""Zimbabwe interventions: HIV testing, ART, viral suppression, VMMC, PrEP and PMTCT.

The EMOD model's care cascade (campaign_ZWE_MIHPSA_2023.json, ~70 events) is a
state machine: HCT uptake at and after debut, a testing loop, ART staging by
CD4 count and WHO stage, linkage, pre-ART, ART, dropout and re-engagement.
HIVsim has no such state machine, so the port keeps EMOD's *inputs* where they
are data (testing ramps, ANC uptake, VMMC and PrEP counts, PMTCT timing) and
replaces the staging/linkage chain with the number of people on ART, which is
forced from programme data (EMOD calibrated to these same counts). Diagnosis,
and so the 90-90-90 and the split of ART between the sexes, is an output.

Scenarios (see SCENARIOS) scale the programme inputs from 2025 onward:
'baseline' continues pre-2025 trends; 'baseline_2025' applies the 2024 -> 2025
changes in PEPFAR-supported services reported in the amfAR factsheet.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import starsim as ss
import stisim as sti
from stisim.interventions.utils import top_n_by

DATA = Path(__file__).resolve().parent / 'data'

# The 2025 changes, as multipliers on each programme input from CHANGE_YEAR on.
# From the amfAR PEPFAR 2025 factsheet for Zimbabwe (2024 -> 2025):
#   prep:    PrEP initiations, -28% over all facility categories (-34.0k at
#            continuous facilities, -27%; -73, -25% intermittent; -3.2k, -73%
#            dropped; +148 new).
#   vmmc:    -48%, from PEPFAR VMMC expenditure (-$7.6M, -48%). The reported
#            VMMCs fell 100%, but PEPFAR stopped collecting VMMC data in 2025
#            while some funding continued, so the reported drop is partly a
#            reporting artefact. Set to 0 for the reported -100%.
#   testing: -9%, the fall in new diagnoses (-5.0k of 57,305: -2.4k at
#            continuous facilities, -2.4k community, -0.3k dropped). Tests
#            performed rose 2%, so it is the yield (targeted, community
#            testing) that fell; the model represents this as less testing of
#            undiagnosed people.
#   art:     -0.3%, the change in TX_CURR Q4 2024 -> Q4 2025 (1,214,535 ->
#            1,211,326), applied to the proportion on ART from 2026 (the end of
#            2025). New initiations fell 8% and returns to treatment 30%, but
#            the number on treatment barely moved.
# Not represented: early infant testing (-18%; the model has no infant
# testing), ANC (-2% HIV-positive pregnant women seen), and prevention
# programmes without a model counterpart (condom programming, DREAMS-type
# socio-economic support, key population outreach).
CHANGE_YEAR = 2025
SCENARIOS = {
    'baseline': dict(),
    'baseline_2025': dict(prep=0.716, vmmc=0.52, testing=0.913, art=0.997),
}


def scenario_multiplier(changes, key, years):
    """Multiplier on input `key` in each of `years`: 1 before CHANGE_YEAR, changes[key] after."""
    years = np.asarray(years, dtype=float)
    return np.where(years >= CHANGE_YEAR, changes.get(key, 1.0), 1.0)


def logistic(t, lo, hi, mid, rate):
    """EMOD's HIVSigmoidByYearAndSexDiagnostic: lo + (hi - lo) / (1 + exp(-rate (t - mid)))."""
    return lo + (hi - lo) / (1 + np.exp(-rate * (np.asarray(t, dtype=float) - mid)))


# %% Testing

def make_testing(pars, changes):
    """General-population, symptomatic and ANC testing, from the EMOD campaign's ramps.

    General population (EMOD "HCTUptakePostDebut", then the HCT testing loop):
      annual test probability for undiagnosed, sexually active people 15+,
      test_max / (1 + exp(-(t - test_mid))), from 1990. EMOD's calibrated
      uptake (HCT Uptake Post Debut Max 0.5, Mid 2010.4, rate 1) is the
      starting point. Men test at rel_test_m times women's rate (EMOD used
      Female_Multiplier 1; women's extra testing came from ANC). From 2016.5
      ("Consider increased testing uptake (after 2016?)", Treat All) testing
      is multiplied by test_boost_2016.
    Symptomatic (EMOD "TestingOnSymptomatic", presentation probability
      0.25 -> 0.55, mid 2000, rate 0.5): annual probability for undiagnosed
      people of any age with a CD4 count below 200. From 2016.5 non-presenters
      get a second chance at 0.5 ("Consider increased symptomatic presentation").
    ANC (EMOD "ANC/PMTCT: Uptake of Diagnostic Testing at ANC": max 0.915, mid
      2006, rate 0.7136, per pregnancy): pregnant women in their first 13 weeks.
    """
    years = np.arange(1990, 2041, 0.25)
    boost = np.where(years >= 2016.5, pars['test_boost_2016'], 1.0)
    mult = scenario_multiplier(changes, 'testing', years)
    gp = logistic(years, 0, pars['test_max'], pars['test_mid'], 1.0) * boost * mult
    sym = logistic(years, 0.25, 0.55, 2000, 0.5)
    sym = np.where(years >= 2016.5, 1 - (1 - sym) * 0.5, sym) * mult

    def undiagnosed(sim):
        return ~sim.diseases.hiv.diagnosed & ~sim.diseases.hiv.on_art

    def gp_elig(sex):
        def elig(sim):
            ppl = sim.people
            sex_bool = ppl.female if sex == 'f' else ppl.male
            return undiagnosed(sim) & sex_bool & (ppl.age >= 15) & sim.networks.structuredsexual.over_debut
        return elig

    tests = [sti.HIVTest(years=years, test_prob_data=np.clip(gp * rel, 0, 1), name=f'testing_{s}',
                         eligibility=gp_elig(s), label=f'General population testing ({s})')
             for s, rel in (('f', 1.0), ('m', pars['rel_test_m']))]

    tests.append(sti.HIVTest(years=years, test_prob_data=np.clip(sym, 0, 1), name='testing_symptomatic',
                             eligibility=lambda sim: undiagnosed(sim) & (sim.diseases.hiv.cd4 < 200),
                             label='Symptomatic testing (CD4 < 200)'))

    # ANC: per-pregnancy coverage P spread over the ~3 monthly steps of the first trimester
    anc_cov = logistic(years, 0, 0.915, 2006, 0.7136)
    def anc_elig(sim):
        preg = sim.demographics.pregnancy
        return preg.P & (preg.P.time_in < ss.weeks(13)) & ~sim.diseases.hiv.diagnosed
    tests.append(sti.HIVTest(years=years, test_prob_data=1 - (1 - anc_cov) ** (1 / 3), dt_scale=False,
                             name='testing_anc', eligibility=anc_elig, label='ANC testing'))
    return tests


# %% ART and viral suppression

class ARTHoldCoverage(sti.ART):
    """sti.ART forced to numbers on ART until `hold_year`, then holding the proportion of PLHIV on ART.

    At `hold_year` the model's own coverage (on ART / PLHIV) is recorded and
    held from then on, times `multiplier`. Switching to a fixed proportion
    instead (e.g. 94%) would make ART jump whenever the model's PLHIV differs
    from the real ~1.3 million; holding the model's own value keeps it
    continuous.
    """

    def __init__(self, hold_year, multiplier=1.0, **kwargs):
        super().__init__(**kwargs)
        self.hold_year = hold_year
        self.multiplier = multiplier
        self.p_held = None
        return

    def step(self):
        if self.p_held is None and self.t.now('year') >= self.hold_year:
            hiv = self.sim.diseases.hiv
            self.p_held = hiv.on_art.count() / max(hiv.infected.count(), 1)
            n = len(self.coverage)
            self.coverage = self.coverage.copy()
            self.coverage[self.ti:] = min(self.p_held * self.multiplier, 1.0)
            self.coverage_format = np.array(['n'] * self.ti + ['p'] * (n - self.ti))
        return super().step()


def make_art(changes, use_zimphia2020=False):
    """Number on ART (data/n_art.csv, to the end of 2024), then the proportion of PLHIV on ART held.

    data/n_art.csv's last point is 1 January 2025 (TX_CURR Q4 2024). That
    number is held through 2025; from 2026 the model's own proportion of PLHIV
    on ART at that point is held (ARTHoldCoverage), times the scenario's 'art'
    multiplier.

    sti.ART fills the target from diagnosed people, lowest CD4 count first, so
    pre-2016 CD4 eligibility is respected implicitly. 90% of the diagnosed are
    willing to start (EMOD ARTStaging state 1: 90% link, 10% lost).

    Viral suppression among those on ART (a stock target, re-applied each
    step): an assumed 80% when ART began, rising to ZIMPHIA 2015-16 (Table
    10.3.B, ages 15-64: men 82.5%, women 87.0%) and held flat after. ZIMPHIA
    2020 (Table 9.1.B: 89.0%, 91.0%) is the hold-out, so it is not an input
    unless use_zimphia2020=True.
    """
    n = pd.read_csv(DATA / 'n_art.csv').set_index('year')[['n_art']]
    hold_year = n.index.max() + 1

    vls_points = {2004: (0.80, 0.80), 2016.2: (0.825, 0.870)}
    if use_zimphia2020:
        vls_points[2020.1] = (0.890, 0.910)
    vls = pd.DataFrame([dict(Year=y, AgeBin='[0,100)', Gender=g, p_vls=v)
                        for y, (m, f) in vls_points.items() for g, v in (('m', m), ('f', f))])
    return ARTHoldCoverage(hold_year=hold_year, multiplier=float(scenario_multiplier(changes, 'art', [hold_year])[0]),
                           coverage=n, vls_coverage=vls, art_initiation=ss.bernoulli(p=0.9))


# %% VMMC

class AnnualVMMC(ss.Intervention):
    """Programme VMMC by number of procedures per year, plus traditional circumcision.

    sti.VMMC targets a number (or share) circumcised, a stock. The EMOD campaign
    (NChooser "program VMMCs") and PEPFAR report procedures per year, a flow,
    so this circumcises a given number per year instead, like EMOD: each year's
    count (national, divided by pop_scale) is spread evenly over its steps, to
    uncircumcised HIV-negative males aged 10-24, chosen at random (by a
    per-agent willingness, drawn once).

    Traditional circumcision: each male is circumcised traditionally with
    probability p_traditional, decided once when he enters the model (EMOD: at
    birth, p = 0.103; ZIMPHIA reports 2-4% non-medical circumcision among men
    15-49, so the default here is 0.03).

    Args:
        annual_n (dict): {year: national VMMC procedures}; years absent get none
        age_range (tuple): eligible ages [lo, hi)
        p_traditional (float): lifetime probability of traditional circumcision
    """

    def __init__(self, annual_n, age_range=(10, 25), p_traditional=0.03, **kwargs):
        super().__init__(name=kwargs.pop('name', 'vmmc'), **kwargs)
        self.define_pars(p_traditional=ss.bernoulli(p=p_traditional))
        self.define_states(
            ss.FloatArr('willingness', default=ss.random()),
            ss.BoolState('trad_assessed', label='Assessed for traditional circumcision'),
        )
        self.annual_n = {int(y): float(n) for y, n in annual_n.items()}
        self.age_range = age_range
        self._carry = 0.0
        return

    def init_results(self):
        super().init_results()
        self.define_results(ss.Result('new_vmmc', dtype=int, kind='flow', label='VMMC procedures'))
        return

    def step(self):
        sim = self.sim
        ppl, hiv = sim.people, sim.diseases.hiv

        # Traditional circumcision: one draw per male, the first step he is alive
        new_males = (ppl.male & ppl.alive & ~self.trad_assessed).uids
        if len(new_males):
            self.trad_assessed[new_males] = True
            trad = self.pars.p_traditional.filter(new_males)
            if len(trad):
                hiv.circumcise(trad, traditional=True)

        # Programme VMMC
        year = int(np.floor(self.t.now('year') + 1e-9))
        n_float = self.annual_n.get(year, 0.0) / sim.pop_scale * sim.t.dt_year + self._carry
        n_want = int(n_float)
        self._carry = n_float - n_want
        n_new = 0
        if n_want > 0:
            lo, hi = self.age_range
            elig = (ppl.male & ppl.alive & (ppl.age >= lo) & (ppl.age < hi) & ~hiv.circumcised & ~hiv.infected).uids
            if len(elig):
                new = top_n_by(elig, self.willingness[elig], n_want)
                hiv.circumcise(new)
                n_new = len(new)
        self.results['new_vmmc'][self.ti] = n_new
        return


def make_vmmc(changes):
    d = pd.read_csv(f'{DATA}/vmmc_annual.csv')
    annual = dict(zip(d.year, d.n_vmmc))
    for y in range(d.year.max() + 1, 2041):  # Baseline: hold the last year's count
        annual[y] = annual[d.year.max()]
    annual = {y: n * float(scenario_multiplier(changes, 'vmmc', [y])[0]) for y, n in annual.items()}
    return AnnualVMMC(annual)


# %% PrEP

def prep_priority(sim):
    """Who is offered PrEP: sexually active HIV-negative people 15+ who are any of
    adolescent girls and young women (15-24), female sex workers, clients of
    sex workers, or people with more than one current partner.

    EMOD's campaign targeted high-risk women aged 15-24 only. Zimbabwe's
    programme, and the PEPFAR counts used from 2021, also cover key and
    priority populations, so they are included here.
    """
    net, ppl = sim.networks.structuredsexual, sim.people
    active = ppl.alive & net.over_debut & (ppl.age >= 15)
    agyw = ppl.female & (ppl.age < 25)
    return (active & (agyw | net.fsw | net.client | (net.partners > 1))).uids


class PrepInitiations(sti.Prep):
    """PrEP by number of initiations per year (a flow), not a number on PrEP.

    From hiv_shocks_cea/model_v4/prep_initiations.py (Eswatini): each year's
    national count is divided by pop_scale and spread over its steps; people on
    PrEP or HIV-positive are never initiated; within the eligible pool people
    are picked by sti.Prep's per-agent willingness.
    """

    def __init__(self, annual_n, **kwargs):
        super().__init__(coverage=0, **kwargs)  # coverage=0 stops sti.Prep's built-in FSW ramp
        self.annual_n = {int(y): float(n) for y, n in annual_n.items()}
        self._carry = 0.0
        return

    def step(self):
        sim = self.sim
        hiv = sim.diseases.hiv
        expiring = hiv.on_prep & (hiv.prep_source == self._source_id) & (hiv.ti_prep_stop <= self.ti)
        if expiring.any():
            hiv.stop_prep(expiring.uids)

        year = int(np.floor(self.t.now('year') + 1e-9))
        n_float = self.annual_n.get(year, 0.0) / sim.pop_scale * sim.t.dt_year + self._carry
        n_want = int(n_float)
        self._carry = n_float - n_want
        n_new = 0
        if n_want > 0:
            elig = self.eligibility(sim)
            candidates = elig[~hiv.infected[elig] & ~hiv.on_prep[elig]]
            if len(candidates):
                new = top_n_by(candidates, self.willingness[candidates], n_want)
                n_new = len(hiv.start_prep(new, eff=self.pars.prep_eff, dur=self.pars.prep_dur,
                                           source_id=self._source_id, adh=self.pars.prep_adh))
        self.results['new_prep'][self.ti] = n_new
        self.results['n_on_prep'][self.ti] = (hiv.on_prep & (hiv.prep_source == self._source_id)).count()
        return


def make_prep(changes):
    """Oral PrEP: 73% efficacy (EMOD's value, Partners PrEP, Truvada); 6-month courses.

    EMOD gave 90 days of protection per initiation. With ~130,000 initiations
    in 2024, PEPFAR reported 72,473 people on PrEP at the end of 2024, i.e. an
    average of a little over 6 months per initiation, which is used here.
    """
    d = pd.read_csv(f'{DATA}/prep_initiations.csv')
    annual = dict(zip(d.year, d.n_prep))
    for y in range(d.year.max() + 1, 2041):
        annual[y] = annual[d.year.max()]
    annual = {y: n * float(scenario_multiplier(changes, 'prep', [y])[0]) for y, n in annual.items()}
    return PrepInitiations(annual, prep_eff=0.73, prep_dur=ss.months(6), prep_adh=1.0,
                           eligibility=prep_priority, name='prep')


# %% PMTCT

class PMTCT(ss.Intervention):
    """ARV prophylaxis for diagnosed pregnant women not on ART.

    From hiv_shocks_cea/model_v4/pmtct.py (Eswatini), with EMOD's Zimbabwe
    timing: the share of HIV-positive women found at ANC who get PMTCT follows
    EMOD's "ANC/PMTCT: Enter ART staging from PMTCT?" map (0.09 in 2000, 0.95 by
    2004, 1 from 2007). Efficacy moves from single-dose nevirapine (~47%,
    HIVNET 012) to combination regimens (96%, stisim's ART value) along EMOD's
    "Choose sdNVP or Combination" ramp (mid 2008.4, rate 1). Mothers on ART are
    protected by sti.ART instead.
    """
    YEARS = [1999, 2000, 2001, 2002, 2003, 2004, 2005, 2006, 2007]
    COVERAGE = [0.0, 0.09, 0.313, 0.42, 0.545, 0.95, 0.98, 0.99, 1.0]

    def __init__(self, **kwargs):
        super().__init__(name=kwargs.pop('name', 'pmtct'), **kwargs)
        self.define_pars(p_enroll=ss.bernoulli(p=0))
        self.define_states(
            ss.BoolState('enrolled', label='Enrolled in PMTCT this pregnancy'),
            ss.FloatArr('ti_drawn', label='ti_P of the pregnancy last drawn for'),
        )
        return

    def step(self):
        sim = self.sim
        hiv, preg = sim.diseases.hiv, sim.demographics.pregnancy
        self.enrolled[~preg.P] = False
        year = self.t.now('year')
        p = float(np.interp(year, self.YEARS, self.COVERAGE))
        eligible = preg.P & hiv.infected & hiv.diagnosed & ~hiv.on_art
        undrawn = eligible.uids[self.ti_drawn[eligible.uids] != preg.ti_P[eligible.uids]]
        if len(undrawn):
            self.ti_drawn[undrawn] = preg.ti_P[undrawn]
            if p > 0:
                self.pars.p_enroll.set(p=p)
                self.enrolled[self.pars.p_enroll.filter(undrawn)] = True
        protected = (self.enrolled & preg.P & ~hiv.on_art).uids
        if len(protected) and hasattr(sim.networks, 'prenatalnet'):
            efficacy = float(logistic(year, 0.47, 0.96, 2008.4, 1.0))
            unborn = sim.networks.prenatalnet.find_contacts(protected)
            hiv.rel_sus[ss.uids(unborn)] *= 1 - efficacy
        return


# %% All

def make_interventions(pars, scenario='baseline', use_zimphia2020=False):
    """The interventions, in order: testing before ART (so the newly diagnosed can start that step), PMTCT after ART."""
    changes = SCENARIOS[scenario]
    return make_testing(pars, changes) + [
        make_art(changes, use_zimphia2020=use_zimphia2020),
        PMTCT(),
        make_vmmc(changes),
        make_prep(changes),
    ]
