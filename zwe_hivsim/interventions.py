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
import sciris as sc
import starsim as ss
import stisim as sti
from stisim.interventions.utils import top_n_by

DATA = Path(__file__).resolve().parent / 'data'

# The 2025 changes, as multipliers on each programme input from CHANGE_YEAR on.
# From the amfAR PEPFAR 2025 factsheet for Zimbabwe (2024 -> 2025):
#   prep:    PrEP initiations, -28% over all facility categories (-34.0k at
#            continuous facilities, -27%; -73, -25% intermittent; -3.2k, -73%
#            dropped; +148 new).
#   vmmc:    -100%, the reported fall in PEPFAR VMMCs (project README, goal
#            1.2.1). PEPFAR stopped collecting VMMC data in 2025 while VMMC
#            expenditure fell 48% (-$7.6M), so 0.52 is the alternative.
#   testing: -9%, the fall in new diagnoses (-5.0k of 57,305: -2.4k at
#            continuous facilities, -2.4k community, -0.3k dropped). Tests
#            performed rose 2%, so it is the yield (targeted, community
#            testing) that fell; the model represents this as less testing of
#            undiagnosed people.
#   art_link:   -8%, the fall in new ART initiations; multiplies linkage of
#               the newly diagnosed and of pre-ART patients (ARTCascade).
#   art_return: -30%, the fall in returns to treatment; multiplies the return
#               of people who stopped ART. (TX_CURR Q4 2024 -> Q4 2025 barely
#               moved, 1,214,535 -> 1,211,326, which the dashboards show.)
# Not represented: early infant testing (-18%; the model has no infant
# testing), ANC (-2% HIV-positive pregnant women seen), and prevention
# programmes without a model counterpart (condom programming, DREAMS-type
# socio-economic support, key population outreach).
CHANGE_YEAR = 2025
SCENARIOS = {
    'baseline': dict(),
    'baseline_2025': dict(prep=0.716, vmmc=0.0, testing=0.913, art_link=0.92, art_return=0.70),
}


def scenario_multiplier(changes, key, years):
    """Multiplier on input `key` in each of `years`: 1 before CHANGE_YEAR, changes[key] after."""
    years = np.asarray(years, dtype=float)
    return np.where(years >= CHANGE_YEAR, changes.get(key, 1.0), 1.0)


def logistic(t, lo, hi, mid, rate):
    """EMOD's HIVSigmoidByYearAndSexDiagnostic: lo + (hi - lo) / (1 + exp(-rate (t - mid)))."""
    return lo + (hi - lo) / (1 + np.exp(-rate * (np.asarray(t, dtype=float) - mid)))


# %% Testing

def testing_curves(pars, changes):
    """Years, and annual general-population (women's) and symptomatic test probabilities (see make_testing)."""
    years = np.arange(1990, 2041, 0.25)
    boost = np.where(years >= 2016.5, pars['test_boost_2016'], 1.0)
    mult = scenario_multiplier(changes, 'testing', years)
    gp = logistic(years, 0, pars['test_max'], pars['test_mid'], 1.0) * boost * mult
    sym = logistic(years, 0.25, 0.55, 2000, 0.5)
    sym = np.where(years >= 2016.5, 1 - (1 - sym) * 0.5, sym) * mult
    return years, gp, sym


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
    years, gp, sym = testing_curves(pars, changes)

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

class ARTCascade(sti.ART):
    """EMOD's care cascade after diagnosis: staging, linkage, pre-ART, ART, dropout and re-engagement.

    No coverage target: the number on ART is an output, as in EMOD, where it
    is a calibration target (ingest form Obs-OnART) and not an input. Each
    step, in order (EMOD campaign_ZWE_MIHPSA_2023.json event names in quotes):

    1. Dropout. Time on ART is exponential, mean 20 years (hiv.dur_on_art;
       "OnART: state 2", 7,300 days). Of those who stop, 25% are lost for good
       and 75% return to testing ("OnART: state 4"). From 2016 the lost go
       straight back on ART ("Consider not lost forever (after 2016?)"), and
       from mid-2016 half of the others do ("Consider not dropping").
    2. The newly diagnosed. Before mid-2016: 90% proceed to staging
       ("ARTStaging: state 1"); if eligible they link to ART with probability
       0.95 / (1 + exp(-(t - 2004))) ("LinkingToART"), if not to pre-ART with
       0.757 -> 0.959, mid 2006.8 ("LinkingToPreART"). Those who do neither
       return to testing. From mid-2016 all start at once ("Consider
       immediate ART (after 2016?)").
    3. Pre-ART. `preart_ltfu` (EMOD 25%) lost to follow-up every 182 days, back
       to testing ("OnPreART: state 1"); start ART once eligible ("OnPreART: state 4").
    4. Back in testing: diagnosed people not on ART who are not lost for good
       or in pre-ART are retested at the general-population test rate for
       their sex (`retest`; EMOD sends them back into the HCT uptake loop),
       times `rel_retest` before mid-2016 (EMOD 1), then staged and linked as in 2.

    Eligibility ("ARTStaging: state 4/6", HIVARTStagingByCD4Diagnostic): CD4
    below 200 from 2002, 350 from 2010, 500 from 2013; pregnant women from
    2013; children under 5, and under 15 from 2013; everyone from 2016.

    EMOD's delay to initiation (Weibull, ~2 months for 90%) is left out. From
    CHANGE_YEAR, linkage of the newly diagnosed and of pre-ART patients is
    multiplied by `link_mult`, and the return of people who stopped ART by
    `return_mult` (the scenario's 'art_link' and 'art_return').

    Args:
        retest (tuple): (years, annual test probability for women, for men)
        preart_ltfu (float): probability of loss to follow-up from pre-ART per 182 days
        rel_retest (float): multiplier on the retest rate of diagnosed people out of care, before mid-2016
        link_mult, return_mult (float): scenario multipliers from CHANGE_YEAR
    """
    CD4_THRESHOLDS = ((2002, 200), (2010, 350), (2013, 500))

    def __init__(self, retest, preart_ltfu=0.25, rel_retest=1.0, link_mult=1.0, return_mult=1.0, **kwargs):
        super().__init__(art_initiation=ss.bernoulli(p=1.0), **kwargs)  # This class decides who starts
        self.define_pars(**{f'u_{k}': ss.random() for k in ('drop', 'back', 'dx', 'ltfu', 'pre', 'retest')})
        self.define_states(
            ss.BoolState('lost', label='Lost to care for good'),
            ss.BoolState('in_preart', label='In pre-ART care'),
        )
        self.retest = retest
        self.preart_ltfu = preart_ltfu
        self.rel_retest = rel_retest
        self.link_mult = link_mult
        self.return_mult = return_mult
        return

    @staticmethod
    def pick(dist, uids, p):
        """The uids whose uniform draw from `dist` is below p (a scalar or one value per uid)."""
        if len(uids) == 0:
            return uids
        return uids[dist.rvs(uids) < p]

    def eligible(self, year):
        """Who is eligible for ART in `year` (EMOD's CD4, pregnancy and age criteria)."""
        sim, hiv = self.sim, self.sim.diseases.hiv
        if year >= 2016:
            return sim.people.alive
        thr = 200
        for y, v in self.CD4_THRESHOLDS:
            if year >= y:
                thr = v
        age = sim.people.age
        elig = (hiv.cd4 < thr) | (age < (15 if year >= 2013 else 5))
        if year >= 2013:
            elig = elig | sim.demographics.pregnancy.P
        return elig

    def step(self):
        sim, hiv = self.sim, self.sim.diseases.hiv
        year = self.t.now('year')
        after = year >= CHANGE_YEAR
        link_mult = self.link_mult if after else 1.0
        return_mult = self.return_mult if after else 1.0
        treat_all = year >= 2016.5
        p_link = float(logistic(year, 0, 0.95, 2004, 1))
        p_preart = float(logistic(year, 0.7572, 0.9591, 2006.83, 1))
        elig = self.eligible(year)
        starting = []

        # 1. Dropout, and immediate return from 2016
        stopping = (hiv.on_art & (hiv.ti_stop_art <= self.ti)).uids
        if len(stopping):
            hiv.stop_art(stopping)
            lost_branch = self.pars.u_drop.rvs(stopping) < 0.25
            u = self.pars.u_back.rvs(stopping)
            back = ((lost_branch & (u < return_mult) & (year >= 2016))
                    | (~lost_branch & (u < 0.5 * return_mult) & treat_all))
            if year < 2016:
                self.lost[stopping[lost_branch]] = True
            starting.append(stopping[back])

        # 2. The newly diagnosed (HIVTest scheduled them to start this step; this class decides instead)
        newly = ((hiv.ti_diagnosed == self.ti) & ~hiv.on_art).uids
        hiv.ti_art[newly] = np.nan
        if treat_all:
            starting.append(self.pick(self.pars.u_dx, newly, link_mult))
        elif len(newly):
            u = self.pars.u_dx.rvs(newly)
            e = elig[newly]
            starting.append(newly[e & (u < 0.9 * p_link * link_mult)])
            self.in_preart[newly[~e & (u < 0.9 * p_preart)]] = True

        # 3. Pre-ART: loss to follow-up, and starting once eligible
        pre = (self.in_preart & hiv.diagnosed & ~hiv.on_art).uids
        ltfu = self.pick(self.pars.u_ltfu, pre, 1 - (1 - self.preart_ltfu) ** (self.t.dt_year / 0.5))
        self.in_preart[ltfu] = False
        pre = pre.remove(ltfu)
        start_pre = self.pick(self.pars.u_pre, pre[elig[pre]], link_mult)
        self.in_preart[start_pre] = False
        starting.append(start_pre)

        # 4. Back in testing: retested at the general-population rate, then staged and linked
        handled = np.concatenate([newly, stopping, pre])
        pool = (hiv.diagnosed & ~hiv.on_art & ~self.lost & ~self.in_preart).uids
        pool = pool[~np.isin(pool, handled)]
        if len(pool):
            yrs, p_f, p_m = self.retest
            annual = np.where(sim.people.female[pool], np.interp(year, yrs, p_f), np.interp(year, yrs, p_m))
            p_test = 1 - (1 - annual) ** self.t.dt_year
            if not treat_all:
                p_test = np.minimum(p_test * self.rel_retest, 1.0)
            mult = np.where(hiv.art_naive[pool], link_mult, return_mult)
            u = self.pars.u_retest.rvs(pool)
            if treat_all:
                starting.append(pool[u < p_test * mult])
            else:
                e = elig[pool]
                starting.append(pool[e & (u < p_test * 0.9 * p_link * mult)])
                self.in_preart[pool[~e & (u < p_test * 0.9 * p_preart)]] = True

        starting = ss.uids(np.unique(np.concatenate(starting))) if starting else ss.uids()
        self.in_preart[starting] = False
        hiv.ti_art[starting] = self.ti  # sti.ART.step starts everyone scheduled for this step
        return super().step()


def make_art(pars, changes, use_zimphia2020=False):
    """ART from EMOD's cascade (ARTCascade), with viral suppression among those on ART.

    Viral suppression (a stock target, re-applied each step): an assumed 80%
    when ART began, rising to ZIMPHIA 2015-16 (Table 10.3.B, ages 15-64: men
    82.5%, women 87.0%) and held flat after. ZIMPHIA 2020 (Table 9.1.B: 89.0%,
    91.0%) is the hold-out, so it is not an input unless use_zimphia2020=True.
    """
    years, gp, _ = testing_curves(pars, changes)
    vls_points = {2004: (0.80, 0.80), 2016.2: (0.825, 0.870)}
    if use_zimphia2020:
        vls_points[2020.1] = (0.890, 0.910)
    vls = pd.DataFrame([dict(Year=y, AgeBin='[0,100)', Gender=g, p_vls=v)
                        for y, (m, f) in vls_points.items() for g, v in (('m', m), ('f', f))])
    return ARTCascade(retest=(years, np.clip(gp, 0, 1), np.clip(gp * pars['rel_test_m'], 0, 1)),
                      preart_ltfu=pars['preart_ltfu'], rel_retest=pars['rel_retest'],
                      link_mult=changes.get('art_link', 1.0), return_mult=changes.get('art_return', 1.0),
                      vls_coverage=vls)


# %% VMMC

class AnnualVMMC(ss.Intervention):
    """Programme VMMC by number of procedures per year and client age, plus traditional circumcision.

    sti.VMMC targets a number (or share) circumcised, a stock. The EMOD campaign
    (NChooser "program VMMCs") and PEPFAR report procedures per year, a flow,
    so this circumcises a given number per year instead, like EMOD. Each year's
    count (national, divided by pop_scale) is split across 5-year age bands by
    that year's client age distribution (make_data.vmmc_age_shares: MoHCC
    2009-2014, PEPFAR 2018-2021) and spread evenly over the year's steps; within
    a band, uncircumcised HIV-negative males are chosen by a per-agent
    willingness, drawn once. EMOD's campaign used ages 10-24 (its
    Age_Ranges_Years Max 25), a known error in that model (project README goal
    1.1.9); a flat 10-49 range, tried next, spread procedures evenly by age,
    where Zimbabwe's clients were mostly 10-19 (until the 2020 minimum age of 15).

    Traditional circumcision: each male is circumcised traditionally with
    probability p_traditional, decided once when he enters the model (EMOD: at
    birth, p = 0.103; ZIMPHIA reports 2-4% non-medical circumcision among men
    15-49, so the default here is 0.03).

    Args:
        annual_n (dict): {year: national VMMC procedures}; years absent get none
        age_shares (DataFrame): year, age_low (5-year bands), share; years absent take the nearest
        p_traditional (float): lifetime probability of traditional circumcision
    """

    def __init__(self, annual_n, age_shares, p_traditional=0.03, **kwargs):
        super().__init__(name=kwargs.pop('name', 'vmmc'), **kwargs)
        self.define_pars(p_traditional=ss.bernoulli(p=p_traditional))
        self.define_states(
            ss.FloatArr('willingness', default=ss.random()),
            ss.BoolState('trad_assessed', label='Assessed for traditional circumcision'),
        )
        self.annual_n = {int(y): float(n) for y, n in annual_n.items()}
        self.shares = age_shares.pivot(index='year', columns='age_low', values='share').sort_index()
        self.bands = self.shares.columns.values.astype(float)
        self._carry = np.zeros(len(self.bands))
        return

    def init_results(self):
        super().init_results()
        self.define_results(
            ss.Result('new_vmmc', dtype=int, kind='flow', label='VMMC procedures'),
            ss.Result('unmet_vmmc', dtype=int, kind='flow', label='VMMC procedures with no eligible male in the age band'),
        )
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

        # Programme VMMC, band by band
        year = int(np.floor(self.t.now('year') + 1e-9))
        share = self.shares.iloc[sc.findnearest(self.shares.index.values, year)].values
        n_float = self.annual_n.get(year, 0.0) / sim.pop_scale * sim.t.dt_year * share + self._carry
        n_want = n_float.astype(int)
        self._carry = n_float - n_want
        n_new = n_unmet = 0
        if n_want.any():
            elig = (ppl.male & ppl.alive & ~hiv.circumcised & ~hiv.infected).uids
            age = ppl.age[elig]
            for lo, n in zip(self.bands, n_want):
                if n == 0:
                    continue
                in_band = elig[(age >= lo) & (age < lo + 5)]
                new = top_n_by(in_band, self.willingness[in_band], n)
                hiv.circumcise(new)
                n_new += len(new)
                n_unmet += n - len(new)
        self.results['new_vmmc'][self.ti] = n_new
        self.results['unmet_vmmc'][self.ti] = n_unmet
        return


def make_vmmc(changes):
    d = pd.read_csv(f'{DATA}/vmmc_annual.csv')
    annual = dict(zip(d.year, d.n_vmmc))
    for y in range(d.year.max() + 1, 2041):  # Baseline: hold the last year's count
        annual[y] = annual[d.year.max()]
    annual = {y: n * float(scenario_multiplier(changes, 'vmmc', [y])[0]) for y, n in annual.items()}
    return AnnualVMMC(annual, age_shares=pd.read_csv(f'{DATA}/vmmc_age_shares.csv'))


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
        make_art(pars, changes, use_zimphia2020=use_zimphia2020),
        PMTCT(),
        make_vmmc(changes),
        make_prep(changes),
    ]
