"""Analyzers for the Zimbabwe model: counts by sex and 5-year age band, 0-100.

From hiv_shocks_cea/model_v4/analyzers.py (Eswatini, Starsim 4): stocks are
recorded at the start of each step (averaged over a year when resampled) and
new infections at the end of it. Prevalence, incidence, the 90-90-90 and
circumcision coverage for any survey's age range are built from these counts
in targets.py, so one pair of analyzers serves every target and dashboard.
"""

import starsim as ss

AGE_BINS = [(a, a + 5) for a in range(0, 100, 5)]


class PopByAgeSex(ss.Analyzer):
    """Alive and infected (stocks) and new infections (a flow), by sex and 5-year age band."""

    def __init__(self, *args, name='popagesex', **kwargs):
        super().__init__(*args, **kwargs)
        self.name = name

    def init_results(self):
        super().init_results()
        res = []
        for sex in ('f', 'm'):
            for lo, hi in AGE_BINS:
                res.append(ss.Result(f'n_alive_{sex}_{lo}_{hi}', dtype=int, kind='stock', summarize_by='mean'))
                res.append(ss.Result(f'n_infected_{sex}_{lo}_{hi}', dtype=int, kind='stock', summarize_by='mean'))
                res.append(ss.Result(f'new_infections_{sex}_{lo}_{hi}', dtype=int, kind='flow'))
        self.define_results(*res)

    def record_states(self):
        super().record_states()
        ppl, hiv = self.sim.people, self.sim.diseases.hiv
        r, ti = self.results, self.ti
        for sex, sex_bool in (('f', ppl.female), ('m', ppl.male)):
            for lo, hi in AGE_BINS:
                in_bin = ppl.alive & sex_bool & (ppl.age >= lo) & (ppl.age < hi)
                r[f'n_alive_{sex}_{lo}_{hi}'][ti] = in_bin.count()
                r[f'n_infected_{sex}_{lo}_{hi}'][ti] = (in_bin & hiv.infected).count()

    def record_events(self):
        super().record_events()
        ppl, hiv = self.sim.people, self.sim.diseases.hiv
        r, ti = self.results, self.ti
        for sex, sex_bool in (('f', ppl.female), ('m', ppl.male)):
            for lo, hi in AGE_BINS:
                in_bin = ppl.alive & sex_bool & (ppl.age >= lo) & (ppl.age < hi)
                r[f'new_infections_{sex}_{lo}_{hi}'][ti] = (in_bin & (hiv.ti_infected == ti)).count()


class CascadeByAgeSex(ss.Analyzer):
    """PLHIV, diagnosed, on ART, suppressed, and (men) medically and traditionally circumcised, by sex and 5-year age band."""

    STEMS = ('n_infected', 'n_diagnosed', 'n_on_art', 'n_effective_art', 'n_circ_medical', 'n_circ_traditional')

    def __init__(self, *args, name='cascadeagesex', **kwargs):
        super().__init__(*args, **kwargs)
        self.name = name

    def init_results(self):
        super().init_results()
        self.define_results(*[
            ss.Result(f'{stem}_{sex}_{lo}_{hi}', dtype=int, kind='stock', summarize_by='mean')
            for sex in ('f', 'm') for lo, hi in AGE_BINS for stem in self.STEMS])

    def record_states(self):
        super().record_states()
        ppl, hiv = self.sim.people, self.sim.diseases.hiv
        r, ti = self.results, self.ti
        circ_med = hiv.circumcised & ~hiv.circ_traditional
        circ_trad = hiv.circumcised & hiv.circ_traditional
        for sex, sex_bool in (('f', ppl.female), ('m', ppl.male)):
            for lo, hi in AGE_BINS:
                in_bin = ppl.alive & sex_bool & (ppl.age >= lo) & (ppl.age < hi)
                r[f'n_infected_{sex}_{lo}_{hi}'][ti] = (in_bin & hiv.infected).count()
                r[f'n_diagnosed_{sex}_{lo}_{hi}'][ti] = (in_bin & hiv.diagnosed).count()
                r[f'n_on_art_{sex}_{lo}_{hi}'][ti] = (in_bin & hiv.on_art).count()
                r[f'n_effective_art_{sex}_{lo}_{hi}'][ti] = (in_bin & hiv.on_effective_art).count()
                r[f'n_circ_medical_{sex}_{lo}_{hi}'][ti] = (in_bin & circ_med).count()
                r[f'n_circ_traditional_{sex}_{lo}_{hi}'][ti] = (in_bin & circ_trad).count()
