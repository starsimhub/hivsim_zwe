"""Calibration and validation dashboards: a series of PDFs from run_baseline.py's results.

    python dashboards.py              # reads results/, writes figures/
    python dashboards.py --quick      # reads results/quick/, writes figures/quick/

PDFs:
    00_summary.pdf                parameters, fit statistics, scenario definitions
    01_prevalence_adults.pdf      prevalence 15-49 by sex over time and at each survey; UNAIDS reference series
    02_prevalence_age_sex.pdf     age-prevalence curves at the 2005, 2010, 2015 and 2020 surveys
    03_cascade_909090.pdf         the conditional 90-90-90 by sex, over time and by age at each survey
    04_interventions.pdf          ART, VMMC and circumcision, PrEP, testing and diagnoses, incidence
    05_demography.pdf             population against UN WPP and the censuses
    06_incidence_age_sex.pdf      incidence and new infections by age and sex in 2005, 2010, 2015 and 2020

Model lines are the median over seeds with a band from the minimum to the maximum.
Survey points are filled when they are calibration targets and hollow when held
out (ZIMPHIA 2020) or only reported (the 90-90-90, circumcision).
"""

import argparse
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sciris as sc
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

import model
import targets as tg
from interventions import SCENARIOS, CHANGE_YEAR

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'

# Reference categorical palette (dataviz skill, light mode): colour = sex, line style = scenario
SEX_COLOR = {'f': '#2a78d6', 'm': '#eb6834', 'both': '#1baf7a'}
SEX_LABEL = {'f': 'Women', 'm': 'Men', 'both': 'Both sexes'}
SCEN_STYLE = {'baseline': '-', 'baseline_2025': '--'}
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e4e3df'
SURVEY_YEARS = {2005: ['DHS 2005-06'], 2010: ['DHS 2010-11'], 2015: ['DHS 2015', 'ZIMPHIA 2015-16'], 2020: ['ZIMPHIA 2020']}
SURVEY_MARKER = {'DHS 2005-06': 'o', 'DHS 2010-11': 'o', 'DHS 2015': 'o', 'ZIMPHIA 2015-16': 's', 'ZIMPHIA 2020': 's'}

plt.rcParams.update({
    'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.edgecolor': MUTED,
    'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.grid': True,
    'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
    'lines.linewidth': 2, 'legend.frameon': False, 'figure.facecolor': 'white',
})


# %% Helpers

class Results:
    """Annual results of every run, with per-seed quantities computed on demand."""

    def __init__(self, folder):
        self.annual = sc.loadobj(folder / 'annual.obj')
        self.compare = pd.read_csv(folder / 'compare.csv')
        self.scenarios = [s for s in SCENARIOS if s in set(self.annual.scenario)]
        self.seeds = sorted(set(self.annual.seed))

    def runs(self, scenario):
        a = self.annual[self.annual.scenario == scenario]
        return [a[a.seed == s].drop(columns=['scenario', 'seed']).reset_index(drop=True) for s in self.seeds]

    def series(self, scenario, func):
        """DataFrame (years x seeds) of func(run_df) -> Series by year."""
        return pd.concat([func(df) for df in self.runs(scenario)], axis=1)

    def at(self, scenario, func, t):
        """Array over seeds of func's value at time t."""
        return np.array([tg.at(func(df), t) for df in self.runs(scenario)])


def col(name):
    """Series by year of one result column."""
    return lambda df: df.set_index('time')[name]


def band(ax, s, color, ls='-', label=None, start=None, stop=None):
    """Median line and min-max band of a (years x seeds) DataFrame."""
    s = s.loc[(s.index >= (start or s.index.min())) & (s.index <= (stop or s.index.max()))]
    x = s.index.values + 0.5  # annual values are centred on mid-year
    ax.fill_between(x, s.min(axis=1), s.max(axis=1), color=color, alpha=0.18, lw=0)
    ax.plot(x, s.median(axis=1), color=color, ls=ls, label=label)


def scenario_lines(ax, res, func, color, label, start=1980, stop=2035):
    """Baseline over the whole period; baseline_2025 from CHANGE_YEAR - 1 (dashed)."""
    for scen in res.scenarios:
        s0 = start if scen == 'baseline' else CHANGE_YEAR - 1
        band(ax, res.series(scen, func), color, SCEN_STYLE[scen],
             label=f'{label}' if scen == 'baseline' else None, start=s0, stop=stop)


def data_point(ax, x, y, lb=None, ub=None, filled=True, marker='o', color=INK, label=None, ms=6):
    yerr = None if lb is None else [[y - lb], [ub - y]]
    ax.errorbar([x], [y], yerr=yerr, fmt=marker, ms=ms, color=color, mfc=color if filled else 'white',
                mec=color, ecolor=color, elinewidth=1, capsize=2, label=label, zorder=5)


def mark_change(ax):
    ax.axvline(CHANGE_YEAR, color=MUTED, lw=0.8, ls=':')


def pct(ax):
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))


def millions(ax):
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1e6:.1f}M' if v >= 1e6 else f'{v / 1e3:.0f}k'))


def scenario_legend_handles():
    return [Line2D([], [], color=MUTED, ls=SCEN_STYLE[s], label=s) for s in SCENARIOS]


def page(pdf, fig, title, note=None, uncalibrated=False):
    for ax in fig.axes:  # Whole years on time axes
        if ax.get_xlim()[0] > 1900:
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=8))
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.suptitle(title + ('   [UNCALIBRATED: starting values]' if uncalibrated else ''), fontsize=12,
                 fontweight='bold', x=0.01, ha='left', color='#a32020' if uncalibrated else INK)
    if note:
        width = int(fig.get_figwidth() * 17)  # Characters per line at 7 pt
        fig.text(0.01, 0.005, '\n'.join(textwrap.wrap(note, width)), fontsize=7, color=MUTED, va='bottom')
    pdf.savefig(fig)
    plt.close(fig)


# %% Pages

def summary(res, pdf, uncal):
    fig = plt.figure(figsize=(11, 8.5))
    pars = model.load_pars()
    lines = ['Parameters (calibrated: * )']
    for k, v in pars.items():
        lines.append(f"  {'*' if k in model.BOUNDS else ' '} {k:<16} {v:.4g}" + (f'   bounds {model.BOUNDS[k]}' if k in model.BOUNDS else ''))
    lines += ['', 'Fit (mean over seeds; loss weights from the EMOD ingest form)']
    for scen in res.scenarios:
        c = res.compare[res.compare.scenario == scen]
        tabs = [c[c.seed == s].reset_index(drop=True) for s in res.seeds]
        sc_ = tg.score(tg.mean_table(tabs))
        lines.append(f'  {scen}:')
        lines += [f'      {k:<22} {v:.4g}' if isinstance(v, float) else f'      {k:<22} {v}' for k, v in sc_.items()]
    lines += ['', 'Scenarios (multipliers on programme inputs from 2025; interventions.SCENARIOS)']
    lines += [f'  {k}: {v if v else "pre-2025 trends continue"}' for k, v in SCENARIOS.items()]
    lines += ['', f'Runs: {len(res.seeds)} seeds per scenario']
    fig.text(0.03, 0.95, '\n'.join(lines), family='monospace', fontsize=8, va='top', color=INK)
    page(pdf, fig, 'Zimbabwe HIVsim: summary', uncalibrated=uncal)


def prevalence_adults(res, pdf, uncal):
    p = tg.load('prevalence')
    # Page 1: prevalence 15-49 over time
    fig, ax = plt.subplots(figsize=(11, 8.5))
    for sex in ('f', 'm'):
        scenario_lines(ax, res, lambda df, s=sex: tg.prevalence(df, s, 15, 50), SEX_COLOR[sex], f'Model, {SEX_LABEL[sex].lower()}')
        for t in p[(p.sex == sex) & (p.age == '15-49')].itertuples():
            data_point(ax, t.year, t.prev, t.lb, t.ub, filled=not t.holdout, marker=SURVEY_MARKER[t.survey], color=SEX_COLOR[sex])
    mark_change(ax)
    pct(ax)
    ax.set(xlim=(1980, 2036), ylim=(0, None), ylabel='HIV prevalence, ages 15-49', xlabel='Year')
    h = ax.get_legend_handles_labels()[0] + scenario_legend_handles() + [
        Line2D([], [], marker='o', ls='', color=INK, label='DHS (target)'),
        Line2D([], [], marker='s', ls='', color=INK, label='ZIMPHIA 2015-16 (target)'),
        Line2D([], [], marker='s', ls='', color=INK, mfc='white', label='ZIMPHIA 2020 (hold-out)')]
    ax.legend(handles=h, loc='upper right')
    page(pdf, fig, 'Adult HIV prevalence (15-49) by sex', 'Survey points at fieldwork midpoints with 95% CIs (ZIMPHIA: binomial, design effect 2). '
         'Dotted line: 2025, from which baseline_2025 (dashed) applies the PEPFAR changes.', uncal)

    # Page 2: at each survey
    fig, axes = plt.subplots(1, 4, figsize=(11, 8.5), sharey=True)
    for ax, (yr, surveys) in zip(axes, SURVEY_YEARS.items()):
        for i, sex in enumerate(('f', 'm')):
            for j, sv in enumerate(surveys):
                t = p[(p.survey == sv) & (p.sex == sex) & (p.age == '15-49')]
                if not len(t):
                    continue
                t = t.iloc[0]
                x = i + 0.25 * (j - (len(surveys) - 1) / 2)
                m = res.at('baseline', lambda df, s=sex: tg.prevalence(df, s, 15, 50), t.year)
                ax.vlines(x - 0.06, m.min(), m.max(), color=SEX_COLOR[sex], lw=6, alpha=0.35)
                ax.plot(x - 0.06, np.median(m), '_', color=SEX_COLOR[sex], ms=14, mew=2)
                data_point(ax, x + 0.06, t.prev, t.lb, t.ub, filled=not t.holdout, marker=SURVEY_MARKER[sv])
        ax.set(xticks=[0, 1], xticklabels=['Women', 'Men'], xlim=(-0.6, 1.6), title=f"{yr}: {', '.join(surveys)}")
        pct(ax)
    axes[0].set_ylabel('HIV prevalence, ages 15-49')
    axes[0].legend(handles=[Line2D([], [], color=MUTED, lw=6, alpha=0.5, label='Model (range; tick = median)'),
                            Line2D([], [], marker='o', ls='', color=INK, label='Survey, 95% CI')], loc='upper left')
    page(pdf, fig, 'Adult prevalence at each survey', 'Model evaluated at each survey\'s fieldwork midpoint. Hollow: hold-out.', uncal)

    # Page 3: UNAIDS reference series
    un = tg.load('unaids_reference')
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    specs = [('plhiv', 'People living with HIV (all ages)', lambda df: tg.pop(df, 'both', 0, 100, 'n_infected')),
             ('new_infections', 'New infections per year (all ages)', lambda df: tg.pop(df, 'both', 0, 100, 'new_infections')),
             ('aids_deaths', 'HIV deaths per year', col('hiv.new_deaths')),
             ('prevalence', 'HIV prevalence (all ages)', lambda df: tg.prevalence(df, 'both', 0, 100))]
    for ax, (key, title, func) in zip(axes.flat, specs):
        scenario_lines(ax, res, func, SEX_COLOR['both'], 'Model')
        u = un.dropna(subset=[key])
        ax.plot(u.year + 0.5, u[key], 'o', color=INK, ms=4, label='UNAIDS estimate (prevalence 1990-2004 weakly fitted)')
        mark_change(ax)
        ax.set(title=title, xlim=(1980, 2036), ylim=(0, None))
        pct(ax) if key == 'prevalence' else millions(ax)
    axes[0, 0].legend(handles=axes[0, 0].get_legend_handles_labels()[0] + scenario_legend_handles())
    page(pdf, fig, 'Against UNAIDS estimates', 'UNAIDS series as bundled with STIsim (1990-2022), plus AIDS deaths for 2019 and 2024 '
         '(UNDP-Global Fund). These are model estimates themselves (Spectrum): only all-ages prevalence 1990-2004 is fitted, '
         'with a 15% relative SD; the rest is shown for reference.', uncal)


def prevalence_age_sex(res, pdf, uncal):
    p = tg.load('prevalence')
    p = p[p.age.str.match(r'^\d+-\d+$') & ((p.age_high - p.age_low) == 5)]
    ages = np.arange(0, 65, 5)
    fig, axes = plt.subplots(4, 2, figsize=(8.5, 11), sharex=True)
    for row, (yr, surveys) in zip(axes, SURVEY_YEARS.items()):
        t_model = max(p[p.survey == sv].year.iloc[0] for sv in surveys)
        for ax, sex in zip(row, ('f', 'm')):
            m = np.array([res.at('baseline', lambda df, a=a, s=sex: tg.prevalence(df, s, a, a + 5), t_model) for a in ages])
            ax.fill_between(ages + 2.5, m.min(axis=1), m.max(axis=1), color=SEX_COLOR[sex], alpha=0.18, lw=0)
            ax.plot(ages + 2.5, np.median(m, axis=1), color=SEX_COLOR[sex], label=f'Model ({t_model:.1f})')
            for sv in surveys:
                d = p[(p.survey == sv) & (p.sex == sex)]
                ax.errorbar(d.age_low + 2.5, d.prev, yerr=[d.prev - d.lb, d.ub - d.prev], fmt=SURVEY_MARKER[sv],
                            color=INK, mfc='white' if d.holdout.any() else INK, ms=5, elinewidth=1, capsize=2,
                            label=sv + (' (hold-out)' if d.holdout.any() else ''))
            ax.set(title=f'{SEX_LABEL[sex]}, {yr}', ylim=(0, 0.5))
            pct(ax)
            ax.legend(loc='upper left', fontsize=7)
    for ax in axes[-1]:
        ax.set_xlabel('Age')
    page(pdf, fig, 'HIV prevalence by age and sex at each survey',
         'Model (baseline) at the latest survey midpoint in each row; range over seeds. 2015 shows DHS 2015 and ZIMPHIA 2015-16 '
         '(incl. children 0-14). ZIMPHIA 2020 is the hold-out.', uncal)


AGE_YEARS = (2005, 2010, 2015, 2020)


def incidence_age_sex(res, pdf, uncal):
    """Two pages, a row per year (men left, women right): incidence per 100 by age (with ZIMPHIA), then new infections by age."""
    inc = tg.load('incidence')
    inc = inc[(inc.age_high - inc.age_low) < 34]  # The age bands, not 15-49
    ages = np.arange(0, 65, 5)
    x = ages + 2.5
    runs = res.runs('baseline')

    specs = [
        ('Incidence by age and sex', 'Incidence per 100 uninfected per year', lambda df, s, a: tg.incidence_pct(df, s, a, a + 5)),
        ('New infections by age and sex', 'New infections per year', lambda df, s, a: tg.pop(df, s, a, a + 5, 'new_infections')),
    ]
    for title, ylabel, func in specs:
        fig, axes = plt.subplots(len(AGE_YEARS), 2, figsize=(8.5, 11), sharex=True, sharey=True)
        for row, yr in zip(axes, AGE_YEARS):
            for ax, sex in zip(row, ('m', 'f')):
                m = np.array([[func(df, sex, a).loc[yr] for df in runs] for a in ages])
                ax.fill_between(x, m.min(axis=1), m.max(axis=1), color=SEX_COLOR[sex], alpha=0.18, lw=0)
                ax.plot(x, np.median(m, axis=1), color=SEX_COLOR[sex], marker='o', ms=4, label='Model')
                if func is specs[0][2]:
                    for t in inc[(inc.sex == sex) & (inc.year.between(yr, yr + 1.5))].itertuples():
                        ax.plot([t.age_low, t.age_high], [t.inc_pct] * 2, color=SEX_COLOR[sex], lw=1, alpha=0.6)
                        data_point(ax, (t.age_low + t.age_high) / 2, t.inc_pct, t.lb_pct, t.ub_pct, filled=not t.holdout,
                                   marker='s', color=SEX_COLOR[sex], label=t.survey + (' (hold-out)' if t.holdout else ' (target)'))
                elif sex == 'm':  # Mother-to-child infections are not split by sex: noted once per row
                    mtct = np.median([df.set_index('time').loc[yr, 'hiv.new_infections_mtct'] for df in runs])
                    ax.text(0.98, 0.95, f'Mother-to-child, both sexes\n(not shown): {mtct / 1e3:.1f}k', transform=ax.transAxes,
                            ha='right', va='top', fontsize=7, color=MUTED)
                if func is specs[1][2]:
                    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1e3:.0f}k'))
                ax.set(title=f'{SEX_LABEL[sex]}, {yr}', xlim=(0, 65))
                handles, labels = ax.get_legend_handles_labels()
                uniq = dict(zip(labels, handles))
                ax.legend(uniq.values(), uniq.keys(), loc='upper left' if func is specs[1][2] or sex == 'm' else 'upper right', fontsize=7)
        axes[0, 0].set_ylim(0, 1.05 * max(ax.dataLim.y1 for ax in axes.flat))  # Shared: the whole bands, all years
        for ax in axes[-1]:
            ax.set_xlabel('Age')
        for ax in axes[:, 0]:
            ax.set_ylabel(ylabel, fontsize=8)
        note = ('Baseline; calendar-year totals by 5-year age at infection, median of seeds (points on the line) with min-max band. ')
        if func is specs[0][2]:
            note += ('ZIMPHIA annual incidence with 95% CI, drawn across its age band: 2015-16 (fieldwork Oct 2015 - Aug 2016) is a target, '
                     'shown with 2015; 2020 (Nov 2019 - Mar 2020) is the hold-out. Incidence is new infections over the uninfected population.')
        else:
            note += 'Infections before birth (mother-to-child) are counted separately, not in the 0-4 band; their total (both sexes) is noted once per row, in the panel for men.'
        page(pdf, fig, title, note, uncal)


CASC = {'diagnosed': 'Diagnosed (of PLHIV)', 'art_given_dx': 'On ART (of diagnosed)', 'vls_given_art': 'Suppressed (of those on ART)'}


def cascade_909090(res, pdf, uncal):
    c = tg.load('cascade')
    fig, axes = plt.subplots(3, 1, figsize=(8.5, 11), sharex=True)
    for ax, (ind, title) in zip(axes, CASC.items()):
        for sex in ('f', 'm'):
            scenario_lines(ax, res, lambda df, i=ind, s=sex: tg.cascade(df, i, s, 15, 100), SEX_COLOR[sex],
                           f'Model, {SEX_LABEL[sex].lower()} 15+', start=2000)
            for t in c[(c.indicator == ind) & (c.sex == sex) & c.age.isin(['15-64', '15+'])].itertuples():
                d = t.pct / 100
                se = np.sqrt(d * (1 - d) * 2 / t.n)
                data_point(ax, t.year, d, d - 1.96 * se, min(d + 1.96 * se, 1), filled=False, marker='s', color=SEX_COLOR[sex])
        mark_change(ax)
        pct(ax)
        ax.set(title=title, xlim=(2000, 2036), ylim=(0, 1.02))
    axes[0].legend(handles=axes[0].get_legend_handles_labels()[0] + scenario_legend_handles() +
                   [Line2D([], [], marker='s', ls='', color=INK, mfc='white', label='ZIMPHIA (not fitted)')], loc='lower right')
    page(pdf, fig, 'Conditional 90-90-90 by sex (not calibrated)',
         'ZIMPHIA 2015-16 Table 10.3.B (ages 15-64) and ZIMPHIA 2020 Table 9.1.B (15+); 95% CIs binomial with design effect 2. '
         'Neither is a calibration target; ZIMPHIA 2020 is also the hold-out.', uncal)

    # By age at each survey year
    groups = [('15-24', 15, 25), ('25-34', 25, 35), ('35-49', 35, 50), ('50+', 50, 100)]
    fig, axes = plt.subplots(4, 3, figsize=(11, 8.5), sharey=True)
    for row, (yr, surveys) in zip(axes, SURVEY_YEARS.items()):
        zs = [s for s in surveys if s.startswith('ZIMPHIA')]
        t_model = tg.load('prevalence').query('survey == @surveys[-1]').year.iloc[0]
        for ax, (ind, title) in zip(row, CASC.items()):
            for k, sex in enumerate(('f', 'm')):
                x = np.arange(len(groups)) + (k - 0.5) * 0.3
                m = np.array([res.at('baseline', lambda df, i=ind, s=sex, lo=lo, hi=hi: tg.cascade(df, i, s, lo, hi), t_model)
                              for _, lo, hi in groups])
                ax.vlines(x, m.min(axis=1), m.max(axis=1), color=SEX_COLOR[sex], lw=6, alpha=0.35)
                ax.plot(x, np.median(m, axis=1), '_', color=SEX_COLOR[sex], ms=10, mew=2,
                        label=f'Model, {SEX_LABEL[sex].lower()}')
                for sv in zs:
                    d = c[(c.survey == sv) & (c.indicator == ind) & (c.sex == sex)].set_index('age')
                    for gx, (g, _, _) in zip(x, groups):
                        if g in d.index:
                            v = d.loc[g, 'pct'] / 100
                            se = np.sqrt(v * (1 - v) * 2 / d.loc[g, 'n'])
                            data_point(ax, gx + 0.08, v, v - 1.96 * se, min(v + 1.96 * se, 1), filled=False, marker='s',
                                       color=SEX_COLOR[sex], ms=4)
            ax.set(xticks=range(len(groups)), xticklabels=[g[0] for g in groups], ylim=(0, 1.02),
                   title=f'{title}, {yr}' + (f' ({zs[0]})' if zs else ' (no survey)'))
            ax.title.set_fontsize(8)
            pct(ax)
    axes[0, 0].legend(fontsize=7, loc='lower right')
    page(pdf, fig, '90-90-90 by age and sex at each survey year',
         'Model (baseline) at the survey midpoint (2005: DHS 2005-06; 2010: DHS 2010-11, which did not measure the cascade). '
         'Bars: range over seeds; tick: median. Hollow squares: ZIMPHIA, 95% CI.', uncal)


def interventions(res, pdf, uncal):
    onart = tg.load('onart_by_sex')
    prog = tg.load('programme_volumes')

    # ART
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    ax = axes[0, 0]
    scenario_lines(ax, res, col('hiv.on_art'), SEX_COLOR['both'], 'Model, all ages (1 January)', start=2000)
    scenario_lines(ax, res, lambda df: tg.casc(df, 'n_on_art', 'both', 15, 100), INK, 'Model, adults 15+', start=2000)
    tot = onart.groupby('year').n_art.sum()
    ax.errorbar(tot.index + 1.0, tot.values, yerr=0.2 * tot.values, fmt='o', color=INK, ms=4, elinewidth=1, capsize=2,
                label='Ingest form, adults 15+ (target via sex split)')
    for i, t in enumerate(prog[prog.indicator == 'n_on_art'].itertuples()):
        ax.plot(t.year + 1, t.value, 'D', color=MUTED, ms=5, mfc='white',
                label='National / PEPFAR TX_CURR, all ages (reference)' if i == 0 else None)
    ax.set(title='Number on ART (all ages)', xlim=(2000, 2036))
    millions(ax)
    ax.legend(fontsize=7, loc='upper left')
    ax = axes[0, 1]
    for sex in ('f', 'm'):
        scenario_lines(ax, res, lambda df, s=sex: tg.casc(df, 'n_on_art', s, 15, 100), SEX_COLOR[sex], f'Model, {SEX_LABEL[sex].lower()} 15+', start=2000)
        d = onart[onart.sex == sex]
        ax.errorbar(d.year + 1.0, d.n_art, yerr=0.2 * d.n_art, fmt='o', color=SEX_COLOR[sex], ms=4, elinewidth=1, capsize=2)
    ax.set(title='Adults on ART by sex vs ingest form (target, +/-20%)', xlim=(2000, 2036))
    millions(ax)
    ax.legend(fontsize=7, loc='upper left')
    ax = axes[1, 0]
    for sex in ('f', 'm'):
        scenario_lines(ax, res, lambda df, s=sex: tg.casc(df, 'n_on_art', s, 15, 100) / tg.casc(df, 'n_infected', s, 15, 100),
                       SEX_COLOR[sex], f'{SEX_LABEL[sex]} 15+', start=2000)
    ax.set(title='ART coverage of PLHIV (15+)', xlim=(2000, 2036), ylim=(0, 1))
    pct(ax)
    ax.legend(handles=ax.get_legend_handles_labels()[0] + scenario_legend_handles(), fontsize=7)
    ax = axes[1, 1]
    scenario_lines(ax, res, col('hiv.new_diagnoses'), SEX_COLOR['both'], 'Model', start=2000)
    t = prog[prog.indicator == 'new_diagnoses'].iloc[0]
    ax.plot(t.year + 0.5, t.value, 'D', color=INK, mfc='white', label='PEPFAR 2024 (PEPFAR-supported sites only)')
    ax.set(title='New HIV diagnoses per year', xlim=(2000, 2036))
    millions(ax)
    ax.legend(fontsize=7)
    for a in axes.flat:
        mark_change(a)
    page(pdf, fig, 'Treatment', 'The number on ART is an output of the care cascade (EMOD\'s staging, linkage, dropout and '
         're-engagement), fitted to the ingest form\'s adults on ART by sex, 2004-2017 (+/-20%). Diamonds (not fitted): '
         'national end-2023 and end-2025 (UNDP-Global Fund) and PEPFAR TX_CURR Q4 2024/2025.', uncal)

    # VMMC and circumcision
    vm = pd.read_csv(DATA / 'vmmc_annual.csv')
    circ = tg.load('circumcision')
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    ax = axes[0, 0]
    scenario_lines(ax, res, col('vmmc.new_vmmc'), SEX_COLOR['m'], 'Model', start=2005)
    ax.plot(vm.year + 0.5, vm.n_vmmc, 'o', color=INK, ms=4, label='Input: vmmc_annual.csv')
    ax.set(title='VMMC procedures per year', xlim=(2005, 2036))
    millions(ax)
    ax.legend(handles=ax.get_legend_handles_labels()[0] + scenario_legend_handles(), fontsize=7)
    mark_change(ax)
    ax = axes[0, 1]
    scenario_lines(ax, res, lambda df: tg.circumcision(df, 'medical', 15, 50), SEX_COLOR['m'], 'Medical, men 15-49', start=2005)
    scenario_lines(ax, res, lambda df: tg.circumcision(df, 'traditional', 15, 50), MUTED, 'Traditional, men 15-49', start=2005)
    for t in circ[circ.age == '15-49'].itertuples():
        for v, colr in ((t.medical_pct, SEX_COLOR['m']), (t.nonmedical_pct, MUTED)):
            data_point(ax, t.year, v / 100, filled=not t.holdout, marker='s', color=colr)
    ax.set(title='Circumcision prevalence, men 15-49 (not fitted)', xlim=(2005, 2036), ylim=(0, None))
    pct(ax)
    ax.legend(fontsize=7)
    mark_change(ax)
    ages = [(a, a + 5) for a in range(15, 65, 5)]
    for ax, sv in zip(axes[1], ('ZIMPHIA 2015-16', 'ZIMPHIA 2020')):
        d = circ[(circ.survey == sv) & (circ.age_high - circ.age_low == 5)]
        t = d.year.iloc[0]
        for kind, dcol, colr in (('medical', 'medical_pct', SEX_COLOR['m']), ('traditional', 'nonmedical_pct', MUTED)):
            m = np.array([res.at('baseline', lambda df, k=kind, lo=lo, hi=hi: tg.circumcision(df, k, lo, hi), t) for lo, hi in ages])
            x = np.array([lo for lo, _ in ages]) + 2.5
            ax.fill_between(x, m.min(axis=1), m.max(axis=1), color=colr, alpha=0.18, lw=0)
            ax.plot(x, np.median(m, axis=1), color=colr, label=f'Model, {kind}')
            ax.plot(d.age_low + 2.5, d[dcol] / 100, 's', color=colr, mfc='white', label=f'{sv}, {kind}')
        ax.set(title=f'Circumcision by age, {sv}', xlabel='Age', ylim=(0, None))
        pct(ax)
        ax.legend(fontsize=7)
    page(pdf, fig, 'VMMC and circumcision', 'VMMC procedures are an input (EMOD campaign 2009-2019, National AIDS Council 2020-21, '
         'PEPFAR 2024), split by client age (MoHCC 2009-14, PEPFAR 2018-21; min. age 15 from 2021); circumcision prevalence '
         'is an output. Traditional circumcision: 3% of males, decided at entry.', uncal)

    # PrEP and testing
    pr = pd.read_csv(DATA / 'prep_initiations.csv')
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    ax = axes[0, 0]
    scenario_lines(ax, res, col('prep.new_prep'), SEX_COLOR['f'], 'Model', start=2014)
    ax.plot(pr.year + 0.5, pr.n_prep, 'o', color=INK, ms=4, label='Input: prep_initiations.csv')
    ax.set(title='PrEP initiations per year', xlim=(2014, 2036))
    millions(ax)
    ax.legend(handles=ax.get_legend_handles_labels()[0] + scenario_legend_handles(), fontsize=7)
    ax = axes[0, 1]
    scenario_lines(ax, res, col('prep.n_on_prep'), SEX_COLOR['f'], 'Model', start=2014)
    t = prog[prog.indicator == 'n_on_prep'].iloc[0]
    ax.plot(t.year + 1, t.value, 'D', color=INK, mfc='white', label='PEPFAR, on PrEP end-2024')
    ax.set(title='Number on PrEP', xlim=(2014, 2036))
    millions(ax)
    ax.legend(fontsize=7)
    ax = axes[1, 0]
    scenario_lines(ax, res, tg.tests, SEX_COLOR['both'], 'Model (tests of undiagnosed people)', start=2000)
    t = prog[prog.indicator == 'hiv_tests'].iloc[0]
    ax.plot(t.year + 0.5, t.value, 'D', color=INK, mfc='white', label='PEPFAR 2024 (PEPFAR-supported only)')
    ax.axhline(tg.TESTS_FLOOR, color=MUTED, ls=':', lw=1, label=f'Calibration floor, 2024 ({tg.TESTS_FLOOR / 1e6:.2f}M)')
    ax.set(title='HIV tests per year', xlim=(2000, 2036))
    millions(ax)
    ax.legend(fontsize=7)
    ax = axes[1, 1]
    inc = tg.load('incidence')
    for sex in ('f', 'm'):
        scenario_lines(ax, res, lambda df, s=sex: tg.incidence_pct(df, s, 15, 50) / 100, SEX_COLOR[sex], f'Model, {SEX_LABEL[sex].lower()} 15-49', start=2000)
        for t in inc[(inc.sex == sex) & (inc.age == '15-49')].itertuples():
            data_point(ax, t.year, t.inc_pct / 100, t.lb_pct / 100, t.ub_pct / 100, filled=not t.holdout, marker='s', color=SEX_COLOR[sex])
    ax.set(title='HIV incidence, 15-49 (ZIMPHIA 2015-16 fitted; 2020 hold-out)', xlim=(2000, 2036), ylim=(0, None))
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=1))
    ax.legend(fontsize=7)
    for a in axes.flat:
        mark_change(a)
    page(pdf, fig, 'PrEP, testing and incidence', 'PrEP initiations are an input (EMOD campaign 2016-20, PrEPWatch 2021-22, PEPFAR 2024); '
         '6-month courses. Model tests count tests of people not yet diagnosed, comparable to HTS_TST less retests of known positives.', uncal)


def demography(res, pdf, uncal):
    w = tg.load('population_wpp2024')
    cen = tg.load('population_census')
    fig, axes = plt.subplots(1, 3, figsize=(11, 8.5), gridspec_kw=dict(width_ratios=[1.6, 1, 1]))
    ax = axes[0]
    scenario_lines(ax, res, lambda df: tg.pop(df, 'both', 0, 100), SEX_COLOR['both'], 'Model')
    tot = w.groupby('year')['pop'].sum()
    ax.plot(tot.index + 0.5, tot.values, color=INK, lw=1, label='UN WPP 2024 (1 July)')
    for t in cen.itertuples():
        ax.plot(t.year, t.pop, 'D', color=INK, mfc='white', label=t.source)
    ax.set(title='Total population', xlim=(1980, 2036), ylim=(0, None))
    millions(ax)
    ax.legend(fontsize=7)
    for ax, yr in zip(axes[1:], (2010, 2020)):
        ages = np.arange(0, 100, 5)
        for sex, sign in (('f', 1), ('m', -1)):
            m = np.array([res.at('baseline', lambda df, a=a, s=sex: tg.pop(df, s, a, a + 5), yr + 0.5) for a in ages])
            d = w[(w.year == yr) & (w.sex == sex)].set_index('age_low')['pop'].reindex(ages)
            ax.barh(ages + 2.5, sign * np.median(m, axis=1), height=4.2, color=SEX_COLOR[sex], alpha=0.6, label=f'Model, {SEX_LABEL[sex].lower()}')
            ax.plot(sign * d.values, ages + 2.5, color=INK, lw=1.2, label='UN WPP 2024' if sex == 'f' else None)
        ax.set(title=f'Age structure, {yr}', xlabel='Population (men left, women right)', ylabel='Age')
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{abs(v) / 1e3:.0f}k'))
        ax.legend(fontsize=7)
    page(pdf, fig, 'Demography', 'Population scaled to WPP 2024 in 1980; fertility and AIDS-free mortality from UN WPP (via STIsim), '
         'net migration from WPP 2024; AIDS deaths are modelled. Censuses: ZIMSTAT 2012 and 2022 (preliminary).', uncal)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--quick', action='store_true', help='read results/quick/, write figures/quick/')
    a = ap.parse_args()
    src = HERE / 'results' / ('quick' if a.quick else '')
    out = HERE / 'figures' / ('quick' if a.quick else '')
    out.mkdir(parents=True, exist_ok=True)
    res = Results(src)
    uncal = not model.CALIBRATED.exists()
    for name, func in (('00_summary', summary), ('01_prevalence_adults', prevalence_adults),
                       ('02_prevalence_age_sex', prevalence_age_sex), ('03_cascade_909090', cascade_909090),
                       ('04_interventions', interventions), ('05_demography', demography),
                       ('06_incidence_age_sex', incidence_age_sex)):
        with PdfPages(out / f'{name}.pdf') as pdf:
            func(res, pdf, uncal)
        print(f'  {(out / name).relative_to(HERE)}.pdf')


if __name__ == '__main__':
    main()
