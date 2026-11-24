# Raw data

The unprocessed sources `../../make_data.py` reads. The EMOD inputs (the
calibration ingest form, campaign and parameter sets) are read in place from
`../../../context/ZWE_MIHPSA`, not copied here.

## `wpp2024/`: UN World Population Prospects 2024

Zimbabwe rows (ISO3 `ZWE`) of the WPP 2024 bulk CSVs, Medium variant, from
https://population.un.org/wpp/Download/Standard/CSV/, downloaded 2026-11-24
and filtered with `awk -F, 'NR==1 || /,ZWE,/'`:

| File | Used for |
|---|---|
| `WPP2024_PopulationByAge5GroupSex_Medium_ZWE.csv` | the 1980 age structure (thousands, both sexes); population by age and sex for the demography check |
| `WPP2024_Demographic_Indicators_Medium_ZWE.csv` | net migration per year (`NetMigrations`, thousands) |

## `stisim_wpp/`: UN WPP fertility and mortality, and UNAIDS estimates, bundled with STIsim

Copied from `stisim/tests/test_data/` (stisim `v4` worktree at `9fe22a2`).
The WPP 2024 fertility and life-table bulk files (~150-300 MB each) could not
be downloaded here in reasonable time, so these stand in for them.

| File | Contents |
|---|---|
| `zimbabwe_asfr.csv` | births per 1,000 women by 5-year age, 1980-2030 every 10 years (UN WPP) |
| `zimbabwe_deaths.csv` | annual all-cause death probability by sex and 5-year age, 1970-2030 every 10 years (UN WPP) |
| `zimbabwe_calib.csv` | UNAIDS estimates 1990-2022: PLHIV, new infections, AIDS deaths (to 2018), prevalence (all ages) |

## `surveys/`: survey tables, transcribed

| File | Source |
|---|---|
| `dhs_statcompiler_prevalence.csv` | DHS STATcompiler export (`../../../context/STATcompilerExport20261124_15721_ZIM_HIV_prev_by_age.xlsx`): HIV prevalence by sex and 5-year age with 95% CIs, ZDHS 2005-06, 2010-11, 2015. Identical to the ingest form's Obs-Prevalence rows for those surveys (`make_data.py` checks this). |
| `zimphia_prevalence.csv` | ZIMPHIA 2015-16 Final Report Table 6.4.A; ZIMPHIA 2020 Final Report Table 6.3. Percentages and unweighted sample sizes (no CIs are printed). |
| `zimphia_incidence.csv` | ZIMPHIA 2015-16 Table 5.3.B (LAg/VL/ARV algorithm); ZIMPHIA 2020 Table 5.1. Annual incidence (%) with 95% CIs. |
| `zimphia_cascade.csv` | ZIMPHIA 2015-16 Table 10.3.B (ages 15-64); ZIMPHIA 2020 Table 9.1.B (15+). Conditional 90-90-90: % diagnosed, % on ART among diagnosed, % suppressed among those on ART. |
| `zimphia_circumcision.csv` | ZIMPHIA 2015-16 Table 15.5.A; ZIMPHIA 2020 Table 12.5. Self-reported medical and non-medical circumcision by age. |

The PDFs are in `../../../context/`.
