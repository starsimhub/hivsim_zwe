# Demo of Modeling for Policy - HIV in Zimbabwe

## Project Goals

1. Convert EMOD-HIV Zimbabwe model into HIVsim
   1. Perform preliminary calibration of HIVsim model for Zimbabwe. 
      1. Refer to the ingest form and campaign and other configuration files for setting up calibration targets.
      2. Use hivsim-v4 env
      3. The port does not need to exactly replicate everything EMOD does, instead try to map EMOD's pair formation structure onto HIVsim
      4. Use campaign_ZWE_MIHPSA_2023.json as the base reference; the other files were there as part of a project for distributing different interventions in different scenarios for MIHPSA.
      5. Use ZIMPHIA 2020's data as a hold-out set and in the resulting dashboards compare the model's projections against them
      6. For now, don't calibrate to the 90 90 90 metrics, but do still plot them
      7. Simulate through 2035. For now, scale such that it runs on this laptop - local optuna with 200-500 tirals, 20-50k agents scaled to Zimbabwe's census data
   2. Give me a version of the calibration called baseline_2025 in addition to a "normal" baseline calibration. The difference between baseline_2025 and the normal baseline is that baseline_2025 accounts for the changes from the ZWE_2025_factsheet.pdf - decreases in PrEP, VMMC, ART, etc. These changes are very likely real and not included anywhere else in the configuration files. So let's have two versions of the model, one where the projections follow pre-2025 trends, and one which accounts for what happened to PEPFAR in 2025.
   3. Resulting model files should go in zwe_policy_demo/zwe_hivsim
   4. Include a set of dashboards for showing how good the calibration is as well as to assist me with validating. The dashboards should be created from results using a python script and should produce a series of PDFs. Dashboards should show each year where we have survey data from: 2005, 2010, 2015, 2020, and should include comparison against relevant survey data where available.
      1. Prevalence for adults for males and females
      2. Prevalence stratified by age and sex (age-prevalence curves)
      3. 90-90-90 metrics (even if we don't calibrate to these, I still want to see them as reference plotted against the PHIA surveys)
      4. Interventions: VMMC, PrEP, testing, and ART
   5. As you work, give me a table in README.md##Model Design and Data Provenance which outlines for me the model design decisions and where each of the data inputs is coming from. The table should cover demography, calibration targets, interventions, and other major data inputs, and should have columns for model component, description for how it works | Data provenance with citation where available, Notes, Code
   6. Do this initial port/calibration work on goal1-port branch and commit as you work.
2. Design scenarios for replicating a recent study on the withdrawal of PEPFAR from Zimbabwe
   1. Create a separate script for running the baseline (PEPFAR world) + policy modeling scenarios (no PEPFAR world)

## Context

* context/ZWE_MIHPSA contains a set of EMOD-HIV configuration files for a project 
* tram2026projected.pdf and kht_abstract.md contain the text of a manuscript which I would like to replicate
* ZWE_2025_factsheet.pdf is from amfAR, a report on how things changed from 2024 to 2025
* STATcompilerExport20261124_15721_ZIM_HIV_prev_by_age - DHS survey data on prevalence. Ideally this should be ballpark the same as what's in the Data/Ingest form. Check this before proceeding with calibration. If this is very different from what is in the ingest form, use this for calibration to prevalence by age
* ZIMPHIA-2015-2016_Final-Report_integrated_Web-1.pdf contains survey data from the PHIA survey in ZWE 2015-2016
* ZIMPHIA2020-interactive-versionFinal.pdf contains the survey data from the PHIA survey in ZWE 2020

## Model Design and Data Provenance

The model is in [zwe_hivsim/](zwe_hivsim/) (how to run it: [zwe_hivsim/README.md](zwe_hivsim/README.md)). It is a
port of the EMOD-HIV MIHPSA Zimbabwe model (`context/ZWE_MIHPSA`, campaign `campaign_ZWE_MIHPSA_2023.json`)
to HIVsim (Starsim 4.0.0rc5, STIsim `v4` @ `9fe22a2`, conda env `hivsim-v4`), 1980-2035, monthly steps,
30,000 agents scaled to the UN WPP 2024 population of 1980.

**Status (2026-11-24):** built and checked end to end with small uncalibrated runs; **not yet calibrated** (`calibrate.py` has not been run, so `params/calibrated.json` does not exist and the dashboards are stamped UNCALIBRATED).

In the Notes column, **Decision** marks a choice to review; *Assumption* marks a value with no data behind it.

### Demography

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| Initial population | 30,000 agents in 1980, aged by 5-year group, scaled to the national total of 7.04M (pop_scale ≈ 235) | UN WPP 2024, population by 5-year age and sex, Medium variant, 1980 | WPP 2024 runs ~6% above the 2012 and 2022 censuses (ZIMSTAT: 13,061,239 and 15,178,979 preliminary); both are shown on the demography dashboard | `make_data.make_demography`, `data/zimbabwe_age_1980.csv` |
| Fertility | Age-specific fertility rates drive stisim's pregnancy module (which also feeds ANC testing and mother-to-child transmission) | UN WPP births per 1,000 women by 5-year age, 1980-2030 every 10 years (the file bundled with STIsim, `tests/test_data/zimbabwe_asfr.csv`) | *Decision:* the WPP 2024 fertility/life-table bulk files (150-300 MB each) were too slow to download here, so STIsim's bundled WPP extract is used instead. Interpolated between decades; held at 2030 values after | `data/zimbabwe_asfr.csv` |
| Background mortality | Annual death probability by sex and 5-year age, with the AIDS excess removed (HIVsim models AIDS deaths itself) | UN WPP all-cause mortality as bundled with STIsim (`zimbabwe_deaths.csv`, 1970-2030 every 10 years); AIDS hump removed with `stisim.data.data_utils.dedup_deaths` (log-linear between 1980 and 2030 anchors, rates only ever lowered) | The 2030 anchor is a WPP projection, so some AIDS mortality may remain in it | `make_data.make_demography`, `data/zimbabwe_deaths.csv` |
| Migration | Net migrants per year added or removed (stisim `Migration`) | UN WPP 2024 demographic indicators, `NetMigrations` | Includes the +390,000 return migration of 1980 (independence); net migration 1990-2024 ranges from -244,000 to +76,000 a year | `data/zimbabwe_migration.csv` |

### Transmission, natural history and sexual network

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| Transmission per act | Per-act male-to-female probability `beta_m2f`, female-to-male relative `rel_beta_f2m`, extra susceptibility for women 15-24 `s_f_young` | **Calibrated.** Starting values from EMOD's best-likelihood parameter set (`resampled_parameter_sets.csv`): Base_Infectivity 0.0030; Male_To_Female multipliers 1.83 (young) / 1.62 (old) | EMOD's coital-act rate (0.33/day for all types) and coital dilution have no HIVsim equivalent; stisim's ~80 acts/yr are kept, so `beta_m2f` is not on EMOD's scale | `model.PARS`, `model.make_hiv` |
| Natural history | stisim HIV: acute (×5.3 infectiousness, 1.7 months), latent (~10 y), falling CD4 (~3 y), AIDS death; CD4-based mortality | EMOD config: Acute_Stage_Infectivity_Multiplier 5.3, Acute_Duration_In_Months 1.7 (already stisim's defaults); AIDS_Stage_Infectivity_Multiplier 4.5 (replaces stisim's 8) | Durations are stisim's defaults, not EMOD's Weibull survival | `model.make_hiv` |
| Condom efficacy | 80% per act | EMOD Condom_Transmission_Blocking_Probability 0.8 | | `model.make_hiv` |
| Risk groups | 3 groups by sex; low-risk share `prop_f0`, `prop_m0` | **Calibrated.** EMOD "All: LOW Risk" 0.728 (one value for both sexes) as the start. High-risk (group 2) shares are stisim's defaults (1% women, 2% men) | EMOD's Risk property LOW/MEDIUM/HIGH → groups 0/1/2. EMOD had no HIGH group outside commercial sex | `model.make_network` |
| Partnerships | stisim forms stable / casual / one-off partnerships by the partners' risk groups; concurrency by risk group (`f1_conc`, `m1_conc` calibrated); partner age gaps shifted by `age_gap_shift` (calibrated) | Concurrency start values from EMOD's MEDIUM-risk Prob_Extra_Relationship | **Decision:** EMOD MARITAL / INFORMAL / TRANSITORY map onto stable / casual / one-off. EMOD's age-binned joint-probability matrices are not ported; stisim's age-gap preferences are used instead | `model.make_network` |
| Condom use | Per-act probability by risk-group pairing, time-varying | EMOD per-relationship-type sigmoids (calibrated Max/Mid/Rate from the best EMOD parameter set; COMMERCIAL from `PFA_Overlay.json`): low-low → MARITAL (max 0.29, mid 1992); low/medium pairs → INFORMAL (0.28, 2006); any high-risk partner → TRANSITORY (0.03, 1990); sex work → COMMERCIAL (0.5→0.85, 1999.5) | **Decision:** the pairing → relationship-type mapping is approximate | `make_data.make_condoms`, `data/condom_use.csv` |
| Sexual debut | Lognormal: women mean 18.9 (sd 2.3), men 20.0 (2.8) | ZIMPHIA 2015-16 Table 15.3.A (age at first sex): medians ~18.6 (women) and ~19.7 (men); 3.6% / 5.4% before 15 | **Decision:** not EMOD's STIDebut (Weibull scale 15.9 / 16.9), which only made people eligible for EMOD's age-binned pair formation, which starts at 17.5 | `model.make_network` |
| Sex work | 12.5% of women ever FSW (start ~21, ~5.4 y); 19.5% of men ever clients (start ~25, ~16 y) | EMOD campaign: "Will ever become FSW" 0.125, client 0.195; uptake 0-5 y (FSW) / 0-10 y (client) after debut; FSW duration Weibull(λ 2215 d, κ 3.3); client 2-30 y | | `model.make_network` |
| Seeding | HIV prevalence in 1980 by risk group and sex work, scaled by `rel_init_prev` (calibrated) | *Assumption:* 0.05% / 0.3% / 1% (risk groups 0/1/2), 3% sex workers | EMOD seeded its high-risk and 15-24 groups in the 1970s (SeedYr ~1973-1979) | `make_data.make_init_prev` |

### Interventions

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| General-population testing | Annual test probability for undiagnosed, sexually active people 15+: `test_max / (1 + exp(-(t - test_mid)))` from 1990; men × `rel_test_m`; × 1.5 from mid-2016 | EMOD campaign "HCTUptakePostDebut" (calibrated in EMOD: Max 0.5, Mid 2010.4) and "Consider increased testing uptake (after 2016?)". **Calibrated** here too (`test_max`, `test_mid`, `rel_test_m`), constrained by the adults-on-ART-by-sex target | **Decision:** EMOD's HCT loop, at its own values, gives ~7M tests/yr by 2024 against PEPFAR's 1.46M HTS_TST, so the start is `test_max` 0.25. The 1.5× post-2016 boost is an *assumption* | `interventions.make_testing` |
| Symptomatic testing | Undiagnosed people with CD4 < 200, annual probability 0.25 → 0.55 (mid 2000); a second chance at 0.5 from mid-2016 | EMOD "TestingOnSymptomatic" ramp and "Consider increased symptomatic presentation" | | `interventions.make_testing` |
| ANC testing | Pregnant women in their first 13 weeks; per-pregnancy coverage 0 → 91.5% (logistic, mid 2006) | EMOD "ANC/PMTCT: Uptake of Diagnostic Testing at ANC" (Max 0.915, Mid 2006, Rate 0.7136) | | `interventions.make_testing` |
| ART | Number on ART forced from data to the end of 2024; filled from the diagnosed, lowest CD4 first (90% willing to start). From 2026 the model's own end-2025 share of PLHIV on ART is held | Adults 15+ by sex 2004-2017: EMOD ingest form Obs-OnART (+6.5% children, *assumption*); end-2023: 1,226,400 (UNDP-Global Fund Zimbabwe annual report 2024); end-2024: 1,214,535 (PEPFAR TX_CURR Q4 2024, amfAR factsheet); 2018-2022 interpolated | **Decision:** EMOD's CD4 staging and linkage chain is replaced by forcing the count (EMOD calibrated to the same counts). Counts are end-of-year, placed at 1 January of the next year. The sex split, coverage and 90-90-90 are outputs | `interventions.make_art`, `ARTHoldCoverage`, `data/n_art.csv` |
| Viral suppression | Share of people on ART who are suppressed, re-applied to everyone on ART each step | *Assumption:* 80% in 2004. ZIMPHIA 2015-16 Table 10.3.B (15-64): men 82.5%, women 87.0%, held after 2016 | ZIMPHIA 2020 (89.0% / 91.0%) is the hold-out, so it is not an input (`use_zimphia2020=True` adds it) | `interventions.make_art` |
| PMTCT | Diagnosed pregnant women not on ART get prophylaxis; efficacy rises from sdNVP (~47%) to combination regimens (96%) | EMOD "Enter ART staging from PMTCT?" map (0.09 in 2000 → 0.95 in 2004 → 1 in 2007) and "Choose sdNVP or Combination" (mid 2008.4); sdNVP efficacy from HIVNET 012 (Guay et al., Lancet 1999) | Adapted from the Eswatini model's `pmtct.py`. Mothers on ART are protected by `sti.ART` (96%). No infant testing | `interventions.PMTCT` |
| VMMC | Procedures per year (a flow) among uncircumcised HIV-negative males 10-24, chosen at random | 2009-2019: EMOD campaign NChooser counts; 2020: 82,060 and 2021: 151,037 (National AIDS Council, via [malecircumcision.org](https://www.malecircumcision.org/news/vmmc-uptake-rebounds-zimbabwe)); 2024: 114,769 (PEPFAR, Tram et al. 2026); 2022-23 interpolated; held at 2024 after | **Decision:** EMOD's age range 10-24 means no medically circumcised men over ~30, though ZIMPHIA reports 6-12% at 30-49. EMOD's 53,743/yr COVID placeholder for 2020-21 is replaced | `interventions.AnnualVMMC`, `data/vmmc_annual.csv` |
| Traditional circumcision | Each male decided once, with probability 3% | ZIMPHIA 2015-16 / 2020: 1.9% / 3.2% non-medical circumcision among men 15-49 | **Decision:** EMOD used 10.3%, well above the surveys | `interventions.AnnualVMMC` |
| PrEP | Initiations per year (a flow); 6-month courses at 73% efficacy; offered to sexually active HIV-negative AGYW 15-24, sex workers, clients and people with >1 partner | 2016-2020: EMOD campaign NChooser (AGYW); 2021: ~31,000 and 2022: 79,500 ([PrEPWatch situation analysis](https://www.prepwatch.org/wp-content/uploads/2024/04/MOSAIC-3.2.1-Zimbabwe-CAB-PrEP-VCSA-FINAL-6Feb2024.pdf)); 2024: ~130,600 (PEPFAR PrEP_NEW implied by the amfAR factsheet); 2023 interpolated; 73% efficacy from EMOD (Partners PrEP) | **Decision:** 6-month courses so that the number on PrEP (~65k) is close to PEPFAR's 72,473 at end-2024 (EMOD used 90 days). Eligibility is wider than EMOD's high-risk AGYW, to match the programme counts used from 2021 | `interventions.make_prep`, `PrepInitiations`, `data/prep_initiations.csv` |

### Scenarios: baseline and baseline_2025

Both use the same calibrated parameters (the targets end in 2017). From 2025, `baseline` continues pre-2025 trends (2024 programme volumes held); `baseline_2025` multiplies them by the 2024 → 2025 changes in PEPFAR-supported services from the amfAR Zimbabwe PEPFAR 2025 factsheet (`context/ZWE_2025_factsheet.pdf`). The changes persist through 2035.

| Input | baseline_2025 multiplier | Derivation from the factsheet | Notes | Code |
|---|---|---|---|---|
| PrEP initiations | 0.716 | -37.1k of ~130.6k over all facility categories (-27% continuous, -25% intermittent, -73% dropped, +148 new) | | `interventions.SCENARIOS` |
| VMMC procedures | 0.52 | PEPFAR VMMC expenditure -48% (-$7.6M) | **Decision:** reported VMMCs fell 100%, but PEPFAR stopped collecting VMMC data in 2025 while some funding continued, so -48% (expenditure) is used. Set `vmmc=0` for -100% | `interventions.SCENARIOS` |
| Testing (general, symptomatic) | 0.913 | New diagnoses -8.7% (-5.0k of 57,305; -45% in community testing); tests performed +2% | Represented as less testing of undiagnosed people. ANC testing unchanged (HIV-positive pregnant women at ANC -2%) | `interventions.SCENARIOS` |
| Share of PLHIV on ART | 0.997 | TX_CURR Q4 2024 → Q4 2025: 1,214,535 → 1,211,326 (-0.3%) | New initiations fell 8% and returns to care 30%, but the number on treatment barely moved | `interventions.SCENARIOS` |
| Not represented | | Early infant testing -18%; HRH -7,233 staff; condom programming -97% and socio-economic/DREAMS -84% expenditure | No model counterpart | |

### Calibration targets and validation data

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| Prevalence by age and sex (target, weight 0.75) | Model averaged over 12 months centred on each survey's fieldwork midpoint; z-scores with σ = √(SE² + 0.02²) for 5-year strata, √(SE² + 0.01²) for 15-49 aggregates | ZDHS 2005-06, 2010-11, 2015 (DHS STATcompiler export with 95% CIs; identical to the ingest form's Obs-Prevalence, checked in `make_data.py`); ZIMPHIA 2015-16 Table 6.4.A (ages 0-64; CIs binomial with design effect 2) | Channel weights follow the EMOD ingest form's Analyzers sheet. Ingest form years 2006/2011/2015/2016 → fieldwork midpoints 2005.9 / 2010.9 / 2015.7 / 2016.2 | `targets.py`, `data/targets/prevalence.csv` |
| Adults on ART by sex (target, weight 0.10) | Model at 1 January after each data year; σ = 10% of the count | EMOD ingest form Obs-OnART, 2004-2017 | The total is an input, so this constrains the sex split, i.e. testing by sex | `data/targets/onart_by_sex.csv` |
| Population by age and sex (target, weight 0.10) | 2010, ages 0-64; σ = 5% | UN WPP 2024 | The ingest form also fitted population (2010, WPP 2012 revision) | `data/targets/population_wpp2024.csv` |
| Incidence (target, weight 0.05) | Annual incidence 15-24, 25-34, 35-49, 15-49 by sex; σ = √(SE² + 0.05²) (percentage points) | ZIMPHIA 2015-16 Table 5.3.B (the ingest form's Obs-Incidence values) | | `data/targets/incidence.csv` |
| Hold-out: ZIMPHIA 2020 | Never fitted and never an input; shown hollow on every dashboard | ZIMPHIA 2020 Tables 5.1 (incidence), 6.3 (prevalence), 9.1.B (90-90-90), 12.5 (circumcision) | | `make_data.HOLDOUT` |
| 90-90-90 (reported, not fitted) | Conditional: diagnosed / PLHIV, on ART / diagnosed, suppressed / on ART, by sex and age | ZIMPHIA 2015-16 Table 10.3.B; ZIMPHIA 2020 Table 9.1.B | | `data/targets/cascade.csv` |
| Circumcision (reported, not fitted) | Medical and traditional, men by age | ZIMPHIA 2015-16 Table 15.5.A; ZIMPHIA 2020 Table 12.5 | | `data/targets/circumcision.csv` |
| UNAIDS and programme reference series (not fitted) | PLHIV, new infections, AIDS deaths, prevalence; 2024 programme volumes | UNAIDS estimates 1990-2022 as bundled with STIsim (`zimbabwe_calib.csv`); AIDS deaths 2019 and 2024 (UNDP-Global Fund); PEPFAR 2024 tests, diagnoses, VMMC, PrEP (Tram et al., JAIDS 2026;101:1065-8) | UNAIDS figures are themselves model (Spectrum) estimates | `data/targets/unaids_reference.csv`, `programme_volumes.csv` |
| Calibration method | optuna TPE over the 12 parameters in `model.BOUNDS`, 300 trials × 2 seeds at 20,000 agents to 2018; best 10 re-run on 5 fresh seeds | | ~45 min on this laptop (estimate). Writes `params/calibrated.json` | `calibrate.py` |

### Main open issues

1. The uncalibrated model's epidemic peaks too late (prevalence rising to 2020) and too high. Zimbabwe's late-1990s decline is usually put down to partner reduction, which the model has no explicit mechanism for, only EMOD's condom curves. If calibration cannot bend the curve, a time-varying behaviour change (e.g. falling concurrency or partner formation after ~1998) may be needed.
2. VMMC ages 10-24 (EMOD's choice) leave no medically circumcised men over 30.
3. The 2025 VMMC multiplier: -48% (expenditure) or -100% (reported)?
4. Fertility and mortality come from STIsim's bundled WPP extract (10-year steps), not WPP 2024.
5. Testing is tied to forced ART numbers; test volumes are reported on the dashboards but not fitted.