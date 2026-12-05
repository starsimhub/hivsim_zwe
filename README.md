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
      8. With the calibrated model, we should see HIV incidence and prevalence peak and begin to decrease somewhere between 2000 and 2010; the interventions that drive this should be expansion of testing, ART enrollment, and condom use. Hold off on adjusting behavior over time.
      9. The 10-24yr age gap in VMMC for EMOD is a known error; repair this before the calibration.
      10. Interpolating gaps in PrEPwatch data is acceptable
      11. ART distribution from 2004-2017 is a calibration target in the calibration_ingest_form - it is not a distribution quota described by the campaign file. The model should build the treatment cascade such that it meets the targets ART distribution levels from the ingest form.
      12. Testing frequency in EMOD is an emergent property, not something that is calibrated directly. If PEPFAR reported 1.46M cases, it is okay to tune down the testing frequency to be closer to that. But also that should be seen as a lower bound, continue to calibrate testing parameters but just don't go lower than 1.36M
   2. Give me a version of the calibration called baseline_2025 in addition to a "normal" baseline calibration. The difference between baseline_2025 and the normal baseline is that baseline_2025 accounts for the changes from the ZWE_2025_factsheet.pdf - decreases in PrEP, VMMC, ART, etc. These changes are very likely real and not included anywhere else in the configuration files. So let's have two versions of the model, one where the projections follow pre-2025 trends, and one which accounts for what happened to PEPFAR in 2025.
      1. VMMC should decrease by 100%, as reported.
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

### Calibration iteration 3

* Parameters to add to calibration
  * Add HIV mortality multiplier, as HIV mortality appears to be too low and we need the shape of the age-prevalence curves to shift
  * Add condom curve calibration
* Desired changes to prevalence distribution
  * all-ages prevalence 
    * all-ages prevalence is not high enough in 2005
      * possible fix: increase initial size of epidemic during seeding
      * possible fix: increase rate of spread or rate of partnerships among younger people
    * timing of all-ages prevalence peak - this should happen <= 2007
  * age-prevalence distribution 
    * in 2005 shows that prevalence is too low among all age groups
    * cohort should be aging - the peak of the age-prevalence curve should be shifting older over time
      * possible fix: allow for older 
  * age-incidence distribution
    * incidence is too high in both men and women in 2015
      * possible fix - calibrating condom use and art enrollment better
    * allow incidence to shift older over time
      * unsure what fix is
  * ART enrollment
    * numbers on ART are too low starting in 2010/2011 
      * fix: need to increase rate at which people are put on ART after diagnosis prior to 2016. By 2016 we should have universal test and treat meaning immediate enrollment on ART after diagnosis, but between 2010-2016 that rate needs to be higher
    * bizarre bump in enrollment rates among men that peaks around 2005 - I can't imagine this is real, instead we want a steady increase up to the years where we have PHIA data on % of diagnosed on ART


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

### Data sources

Every source the model or the dashboards use, what was taken from it and how it is used. **Use** is one of: *input* (drives the simulation), *target* (fitted in calibration), *hold-out* (compared on the dashboards, never fitted), *reference* (shown on the dashboards for checking, not fitted), *starting value* (where a calibrated parameter starts). The component tables below give the details for each value.

**PEPFAR scope.** PEPFAR figures (Tram et al. 2026 and the amfAR factsheet) count services at PEPFAR-supported sites only, not national totals. Where they are used as if national, this is marked.

**Verification.** *Read in full* means the numbers were transcribed from the document itself. *Search summary* means the numbers came from a web-search summary of the page and the document was not opened; these should be checked against the original before the results are relied on.

#### Provided with the project (`context/`)

| Source | What was taken | Use | Verification | Code / files |
|---|---|---|---|---|
| EMOD-HIV MIHPSA Zimbabwe model, `context/ZWE_MIHPSA` (cloned from [BershteynLab/ZWE_MIHPSA](https://github.com/BershteynLab/ZWE_MIHPSA), 2026-11-24): `InputFiles/Templates/campaign_ZWE_MIHPSA_2023.json` | Testing ramps (HCT uptake, symptomatic, ANC); the care cascade after diagnosis (staging, CD4/pregnancy/age eligibility, linkage, pre-ART, dropout, re-engagement); PMTCT timing and regimen switch; VMMC counts 2009-2019; PrEP counts 2016-2020; sex-work shares and timing | input; starting values (testing) | Read in full. The campaign's later VMMC and PrEP counts are **not used**: VMMC lines 2618 and 2642 (53,743/yr, 2019.5-2021.5) and 2666 (11,148,800 over 2021.5-2073.5, ~214,400/yr); PrEP lines 2846-2966 (44,035, 44,035, 37,144, 44,303, 45,084 for 2021-2025, then ~45,000/yr). Outside counts replace them (see the VMMC and PrEP rows) | `make_data.emod_nchooser`, `interventions.py`, `model.make_network` |
| Same: `InputFiles/Templates/config.json`, `PFA_Overlay.json` | Acute and AIDS-stage infectivity multipliers, acute duration, condom efficacy; COMMERCIAL condom-use curve | input | Read in full | `model.make_hiv`, `make_data.make_condoms` |
| Same: `resampled_parameter_sets.csv` (best-likelihood row) | Condom-use sigmoids by relationship type; base infectivity, male-to-female multipliers, LOW-risk share, concurrency | input (condoms); starting values (the rest) | Read in full | `make_data.make_condoms`, `model.PARS` |
| Same: `Data/calibration_ingest_form_ZWE_2022-07-15.xlsm` | Obs-OnART (adults on ART by sex, 2004-2017); Obs-Prevalence (used only to check the DHS export); channel weights (Analyzers sheet) | target (ART by sex); loss weights | Read in full | `make_data.make_art`, `make_data.make_targets`, `targets.WEIGHTS` |
| ICF, The DHS Program STATcompiler ([statcompiler.com](https://www.statcompiler.com)), export `STATcompilerExport20261124_15721_ZIM_HIV_prev_by_age.xlsx`: Zimbabwe DHS 2005-06, 2010-11, 2015 (ZIMSTAT and ICF) | HIV prevalence by sex and 5-year age with 95% CIs | target | Read in full; matches the ingest form to 4 decimals (checked in `make_data.py`) | `data/raw/surveys/dhs_statcompiler_prevalence.csv` |
| Ministry of Health and Child Care (MOHCC), Zimbabwe. *Zimbabwe Population-based HIV Impact Assessment (ZIMPHIA) 2015-2016: Final Report.* Harare: MOHCC; August 2019 | Prevalence (Table 6.4.A), incidence (5.3.B), 90-90-90 (10.3.B), circumcision (15.5.A), age at first sex (15.3.A) | target (prevalence, incidence); input (viral suppression, sexual debut); reference (90-90-90, circumcision) | Read in full | `data/raw/surveys/zimphia_*.csv`, `interventions.make_art`, `model.make_network` |
| MoHCC. *Zimbabwe Population-based HIV Impact Assessment 2020 (ZIMPHIA 2020): Final Report.* Harare: MoHCC; December 2021 | Prevalence (Table 6.3), incidence (5.1), 90-90-90 (9.1.B), circumcision (12.5), non-medical circumcision among men 15-49 | hold-out; input (traditional-circumcision share, with ZIMPHIA 2015-16) | Read in full | `data/raw/surveys/zimphia_*.csv`, `make_data.HOLDOUT` |
| amfAR. *Zimbabwe PEPFAR 2025 Data Release* (factsheet, `context/ZWE_2025_factsheet.pdf`) | 2024 → 2025 changes in PEPFAR-supported PrEP initiations, VMMCs, testing, diagnoses, ART initiations (-8%), returns to treatment (-30%) and TX_CURR; TX_CURR Q4 2024 and Q4 2025 | input (2024 PrEP initiations, back-calculated; the `baseline_2025` multipliers); reference (TX_CURR) | Read in full (Zimbabwe figures read from the charts on pp. 3-4). **PEPFAR-supported sites only** | `make_data.make_prep`, `interventions.SCENARIOS`, `data/targets/programme_volumes.csv` |
| Tram KH, Sherwood J, Mahaka I, Cameron M, Honermann B, Beyrer C, Ratevosian J. Projected effect of US PEPFAR withdrawal on Zimbabwe and implications for the global HIV response. *J Acquir Immune Defic Syndr* 2026;101(10):1065-8 (`context/tram2026projected.pdf`) | 2024 PEPFAR volumes: 1.46M HIV tests, 57,305 diagnoses, 114,769 VMMCs, 72,473 on PrEP at end-2024 | input (2024 VMMC count); reference (the rest) | Read in full. **PEPFAR-supported only** | `make_data.make_vmmc`, `data/targets/programme_volumes.csv` |

#### Brought in from outside the project

| Source | What was taken | Use | Verification | Code / files |
|---|---|---|---|---|
| United Nations, Department of Economic and Social Affairs, Population Division. *World Population Prospects 2024*, Medium variant ([CSV downloads](https://population.un.org/wpp/Download/Standard/CSV/), downloaded 2026-11-24): `PopulationByAge5GroupSex`, `Demographic_Indicators` | Population by sex and 5-year age; net migration per year | input (1980 age structure and scale; migration); target (2010 population by age and sex, 0-64); reference (population over time) | Downloaded; Zimbabwe rows kept as `data/raw/wpp2024/` | `make_data.make_demography` |
| UN WPP fertility and mortality as bundled with STIsim (`stisim/tests/test_data/zimbabwe_asfr.csv`, `zimbabwe_deaths.csv`; stisim `v4` @ `9fe22a2`) | Age-specific fertility, 1980-2030; all-cause death probabilities by sex and age, 1970-2030 (every 10 years) | input | Copied from STIsim; the WPP revision is not stated in STIsim | `data/raw/stisim_wpp/`, `make_data.make_demography` |
| UNAIDS estimates as bundled with STIsim (`stisim/tests/test_data/zimbabwe_calib.csv`) | PLHIV, new infections, AIDS deaths (to 2018), prevalence (all ages: PLHIV ÷ total population), 1990-2022 | weak target (all-ages prevalence 1990-2004, before the first survey); reference (the rest) | Copied from STIsim; the UNAIDS estimate round is not stated in STIsim. These are Spectrum model estimates, not data | `data/targets/unaids_reference.csv`, `targets.UNAIDS_YEARS` |
| Zimbabwe National Statistics Agency (ZIMSTAT), 2012 census and 2022 census (preliminary), as reported in [The Herald, "Zim population now stands at 15 million"](https://www.herald.co.zw/?p=631725) | Totals: 13,061,239 (2012), 15,178,979 (2022, preliminary) | reference (demography dashboard) | Search summary. Another report quotes ZIMSTAT's 2012 total as 13,061,329; neither has been checked against the [ZIMSTAT 2022 census report](https://www.zimstat.co.zw/wp-content/uploads/publications/Population/population/phc2022/2022_PHC_Report_27012023_Final.pdf) | `data/targets/population_census.csv` |
| UNDP and Global Fund. [*The UNDP and Global Fund Project Annual Report 2024*](https://www.undp.org/zimbabwe/publications/undp-and-global-fund-project-annual-report-2024) (Zimbabwe) | People on ART at end-2023 (1,226,400); AIDS deaths 23,970 (2019) and 17,100 (2024) | reference | Search summary | `data/targets/programme_volumes.csv`, `data/targets/unaids_reference.csv` |
| UNDP and Global Fund. [*2025 Annual Report – Zimbabwe*](https://www.undp.org/node/596086) | People on ART at end-2025: 1,230,298 (94.95% of 1,295,675 PLHIV) | reference | Search summary | `data/targets/programme_volumes.csv` |
| Kripke K, Okello V, Maziya V, et al. Modeling impact and cost-effectiveness of increased efforts to attract voluntary medical male circumcision clients ages 20–29 in Zimbabwe. *PLoS ONE* 2016;11(10):e0164144 ([doi:10.1371/journal.pone.0164144](https://doi.org/10.1371/journal.pone.0164144)), S1 Table | National VMMCs by client age (10-14 ... 45-49, 50+) and year, 2009-2014, from Zimbabwe MoHCC programme records (30-49 split by Malawi's PEPFAR FY2013 ages, per the paper) | input (VMMC client age distribution 2009-2014); reference (national totals) | S1 Table downloaded from the journal and read in full | `data/raw/vmmc/kripke2016_s1_vmmc_by_age_zwe.xlsx`, `make_data.vmmc_age_shares` |
| Peck ME, Ong K, Lucas T, et al. Preventing HIV among adolescent boys and young men through PEPFAR-supported voluntary medical male circumcision in 15 sub-Saharan African countries, 2018–2021. *AIDS Educ Prev* 2023;35(Suppl A):67 ([doi:10.1521/aeap.2023.35.suppA.67](https://doi.org/10.1521/aeap.2023.35.suppA.67)), Table 1 | Percent of PEPFAR-supported VMMCs aged 10-14, 15-19, 20-24, 25+, Zimbabwe, FY2018-2021; the 2020 change of minimum age from 10 to 15 | input (VMMC client age distribution 2018 on) | Zimbabwe row transcribed from the PMC HTML table. PEPFAR-supported VMMCs only | `data/raw/vmmc/peck2023_table1_zwe.csv`, `make_data.vmmc_age_shares` |
| National AIDS Council figures as reported by [malecircumcision.org, "VMMC uptake rebounds in Zimbabwe"](https://www.malecircumcision.org/news/vmmc-uptake-rebounds-zimbabwe) | VMMCs performed: 82,060 (2020), 151,037 (2021) | input | Search summary | `make_data.make_vmmc` |
| [PrEPWatch / MOSAIC, *Zimbabwe CAB PrEP values clarification and situation analysis*, Feb 2024](https://www.prepwatch.org/wp-content/uploads/2024/04/MOSAIC-3.2.1-Zimbabwe-CAB-PrEP-VCSA-FINAL-6Feb2024.pdf) | Oral PrEP initiations: >79,500 in 2022, "a 155% increase from 2021" | input (2022; and 2021 ≈ 31,000, **back-calculated** as 79,500 / 2.55, not a reported figure) | Search summary | `make_data.make_prep` |
| Guay LA et al. Intrapartum and neonatal single-dose nevirapine compared with zidovudine for prevention of mother-to-child transmission of HIV-1 in Kampala, Uganda: HIVNET 012 randomised trial. *Lancet* 1999;354:795-802 | Single-dose nevirapine efficacy, ~47% | input (PMTCT efficacy before ~2008) | From memory; not re-checked against the paper | `interventions.PMTCT` |
| STIsim `v4` defaults (stisim @ `9fe22a2`) | Natural-history durations, coital acts, partner age-gap preferences, high-risk group shares, ART efficacy | input | Software defaults | `model.py` |
| Eswatini HIVsim model (`hiv_shocks_cea/model_v4`: `prep_initiations.py`, `pmtct.py`) | Code structure only (PrEP initiations as a flow; PMTCT prophylaxis); no Eswatini data values | — | — | `interventions.PrepInitiations`, `interventions.PMTCT` |

No source supplied the 1980 seeding prevalences; they are an *assumption* (see the tables below).

### Demography

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| Initial population | 30,000 agents in 1980, aged by 5-year group, scaled to the national total of 7.04M (pop_scale ≈ 235) | UN WPP 2024, population by 5-year age and sex, Medium variant, 1980 | WPP 2024 runs ~6% above the 2012 and 2022 censuses (ZIMSTAT: 13,061,239 and 15,178,979 preliminary); both are shown on the demography dashboard | `make_data.make_demography`, `data/zimbabwe_age_1980.csv` |
| Fertility | Age-specific fertility rates drive stisim's pregnancy module (which also feeds ANC testing and mother-to-child transmission) | UN WPP births per 1,000 women by 5-year age, 1980-2030 every 10 years (the file bundled with STIsim, `tests/test_data/zimbabwe_asfr.csv`) | *Decision:* the WPP 2024 fertility/life-table bulk files (150-300 MB each) were too slow to download here, so STIsim's bundled WPP extract is used instead. Interpolated between decades; held at 2030 values after | `data/zimbabwe_asfr.csv` |
| Background mortality | Annual death probability by sex and 5-year age, with the AIDS excess removed (HIVsim models AIDS deaths itself) | UN WPP all-cause mortality as bundled with STIsim (`zimbabwe_deaths.csv`, 1970-2030 every 10 years); AIDS hump removed with `stisim.data.data_utils.dedup_deaths` (log-linear between 1980 and 2030 anchors, rates only ever lowered) | *Back-calculated.* For each sex and age band, the rates for 1990, 2000, 2010 and 2020 are replaced by the log-linear line between the 1980 and 2030 anchors where that is lower; everything removed is treated as AIDS (e.g. 77% of the rate for men 35-39 in 2000, 24% for children 1-4). The method assumes all excess over that line is AIDS, so non-AIDS excess mortality of the 2000s (economic collapse, the 2008-09 cholera outbreak) is removed too; the 2030 anchor is a WPP projection, so some AIDS mortality may remain in it. Applied to WPP's population, the removed deaths are ~103,000 in 2000 and ~70,000 in 2010 (UNAIDS AIDS deaths: 120,000 and 54,000); the model must put these back as its own AIDS deaths, or adults are over-counted | `make_data.make_demography`, `data/zimbabwe_deaths.csv` |
| Migration | Net migrants per year added or removed (`model.AgeMigration`, a subclass of stisim's `Migration`), drawn by age and sex in proportion to the WPP emigration profile | UN WPP 2024 demographic indicators, `NetMigrations` (totals); age-sex profile back-calculated from WPP 2024 population by 5-year age and sex and the WPP all-cause death probabilities above (residual method, 2000-2020) | Includes the +390,000 return migration of 1980 (independence); net migration 1990-2024 ranges from -244,000 to +76,000 a year. *Back-calculated profile:* emigration peaks at ages 15-30 (men 20-24: ~26 per 1,000 a year); ages 45+ show small net gains (partly survival error from the 10-yearly mortality anchors) and get weight 0; 0-4 takes the 5-9 rate. *Decision:* stisim's `Migration` picks emigrants regardless of age, which left the 2010 population with too few children and up to twice WPP's adults aged 35-54 | `make_data.migration_age_profile`, `data/zimbabwe_migration.csv`, `data/migration_age_profile.csv` |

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
| General-population testing | Annual test probability for undiagnosed, sexually active people 15+: `test_max / (1 + exp(-(t - test_mid)))` from 1990; men × `rel_test_m`; × 1.5 from mid-2016 | EMOD campaign "HCTUptakePostDebut" (calibrated in EMOD: Max 0.5, Mid 2010.4) and "Consider increased testing uptake (after 2016?)". **Calibrated** here too (`test_max`, `test_mid`, `rel_test_m`): testing drives diagnosis and so the number on ART, which is fitted to the ingest form | **Decision:** testing must give at least 1.36M tests in 2024 (a one-sided term in the loss; goal 1.1.12), since PEPFAR's 1.46M HTS_TST counts **PEPFAR-supported tests only** and is a lower bound on national testing. Model tests are tests of undiagnosed people. The 1.5× post-2016 boost is an *assumption* | `interventions.make_testing`, `targets.TESTS_FLOOR` |
| Symptomatic testing | Undiagnosed people with CD4 < 200, annual probability 0.25 → 0.55 (mid 2000); a second chance at 0.5 from mid-2016 | EMOD "TestingOnSymptomatic" ramp and "Consider increased symptomatic presentation" | | `interventions.make_testing` |
| ANC testing | Pregnant women in their first 13 weeks; per-pregnancy coverage 0 → 91.5% (logistic, mid 2006) | EMOD "ANC/PMTCT: Uptake of Diagnostic Testing at ANC" (Max 0.915, Mid 2006, Rate 0.7136) | | `interventions.make_testing` |
| ART | An output of EMOD's care cascade, with no ART numbers as input. After diagnosis: 90% are staged; eligible people link to ART (probability 0 → 0.95, mid 2004), others to pre-ART (0.76 → 0.96, mid 2006.8), where 25% are lost every 6 months and the rest start once eligible. Eligibility: CD4 < 200 from 2002, < 350 from 2010, < 500 from 2013; pregnant women from 2013; children < 5 (< 15 from 2013); everyone from 2016, with same-day ART for the newly diagnosed from mid-2016. Time on ART is exponential, mean 20 years; of those who stop, 25% are lost for good (from 2016 they return at once) and 75% go back to testing (from mid-2016 half return at once). People back in testing are retested at the general-population rate and linked again | EMOD campaign events "ARTStaging", "LinkingToART", "LinkingToPreART", "OnPreART", "OnART", "LostForever", "Consider immediate ART", "Consider not lost forever", "Consider not dropping" (values as in the description). Fitted to the ingest form's Obs-OnART (adults by sex, 2004-2017; goal 1.1.11) | **Decision:** EMOD's ~2-month delay to initiation is left out; WHO-stage and TB eligibility are approximated by the CD4 thresholds. STIsim's default time on ART (lognormal, mean 3 years) is replaced by EMOD's 20 years. National and PEPFAR counts after 2017 are reference points only | `interventions.ARTCascade`, `model.make_hiv` |
| Viral suppression | Share of people on ART who are suppressed, re-applied to everyone on ART each step | *Assumption:* 80% in 2004. ZIMPHIA 2015-16 Table 10.3.B (15-64): men 82.5%, women 87.0%, held after 2016 | ZIMPHIA 2020 (89.0% / 91.0%) is the hold-out, so it is not an input (`use_zimphia2020=True` adds it) | `interventions.make_art` |
| PMTCT | Diagnosed pregnant women not on ART get prophylaxis; efficacy rises from sdNVP (~47%) to combination regimens (96%) | EMOD "Enter ART staging from PMTCT?" map (0.09 in 2000 → 0.95 in 2004 → 1 in 2007) and "Choose sdNVP or Combination" (mid 2008.4); sdNVP efficacy from HIVNET 012 (Guay et al., Lancet 1999) | Adapted from the Eswatini model's `pmtct.py`. Mothers on ART are protected by `sti.ART` (96%). No infant testing | `interventions.PMTCT` |
| VMMC | Procedures per year (a flow), split across 5-year age bands 10-14 ... 50-54 by that year's client age distribution; within a band, uncircumcised HIV-negative males chosen at random | 2009-2019: EMOD campaign NChooser counts; 2020: 82,060 and 2021: 151,037 (National AIDS Council, via [malecircumcision.org](https://www.malecircumcision.org/news/vmmc-uptake-rebounds-zimbabwe)); 2024: 114,769 (PEPFAR VMMC_CIRC, Tram et al. 2026); 2022-23 interpolated; held at 2024 after. Client ages: 2009-2014 national MoHCC counts by age (Kripke et al. 2016, S1 Table); 2018-2021 PEPFAR-supported VMMCs by age (Peck et al. 2023, Table 1); 2015-2017 linear between them; 2022 on as FY2021 | **Decision:** ages by reported client age replace EMOD's 10-24, a known error in the EMOD campaign (goal 1.1.9); a flat 10-49, tried first, spread procedures evenly by age, unlike ZIMPHIA. *Back-calculated:* Peck's 25+ is split as the 2014 MoHCC counts were; MoHCC's 30-49 split is itself Malawi's (per Kripke); PEPFAR fiscal years (Oct-Sep) are labelled by the calendar year they end in; 2015-2017 are interpolated. MoHCC's totals differ from EMOD's mid-year windows mostly in 2013.5-2014.5; see open issue 8. The 2024 count is **PEPFAR-supported only**, used as the national total (no national 2024 figure found), so it may undercount. The campaign's 2020-21 (53,743/yr) and post-2021 (~214,400/yr) counts are replaced by the reported ones above | `interventions.AnnualVMMC`, `data/vmmc_annual.csv` |
| Traditional circumcision | Each male decided once, with probability 3% | ZIMPHIA 2015-16 / 2020: 1.9% / 3.2% non-medical circumcision among men 15-49 | **Decision:** EMOD used 10.3%, well above the surveys | `interventions.AnnualVMMC` |
| PrEP | Initiations per year (a flow); 6-month courses at 73% efficacy; offered to sexually active HIV-negative AGYW 15-24, sex workers, clients and people with >1 partner | 2016-2020: EMOD campaign NChooser (AGYW); 2022: 79,500 and 2021: ~31,000 (back-calculated from "a 155% increase from 2021") ([PrEPWatch situation analysis](https://www.prepwatch.org/wp-content/uploads/2024/04/MOSAIC-3.2.1-Zimbabwe-CAB-PrEP-VCSA-FINAL-6Feb2024.pdf)); 2024: ~130,600 (PEPFAR PrEP_NEW back-calculated from the amfAR factsheet's 2025 changes: 34,000/0.27 + 73/0.25 + 3,200/0.73); 2023 interpolated; 73% efficacy from EMOD (Partners PrEP) | **Decision:** the 2024 count is **PEPFAR-supported only**, used as the national total. 6-month courses so that the number on PrEP (~65k) is close to PEPFAR's 72,473 at end-2024 (EMOD used 90 days). Eligibility is wider than EMOD's high-risk AGYW, to match the programme counts used from 2021 | `interventions.make_prep`, `PrepInitiations`, `data/prep_initiations.csv` |

### Scenarios: baseline and baseline_2025

Both use the same calibrated parameters (the targets end in 2024). From 2025, `baseline` continues pre-2025 trends (2024 programme volumes held, the cascade unchanged); `baseline_2025` multiplies them by the 2024 → 2025 changes in PEPFAR-supported services from the amfAR Zimbabwe PEPFAR 2025 factsheet (`context/ZWE_2025_factsheet.pdf`). The changes persist through 2035. **Decision:** the factsheet's changes are for PEPFAR-supported sites, but they are applied to all of the model's PrEP, VMMC, testing and ART linkage. That overstates the effect unless PEPFAR delivers nearly all of each service.

| Input | baseline_2025 multiplier | Derivation from the factsheet | Notes | Code |
|---|---|---|---|---|
| PrEP initiations | 0.716 | -37.1k of ~130.6k over all facility categories (-27% continuous, -25% intermittent, -73% dropped, +148 new) | | `interventions.SCENARIOS` |
| VMMC procedures | 0 | Reported PEPFAR VMMCs -100% | As specified in goal 1.2.1. PEPFAR stopped collecting VMMC data in 2025 while VMMC expenditure fell 48% (-$7.6M); `vmmc=0.52` is the alternative | `interventions.SCENARIOS` |
| Testing (general, symptomatic) | 0.913 | New diagnoses -8.7% (-5.0k of 57,305; -45% in community testing); tests performed +2% | Represented as less testing of undiagnosed people. ANC testing unchanged (HIV-positive pregnant women at ANC -2%) | `interventions.SCENARIOS` |
| ART initiation and return | 0.92 (`art_link`), 0.70 (`art_return`) | Newly initiated on treatment -8% (-4.5k) and patients returned to treatment -30% (-2.1k), continuous facilities | `art_link` multiplies linkage of the newly diagnosed and of pre-ART patients; `art_return` the return of people who stopped ART. TX_CURR barely moved (1,214,535 → 1,211,326, -0.3%); shown on the dashboards for comparison | `interventions.SCENARIOS`, `ARTCascade` |
| Not represented | | Early infant testing -18%; HRH -7,233 staff; condom programming -97% and socio-economic/DREAMS -84% expenditure | No model counterpart | |

### Calibration targets and validation data

| Model component | How it works | Data provenance | Notes | Code |
|---|---|---|---|---|
| Prevalence by age and sex (target, weight 0.75) | Model averaged over 12 months centred on each survey's fieldwork midpoint; z-scores with σ = √(SE² + 0.02²) for 5-year strata, √(SE² + 0.01²) for 15-49 aggregates | ZDHS 2005-06, 2010-11, 2015 (DHS STATcompiler export with 95% CIs; identical to the ingest form's Obs-Prevalence, checked in `make_data.py`); ZIMPHIA 2015-16 Table 6.4.A (ages 0-64; CIs binomial with design effect 2) | Channel weights follow the EMOD ingest form's Analyzers sheet. Ingest form years 2006/2011/2015/2016 → fieldwork midpoints 2005.9 / 2010.9 / 2015.7 / 2016.2 | `targets.py`, `data/targets/prevalence.csv` |
| Adults on ART by sex (target, weight 0.10) | Model at 1 January after each data year; σ = 10% of the count | EMOD ingest form Obs-OnART, 2004-2017 | As in EMOD, the number on ART is an output of the cascade and this is its target (goal 1.1.11) | `data/targets/onart_by_sex.csv` |
| Population by age and sex (target, weight 0.10) | 2010, ages 0-64; σ = 5% | UN WPP 2024 | The ingest form also fitted population (2010, WPP 2012 revision) | `data/targets/population_wpp2024.csv` |
| Incidence (target, weight 0.05) | Annual incidence 15-24, 25-34, 35-49, 15-49 by sex; σ = √(SE² + 0.05²) (percentage points) | ZIMPHIA 2015-16 Table 5.3.B (the ingest form's Obs-Incidence values) | | `data/targets/incidence.csv` |
| Hold-out: ZIMPHIA 2020 | Never fitted and never an input; shown hollow on every dashboard | ZIMPHIA 2020 Tables 5.1 (incidence), 6.3 (prevalence), 9.1.B (90-90-90), 12.5 (circumcision) | | `make_data.HOLDOUT` |
| 90-90-90 (reported, not fitted) | Conditional: diagnosed / PLHIV, on ART / diagnosed, suppressed / on ART, by sex and age | ZIMPHIA 2015-16 Table 10.3.B; ZIMPHIA 2020 Table 9.1.B | | `data/targets/cascade.csv` |
| Circumcision (reported, not fitted) | Medical and traditional, men by age | ZIMPHIA 2015-16 Table 15.5.A; ZIMPHIA 2020 Table 12.5 | | `data/targets/circumcision.csv` |
| UNAIDS all-ages prevalence before the surveys (weak target, weight 0.10) | Annual, 1990-2004, model at mid-year; σ = 15% of the estimate | UNAIDS estimates as bundled with STIsim (`zimbabwe_calib.csv`) | *Decision:* no survey constrains the epidemic before late 2005, so without this the calibration matched the surveys with an epidemic that peaked in 2013-16 (goal 1.1.8 asks for a peak in 2000-2010). These are Spectrum estimates, not data, hence the wide σ | `targets.UNAIDS_YEARS`, `targets.REL_SD_UNAIDS` |
| UNAIDS and programme reference series (not fitted) | PLHIV, new infections, AIDS deaths, prevalence after 2004 and the other UNAIDS series; people on ART after 2017; 2024 programme volumes | UNAIDS estimates 1990-2022 as bundled with STIsim (`zimbabwe_calib.csv`); AIDS deaths 2019 and 2024, on ART end-2023 and end-2025 (UNDP-Global Fund); PEPFAR TX_CURR Q4 2024/2025 (amfAR); PEPFAR 2024 tests, diagnoses, VMMC, PrEP (Tram et al., JAIDS 2026;101:1065-8) | UNAIDS figures are themselves model (Spectrum) estimates | `data/targets/unaids_reference.csv`, `programme_volumes.csv` |
| HIV tests in 2024 (floor, weight 0.10) | Zero when model tests ≥ 1.36M; otherwise z = shortfall / (5% of 1.36M) | Goal 1.1.12, from PEPFAR's 1.46M HTS_TST in 2024 (Tram et al. 2026), a lower bound on national testing | | `targets.TESTS_FLOOR` |
| Calibration method | optuna TPE over the 12 parameters in `model.BOUNDS`, 300 trials × 2 seeds at 20,000 agents, 1980-2024; best 10 re-run on 5 fresh seeds | | Writes `params/calibrated.json` | `calibrate.py` |

### Main open issues

1. The uncalibrated model's epidemic peaks too late (prevalence rising to 2020) and too high. Zimbabwe's late-1990s decline is usually put down to partner reduction, which the model has no explicit mechanism for, only EMOD's condom curves. Goal 1.1.8: the calibrated model should peak and begin to decline between 2000 and 2010, driven by testing, ART and condom use, with no behaviour change over time for now.
2. ~~VMMC ages~~: resolved by reported client ages (goal 1.1.9; MoHCC 2009-2014, PEPFAR 2018-2021).
3. ~~The 2025 VMMC multiplier~~: resolved, -100% (goal 1.2.1).
4. Fertility and mortality come from STIsim's bundled WPP extract (10-year steps), not WPP 2024.
5. Testing drives diagnosis and so the number on ART; test volumes are held above a 1.36M floor in 2024 but otherwise not fitted. The only test volume available (1.46M, 2024) is PEPFAR-supported tests, not the national total.
6. PEPFAR-only counts stand in for national totals for VMMC and PrEP in 2024, and the `baseline_2025` multipliers apply PEPFAR-site changes to all services. National 2024 totals (e.g. from MoHCC or UNAIDS Global AIDS Monitoring reports) would fix both.
7. Several values outside `context/` came from web-search summaries and have not been checked against the original documents (see *Verification* in [Data sources](#data-sources)).
8. VMMC totals 2009-2014 (decided 2026-12-05: keep EMOD's counts, no half-year shift; Kripke et al. 2016 kept as a reference). EMOD's NChooser windows run mid-year to mid-year (e.g. 2013.5-2014.5, used here as calendar 2014) and target ages 10-24 only. Aligned to the same windows, EMOD is within ~5% of MoHCC's ages 10-24 counts in 2011-2013 (Kripke S1 Table), above both MoHCC series in 2009-10 and below them in 2013.5-2014.5 (110,163 against 139,128 for ages 10-24 and 160,570 for all ages). With EMOD's counts, medical circumcision among men 15-49 in ZIMPHIA 2015-16 is 8.0% in the model against 12.4%; with MoHCC's calendar-year totals it is 11.5%. Medical circumcision at 40+ (ZIMPHIA 5-9%) is under-predicted either way: there is no pre-2009 (non-programme) medical circumcision in the model.

### Model adjustments to be made before attempting to recalibrate

* Obvious to me that the VMMC distribution is incorrect. This is something that 