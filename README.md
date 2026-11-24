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