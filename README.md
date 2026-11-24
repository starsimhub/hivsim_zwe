# Demo of Modeling for Policy - HIV in Zimbabwe

## Project Goals

1. Convert EMOD-HIV Zimbabwe model into HIVsim
   1. Perform preliminary calibration of HIVsim model for Zimbabwe. 
      1. Refer to the ingest form and campaign and other configuration files for setting up calibration targets.
   2. Resulting model files should go in zwe_policy_demo/zwe_hivsim
   3. Include a set of dashboards for showing how good the calibration is as well as to assist me with validating:
      1. Prevalence for all ages
      2. Prevalence by age and sex
      3. 90-90-90 metrics
      4. Interventions: VMMC, PrEP, testing, and ART
   4. Give me a version of the calibration that accounts for the 2025 changes shown in ZWE_2025_factsheet.pdf called baseline_2025 in addition to a normal baseline calibration
2. Design scenarios for replicating a recent study on the withdrawal of PEPFAR from Zimbabwe
   1. Create a separate script for running the baseline (PEPFAR world) + policy modeling scenarios (no PEPFAR world)

## Context

* context/ZWE_MIHPSA contains a set of EMOD-HIV configuration files for a project 
* tram2026projected.pdf and kht_abstract.md contain the text of a manuscript which I would like to replicate
* ZWE_2025_factsheet.pdf is from amfAR, a report on how things changed from 2024 to 2025