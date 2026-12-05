# Bias from Diagnostic Timing Mismatch in Critical-Care Oncology

**A methodological dissection of the short-term mortality association in ICU patients with stage IV lung cancer using time-varying Cox regression**

This repository contains the full, reproducible code (SQL + R) behind the manuscript of the same name. It shows how a diagnosis recorded only during follow-up — and whose recording is conditional on the patient having survived the index admission — can produce a directionally wrong, **spurious protective** association with death when analysed as a time-fixed baseline characteristic, and how time-varying methods correctly reposition the estimate.

---

## 1. Background and motivation

When a variable changes status during follow-up (a *time-varying* variable), classifying exposure by final status rather than by the time the status changed introduces bias. Patients who die early have fewer opportunities to acquire the exposure and are preferentially assigned to the unexposed group, inflating the apparent benefit of exposure. The time before a diagnosis can be recorded is **immortal time**; mishandling it causes *immortal time bias* (also called time-dependent bias or survivor treatment selection bias).

The problem is especially severe with administrative diagnostic codes: the time a code is recorded is not the time the condition began. Some anxiety diagnoses in this study first appear in hospitalisations **after** ICU admission, and the existence of those records presupposes survival of the index ICU stay — a form of time reversal and reverse causation.

This study takes **diagnostic timing mismatch itself** as the object of study and, following the two-part design of Shintani et al. (2009), dissects the bias step by step and quantifies it under known true effects.

## 2. Study design

A single-centre, retrospective, two-part methodological study based on **MIMIC-IV v3.0** (Beth Israel Deaconess Medical Center).

- **Part I — Real cohort (n = 1356).** Patients are classified by the timing of the anxiety diagnosis relative to ICU admission into four groups. Within the same population and outcome, only the exposure definition and analytic method vary. Three benign diagnoses (cataract, osteoarthritis, benign prostatic hyperplasia) serve as **negative controls**.
- **Part II — Plasmode simulation (27 scenarios × 1000 replicates).** The real eight-covariate matrix is used as the skeleton; a baseline Cox without exposure is fitted, then exposure and death times are regenerated under known true effects (true HR = 1.0, 1.5, 2.0; diagnostic delay median = 3, 7, 14 days; proportion with delayed diagnosis = 10%, 20%, 30%). A subject is observed as a future diagnosis only if they survive to their random diagnosis time, naturally reproducing survivor selection.

### Four-class timing groups

| Code-level factor (in data) | Display label | Meaning |
|---|---|---|
| `0_none` | None | No anxiety diagnosis |
| `1_prior` | Prior | Diagnosed before ICU admission (defensible baseline marker) |
| `2_index_only` | Index-only | Diagnosed only during the index hospitalisation |
| `3_future` | Future | First diagnosed in a later hospitalisation |

## 3. Repository structure

```
anxiety-timing-mismatch/
├── README.md
├── LICENSE
├── .gitignore
├── anxiety-timing-mismatch.Rproj
├── R/                     # Analysis, run in numeric order
│   ├── 01_setup_read_check.R
│   ├── 02_power_mde.R
│   ├── 03_naive_ladder.R
│   ├── 04_negative_control.R
│   ├── 05_adjusted_models.R
│   ├── 06_timevarying_cox.R
│   ├── 07_plasmode_simulation.R
│   ├── 08_figures.R
│   ├── 09_forest_cox_landmark.R
│   ├── 10_flow_diagram.R
│   ├── 11_endogenous_simulation.R
│   ├── 12_dx_time_perturbation.R
│   └── 13_censoring_zero_followup.R
├── SQL/                   # PostgreSQL cohort build
│   ├── 00_cohort_minimal.sql    # Minimal build: wide table + adv_timed only (388 lines)
│   ├── 01_cohort_full.sql       # Full build with QA and supplementary analyses (one-click)
│   ├── 02_cohort_fast.sql       # Final fast build
│   └── step0…step5*.sql         # Step-by-step teaching versions
├── data/                  # Patient-level CSV goes here (NOT committed)
├── output/                # Simulation results and intermediate objects
└── figures/               # Publication figures (reference copies included)
```

## 4. Reproducibility

### Prerequisites

- **R ≥ 4.5.1** with packages: `survival`, `MASS`, `logistf`, `dplyr`, `ggplot2` (the scripts install missing packages automatically).
- A **PostgreSQL** instance with MIMIC-IV v3.0 loaded, and a **credentialed PhysioNet account** (see Section 7).

### Steps

1. **Build the cohort.** In pgAdmin / psql, open and run `SQL/00_cohort_minimal.sql` for the fastest path (it builds only the wide table and the `adv_timed` flag); use `01_cohort_full.sql` if you also need the QA checks and supplementary analyses. The final section adds the `adv_timed` flag to the export table and prints a check that should return 1096 (`adv_timed = 1`) and 260 (`adv_timed = 0`). Both scripts produce identical numbers.
2. **Export the data.** Run `SELECT * FROM tmp_analysis;` and save the result as `analysis_cohort.csv` inside the `data/` directory (placing it in the project root also works). The file is patient-level and is **excluded from version control** by the PhysioNet DUA.
3. **Run the analyses.** Source the R scripts in numeric order `01` → `13`. Every script self-locates the data and the `output/` and `figures/` folders, so it works whether you open the RStudio project or source an individual script from any working directory.
   - Scripts `07` and `11` default to a fast `smoke` run. Set `RUN_MODE <- "full"` to reproduce the complete 27 × 1000 plasmode grid (`07`, writes `output/sim_results_grid.csv`) and the 1000-replicate endogenous simulation (`11`, writes `output/endogenous_sim.csv`).
   - Scripts `12` and `13` provide the diagnosis-time perturbation and the censoring/zero-follow-up sensitivity analyses.
4. Figures are written to `figures/` (both 600-dpi PNG and vector PDF); intermediate objects and result tables go to `output/`.

## 5. Key results (all audited)

- **Biased time-fixed ladder (OR vs none).** Future-only: 0.09 / 0.15 (28 / 90 day, strong spurious protection) → ever: 0.93 → excluding future: 1.22 / 1.26 → prior-only: 1.24 / 1.35.
- **Adjusted baseline analysis (prior vs none, n = 935; eight covariates).** 28-day OR 1.55 (0.93–2.56); 90-day OR 1.68 (1.03–2.75; Firth 1.66).
- **Time-fixed Cox.** Future HR 0.09 / 0.17; pooled ever-adjusted HR still 1.00 / 0.96 — adjustment cannot correct misallocated person-time.
- **Time-varying Cox (primary).** Adjusted HR 1.35 (1.05–1.73, p = 0.019) and 1.33 (1.08–1.63, p = 0.007); proportional hazards satisfied (Schoenfeld p = 0.458 / 0.726). Excluding index-only gives directionally concordant 1.40 / 1.37.
- **Negative controls.** Future groups of the three benign diagnoses have zero in-hospital and 28-day deaths while their prior groups are unrelated to mortality (OR 0.78–1.10), confirming the false protection originates in coding timing rather than anxiety.
- **Simulation.** Time-varying Cox is unbiased across all scenarios (absolute relative bias ≤ 1.2%; coverage 0.94–0.96). Under a true null, time-fixed methods produce spurious protection in 30%–100% (future-fixed) or 20%–100% (ever-fixed) of replicates, increasing with delay and delayed-diagnosis proportion; at true HR = 1.5 future-fixed power is only 0%–21% versus 94%–100% for the time-varying Cox.
- **Endogenous (symptom-driven) simulation.** Under a true null the time-varying Cox loses its unbiasedness: median HR 1.23–1.31 (upward bias 23%–31%), coverage 0.10–0.32, and spurious-harm rate 0.68–0.90; the day-7 landmark is likewise biased (coverage 0.47–0.62). Correct person-time allocation cannot remove unmeasured confounding by the latent frailty term when diagnostic timing is endogenous. Convergence warnings affected under 0.03% of fits, with no outright failures.

## 6. Data dictionary (key columns)

The full schema is documented in the SQL. Columns used directly by the R scripts:

| Column | Description |
|---|---|
| `subject_id` | Patient identifier |
| `axgrp` | Wide four-class anxiety timing group (`0_none` … `3_future`) |
| `adv_timed` | Time-consistency flag: 1 = time-consistent (n = 1096), 0 = excluded (n = 260) |
| `d28`, `d90`, `death_inhosp` | 28-day, 90-day, and in-hospital all-cause death indicators |
| `idx_intime`, `first_ax_admit`, `dod`, `follow_days` | ICU anchor time, first anxiety admission, date of death, and follow-up days |
| `age`, `sex`, `race_cat`, `admission_type`, `apsiii`, `charlson`, `mets_brain`, `sepsis3` | Eight baseline covariates |
| `cata_grp`, `oa_grp`, `bph_grp` | Four-class timing groups for the three negative-control diagnoses |

## 7. Data access and ethics

MIMIC-IV is a de-identified, publicly available but **credentialed** database. Access requires:

1. A registered PhysioNet account;
2. Completion of the CITI Program **"Data or Specimens Only Research"** training;
3. Acceptance of the PhysioNet Credentialed Health Data Use Agreement.

The data collection was approved by the Institutional Review Boards of BIDMC and MIT; the BIDMC IRB granted a waiver of informed consent and approved data sharing. Because all protected health information was de-identified under the HIPAA Safe Harbor provision, individual patient consent was waived. No PhysioNet credential ID or CITI certificate number is reported in the manuscript. Patient-level data must **not** be committed to this repository.

## 8. Citation

If you use this code, please cite the manuscript and the underlying dataset:

> Zhengyi Wang, Ji Pan, Jin Wang, Dongping Yu. *Bias from Diagnostic Timing Mismatch in Critical-Care Oncology Research: A Methodological Dissection Using Time-Varying Cox Regression.* Journal, year, and DOI to be added upon publication.

> Johnson AEW, Bulgarelli L, Shen L, et al. MIMIC-IV, a freely accessible electronic health record dataset. *Scientific Data*. 2023;10(1):1. https://doi.org/10.1038/s41597-022-01899-x

## 9. License

Code in this repository is released under the **MIT License** (see [LICENSE](LICENSE)). The underlying MIMIC-IV data remain governed by the PhysioNet Credentialed Health Data Use Agreement.

## 10. Contact

Zhengyi Wang — wyshxjwzy717297@163.com. Co-corresponding authors: Jin Wang (jingzhejingtong@163.com) and Dongping Yu (yudongping2003@163.com). ORCID identifiers to be added if available.
#（注：内容由AI生成）
