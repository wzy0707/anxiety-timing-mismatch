# Data directory

Place the patient-level export `analysis_cohort.csv` in this directory after running the SQL build (`../SQL/01_cohort_full.sql`).

## Why this file is not committed

`analysis_cohort.csv` contains patient-level information (including `subject_id`) derived from MIMIC-IV and is governed by the **PhysioNet Credentialed Health Data Use Agreement**. It must not be shared in a public repository. It is ignored by Git via the root `.gitignore` (`data/*.csv`).

To obtain the data you need a credentialed PhysioNet account, completion of the CITI "Data or Specimens Only Research" training, and acceptance of the data use agreement. See the root README for details.

## Expected location

The R scripts read the file from `data/analysis_cohort.csv` (relative to the project root). Open `anxiety-timing-mismatch.Rproj` in RStudio so the working directory is set automatically.
