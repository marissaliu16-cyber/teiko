# Loblaw Bio: immune cell-count analysis

Analysis of how the drug candidate **miraclib** affects immune cell populations, with an interactive dashboard.

**Dashboard:** <!-- TODO: replace with your deployed Streamlit Community Cloud URL --> https://YOUR-APP.streamlit.app

## Quick start (GitHub Codespaces)

```bash
make setup      # install dependencies from requirements.txt
make pipeline   # build cell_counts.db and write every Part 2-4 output to outputs/
make dashboard  # serve the dashboard at http://localhost:8501
```

`cell-count.csv` must be in the repository root. Codespaces forwards port 8501 automatically; open it from the **Ports** tab.

To run steps on their own:

```bash
python load_data.py      # Part 1: create cell_counts.db from cell-count.csv
python run_pipeline.py   # Parts 1-4: load the database, then write the outputs
```

## Repository layout

| Path | Purpose |
|---|---|
| `load_data.py` | Part 1: builds `cell_counts.db` from `schema.sql` and loads every CSV row |
| `schema.sql` | SQLite schema (tables, indexes, convenience view) |
| `loblaw/analysis.py` | All queries and statistics, shared by the pipeline and the dashboard |
| `run_pipeline.py` | Runs the whole pipeline and writes the results to `outputs/` |
| `dashboard.py` | Streamlit dashboard for Parts 2-4 |
| `Makefile` | `setup`, `pipeline`, `dashboard` (plus `clean`) |

### Pipeline outputs (`outputs/`)

| File | Content |
|---|---|
| `frequency_summary.csv` | Part 2: `sample, total_count, population, count, percentage` |
| `responder_cohort.csv` | Part 3: frequency rows for melanoma, miraclib, PBMC samples |
| `responder_stats.csv` | Part 3: per-population test results |
| `responder_boxplot.png` | Part 3: boxplots of responders vs non-responders |
| `baseline_samples.csv` | Part 4: melanoma, miraclib, PBMC samples at time 0 |
| `baseline_samples_per_project.csv`, `baseline_subjects_by_response.csv`, `baseline_subjects_by_sex.csv` | Part 4 counts |

## Database schema

```
projects(project_id PK)
   │ 1..n
subjects(subject_id PK, project_id FK, condition, age, sex, treatment, response)
   │ 1..n
samples(sample_id PK, subject_id FK, sample_type, time_from_treatment_start)
   │ 1..n
cell_counts(sample_id FK, population_id FK, count)   PK(sample_id, population_id)
   │ n..1
populations(population_id PK, name UNIQUE)
```

**Why this design**

- **Normalized by entity.** Patient attributes (condition, sex, age, treatment, response) belong to the subject, not to each sample. Storing them once avoids update anomalies. The loader checks that these attributes are the same across all of a subject's samples and stops with an error if they aren't.
- **Counts in long format.** `cell_counts` has one row per (sample, population) instead of one column per population. Adding a new population (for example, from a new panel) is an `INSERT` into `populations` with no schema migration, and per-population statistics become a plain `GROUP BY`.
- **Projects as their own table.** Project-level metadata (site, protocol, dates) can be added later without touching the other tables.
- **Scaling.** Indexes cover the common filters (`condition, treatment, response`, `sample_type, time_from_treatment_start`) and the foreign-key joins. With hundreds of projects and thousands of samples the database stays small: each sample adds about five rows. Frequencies are computed in SQL with window functions, so new analyses can be built on the `v_cell_counts` view or on the query functions in `loblaw/analysis.py`. If the data outgrew SQLite, the same schema would move directly to PostgreSQL.

## Methods

### Part 2: relative frequencies

For each sample, `total_count` is the sum of the five population counts. `percentage = 100 × count / total_count`. This is computed in SQL with `SUM(count) OVER (PARTITION BY sample_id)`.

### Part 3: responders vs non-responders

- **Cohort:** melanoma patients treated with miraclib, PBMC samples only, response `yes` or `no`. All timepoints are included by default. The dashboard lets you limit the analysis to specific timepoints.
- **Test:** a two-sided **Mann-Whitney U** test for each population. Relative frequencies are bounded and often skewed, so the test makes no assumption of normality.
- **Multiple testing:** p-values are adjusted across the five populations with **Benjamini-Hochberg FDR**. A population is called significant when **q < 0.05**.
- **Effect size:** the rank-biserial correlation (−1 to 1; a positive value means responders tend to have higher frequencies), reported alongside the difference in medians.
- **Sensitivity analysis:** each subject contributes several samples (one per timepoint), and those samples are not independent. The test is therefore also run at the **subject level**, using each subject's mean frequency. A finding that holds at both levels is not an artifact of counting repeated measures as independent samples. Use the *Unit of analysis* toggle in the dashboard to switch between the two.

### Part 4: baseline subset

The query selects melanoma, PBMC samples at `time_from_treatment_start = 0` from miraclib-treated patients. It then counts samples per project, and distinct subjects by response and by sex. Counts are computed in SQL on top of the same base query.

## Results

The data has 10,500 samples from 3,500 subjects in 3 projects.

### Part 3: melanoma, miraclib, PBMC (993 responder and 975 non-responder samples)

| Population | Median % responders | Median % non-responders | p (Mann-Whitney) | q (BH-FDR) |
|---|---|---|---|---|
| b_cell | 9.43 | 9.79 | 0.056 | 0.139 |
| cd8_t_cell | 24.73 | 24.60 | 0.639 | 0.639 |
| **cd4_t_cell** | **30.22** | **29.66** | **0.013** | 0.067 |
| nk_cell | 14.51 | 14.80 | 0.121 | 0.202 |
| monocyte | 19.61 | 19.94 | 0.163 | 0.204 |

- **CD4 T cells are the only population that differs between responders and non-responders at p < 0.05.** Responders have a slightly higher CD4 T-cell frequency (median 30.2% vs 29.7%, p = 0.013).
- **After correcting for testing five populations (Benjamini-Hochberg), no population is significant at q < 0.05.** The CD4 result comes closest (q = 0.067).
- The per-subject analysis gives the same picture (CD4 T cells p = 0.012, q = 0.062), so the result is not an artifact of repeated samples from the same patient.
- **The effect is small.** The rank-biserial correlation is 0.06, so CD4 frequency alone would not predict response well for an individual patient.
- **Timing:** at baseline (day 0) there is no difference in any population (all p > 0.2). The CD4 difference appears during treatment (day 7: p = 0.030). By day 14 B cells trend lower in responders (p = 0.014, q = 0.072). This suggests the separation develops under miraclib treatment rather than being present before treatment. The dashboard's timepoint filter shows this.

**Conclusion for Barry:** CD4 T-cell frequency is the strongest candidate marker of miraclib response. It is nominally significant and holds up in the per-subject analysis, but it does not pass multiple-testing correction and the effect is small. It should be treated as a hypothesis to confirm in an independent cohort, not as an established predictor.

### Part 4: melanoma, miraclib, PBMC baseline samples

- 656 samples in total.
- **Samples per project:** prj1 has 384, prj3 has 272, and prj2 has none.
- **Subjects by response:** 331 responders and 325 non-responders.
- **Subjects by sex:** 344 male and 312 female.

## Deploying the dashboard

1. Push this repository to GitHub, including `cell-count.csv`.
2. On [share.streamlit.io](https://share.streamlit.io), create an app that points at `dashboard.py`.
3. On first launch the app builds `cell_counts.db` automatically.
4. Paste the app URL at the top of this README.
