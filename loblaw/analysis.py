"""Query and statistics layer shared by the pipeline and the dashboard.

Every function takes an open ``sqlite3.Connection`` to the database built by
``load_data.py`` and returns a pandas DataFrame, so the same logic backs the
CSV outputs and the interactive dashboard.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
ALPHA = 0.05


def connect(db_path: Path | str = DB_PATH) -> sqlite3.Connection:
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(
            f"{db_path} not found - run `python load_data.py` (or `make pipeline`) first."
        )
    return sqlite3.connect(db_path)


# --------------------------------------------------------------------------- #
# Part 2 - relative frequency of each population in each sample
# --------------------------------------------------------------------------- #
FREQUENCY_SQL = """
SELECT
    cc.sample_id                                          AS sample,
    SUM(cc.count) OVER (PARTITION BY cc.sample_id)        AS total_count,
    p.name                                                AS population,
    cc.count                                              AS count,
    100.0 * cc.count / SUM(cc.count) OVER (PARTITION BY cc.sample_id) AS percentage
FROM cell_counts cc
JOIN populations p ON p.population_id = cc.population_id
ORDER BY cc.sample_id, p.population_id
"""


def frequency_table(con: sqlite3.Connection) -> pd.DataFrame:
    """One row per (sample, population): sample, total_count, population, count, percentage."""
    return pd.read_sql_query(FREQUENCY_SQL, con)


# --------------------------------------------------------------------------- #
# Part 3 - responders vs non-responders
# --------------------------------------------------------------------------- #
COHORT_SQL = f"""
WITH freq AS ({FREQUENCY_SQL.replace('ORDER BY cc.sample_id, p.population_id', '')})
SELECT
    f.sample, f.total_count, f.population, f.count, f.percentage,
    su.subject_id AS subject, su.project_id AS project, su.response,
    sa.time_from_treatment_start
FROM freq f
JOIN samples  sa ON sa.sample_id  = f.sample
JOIN subjects su ON su.subject_id = sa.subject_id
WHERE LOWER(su.condition)   = LOWER(:condition)
  AND LOWER(su.treatment)   = LOWER(:treatment)
  AND LOWER(sa.sample_type) = LOWER(:sample_type)
  AND LOWER(su.response) IN ('yes', 'no')
ORDER BY f.sample, f.population
"""


def responder_frequencies(
    con: sqlite3.Connection,
    condition: str = "melanoma",
    treatment: str = "miraclib",
    sample_type: str = "PBMC",
    timepoints: list[int] | None = None,
) -> pd.DataFrame:
    """Frequency rows for the responder/non-responder cohort (default: melanoma, miraclib, PBMC)."""
    df = pd.read_sql_query(
        COHORT_SQL, con,
        params={"condition": condition, "treatment": treatment, "sample_type": sample_type},
    )
    if timepoints is not None:
        df = df[df["time_from_treatment_start"].isin(timepoints)]
    df["response"] = df["response"].str.lower()
    df["population"] = pd.Categorical(df["population"], POPULATIONS, ordered=True)
    return df.sort_values(["population", "response"]).reset_index(drop=True)


def _compare(df: pd.DataFrame, unit: str) -> pd.DataFrame:
    rows = []
    for pop in POPULATIONS:
        sub = df[df["population"] == pop]
        yes = sub.loc[sub["response"] == "yes", "percentage"].to_numpy()
        no = sub.loc[sub["response"] == "no", "percentage"].to_numpy()
        if len(yes) == 0 or len(no) == 0:
            u, p, rbc = np.nan, np.nan, np.nan
        else:
            u, p = stats.mannwhitneyu(yes, no, alternative="two-sided")
            # Rank-biserial correlation: +1 means responders always higher.
            rbc = 2 * u / (len(yes) * len(no)) - 1
        rows.append({
            "population": pop,
            "unit": unit,
            "n_responders": len(yes),
            "n_non_responders": len(no),
            "median_responders": np.median(yes) if len(yes) else np.nan,
            "median_non_responders": np.median(no) if len(no) else np.nan,
            "median_difference": (np.median(yes) - np.median(no)) if len(yes) and len(no) else np.nan,
            "mann_whitney_u": u,
            "rank_biserial": rbc,
            "p_value": p,
        })
    out = pd.DataFrame(rows)
    ok = out["p_value"].notna()
    out["q_value_bh"] = np.nan
    if ok.any():
        out.loc[ok, "q_value_bh"] = multipletests(out.loc[ok, "p_value"], method="fdr_bh")[1]
    out["significant"] = out["q_value_bh"] < ALPHA
    return out


def compare_responders(cohort: pd.DataFrame) -> pd.DataFrame:
    """Per-population responder vs non-responder test.

    Two analyses are returned (column ``unit``):

    * ``sample`` - every PBMC sample is an observation (the analysis requested).
    * ``subject`` - each subject's samples are averaged first. Samples from the
      same subject at different timepoints are not independent, so this
      sensitivity analysis guards against pseudo-replication inflating
      significance.

    Test: two-sided Mann-Whitney U (relative frequencies are bounded and often
    skewed, so no normality assumption). Multiple testing across the five
    populations is controlled with Benjamini-Hochberg FDR; ``significant`` means
    q < 0.05.
    """
    by_sample = _compare(cohort, "sample")
    by_subject = (
        cohort.groupby(["subject", "response", "population"], observed=True)["percentage"]
        .mean().reset_index()
    )
    return pd.concat([by_sample, _compare(by_subject, "subject")], ignore_index=True)


def boxplot_figure(cohort: pd.DataFrame, stats_df: pd.DataFrame | None = None):
    """Static matplotlib boxplot (one panel per population) for the pipeline output."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"yes": "#2a9d8f", "no": "#e76f51"}
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4.8), sharey=False)
    for ax, pop in zip(axes, POPULATIONS):
        sub = cohort[cohort["population"] == pop]
        data = [sub.loc[sub["response"] == r, "percentage"] for r in ("yes", "no")]
        bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=False,
                        medianprops={"color": "black", "linewidth": 1.5})
        for patch, r in zip(bp["boxes"], ("yes", "no")):
            patch.set_facecolor(colors[r])
            patch.set_alpha(0.55)
        for i, (vals, r) in enumerate(zip(data, ("yes", "no")), start=1):
            jitter = np.random.default_rng(0).uniform(-0.15, 0.15, len(vals))
            ax.scatter(i + jitter, vals, s=6, color=colors[r], alpha=0.5, linewidths=0)
        ax.set_xticks([1, 2], ["Responder", "Non-responder"])
        title = pop
        if stats_df is not None:
            row = stats_df[(stats_df["population"] == pop) & (stats_df["unit"] == "sample")]
            if not row.empty:
                q = row["q_value_bh"].iloc[0]
                title += f"\nq = {q:.3g}" + (" *" if q < ALPHA else "")
        ax.set_title(title, fontsize=11)
        ax.set_ylabel("Relative frequency (%)" if pop == POPULATIONS[0] else "")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Melanoma / miraclib / PBMC: responders vs non-responders", fontsize=13)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- #
# Part 4 - baseline subset
# --------------------------------------------------------------------------- #
BASELINE_SQL = """
SELECT
    sa.sample_id AS sample, su.subject_id AS subject, su.project_id AS project,
    su.condition, su.age, su.sex, su.treatment, su.response,
    sa.sample_type, sa.time_from_treatment_start
FROM samples sa
JOIN subjects su ON su.subject_id = sa.subject_id
WHERE LOWER(su.condition)   = 'melanoma'
  AND LOWER(su.treatment)   = 'miraclib'
  AND LOWER(sa.sample_type) = 'pbmc'
  AND sa.time_from_treatment_start = 0
ORDER BY su.project_id, sa.sample_id
"""


def baseline_samples(con: sqlite3.Connection) -> pd.DataFrame:
    """All melanoma PBMC baseline (time 0) samples from miraclib-treated patients."""
    return pd.read_sql_query(BASELINE_SQL, con)


def baseline_summary(con: sqlite3.Connection) -> dict[str, pd.DataFrame]:
    """Counts for the baseline subset, computed in SQL on top of BASELINE_SQL."""
    base = f"WITH base AS ({BASELINE_SQL.replace('ORDER BY su.project_id, sa.sample_id', '')})"
    queries = {
        "samples_per_project": f"""{base}
            SELECT project, COUNT(*) AS n_samples
            FROM base GROUP BY project ORDER BY project""",
        "subjects_by_response": f"""{base}
            SELECT CASE LOWER(response) WHEN 'yes' THEN 'responder'
                                        WHEN 'no'  THEN 'non-responder'
                                        ELSE COALESCE(response, 'unknown') END AS response,
                   COUNT(DISTINCT subject) AS n_subjects
            FROM base GROUP BY 1 ORDER BY 1""",
        "subjects_by_sex": f"""{base}
            SELECT CASE UPPER(sex) WHEN 'M' THEN 'male' WHEN 'F' THEN 'female'
                                   ELSE COALESCE(sex, 'unknown') END AS sex,
                   COUNT(DISTINCT subject) AS n_subjects
            FROM base GROUP BY 1 ORDER BY 1""",
    }
    return {name: pd.read_sql_query(sql, con) for name, sql in queries.items()}
