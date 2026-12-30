"""End-to-end pipeline: load the database, then produce all Part 2-4 outputs.

    python run_pipeline.py

Outputs are written to ``outputs/``:
    frequency_summary.csv         Part 2 - relative frequency per sample/population
    responder_cohort.csv          Part 3 - frequency rows for melanoma/miraclib/PBMC
    responder_stats.csv           Part 3 - Mann-Whitney U + BH-FDR per population
    responder_boxplot.png         Part 3 - boxplots responders vs non-responders
    baseline_samples.csv          Part 4 - melanoma/miraclib/PBMC samples at time 0
    baseline_samples_per_project.csv
    baseline_subjects_by_response.csv
    baseline_subjects_by_sex.csv
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

import load_data
from loblaw import analysis

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"


def main() -> None:
    print("== Part 1: loading database ==")
    load_data.load()
    OUT.mkdir(exist_ok=True)

    con = analysis.connect()
    try:
        print("\n== Part 2: relative frequencies ==")
        freq = analysis.frequency_table(con)
        freq.to_csv(OUT / "frequency_summary.csv", index=False)
        print(f"{len(freq)} rows -> outputs/frequency_summary.csv")
        print(freq.head(10).to_string(index=False, float_format="%.2f"))

        print("\n== Part 3: responders vs non-responders (melanoma, miraclib, PBMC) ==")
        cohort = analysis.responder_frequencies(con)
        cohort.to_csv(OUT / "responder_cohort.csv", index=False)
        stats_df = analysis.compare_responders(cohort)
        stats_df.to_csv(OUT / "responder_stats.csv", index=False)
        fig = analysis.boxplot_figure(cohort, stats_df)
        fig.savefig(OUT / "responder_boxplot.png", dpi=150)

        cols = ["population", "n_responders", "n_non_responders", "median_responders",
                "median_non_responders", "rank_biserial", "p_value", "q_value_bh", "significant"]
        with pd.option_context("display.width", 200):
            for unit, label in (("sample", "per sample"), ("subject", "per subject (sensitivity)")):
                print(f"\n-- {label} --")
                print(stats_df.loc[stats_df["unit"] == unit, cols]
                      .to_string(index=False, float_format="%.4g"))
        sig = stats_df[(stats_df["unit"] == "sample") & stats_df["significant"]]["population"].tolist()
        print("\nSignificant at BH-FDR q < 0.05 (sample level):", ", ".join(sig) or "none")

        print("\n== Part 4: melanoma / miraclib / PBMC baseline samples ==")
        base = analysis.baseline_samples(con)
        base.to_csv(OUT / "baseline_samples.csv", index=False)
        print(f"{len(base)} baseline samples -> outputs/baseline_samples.csv")
        for name, df in analysis.baseline_summary(con).items():
            df.to_csv(OUT / f"baseline_{name}.csv", index=False)
            print(f"\n-- {name} --")
            print(df.to_string(index=False))
    finally:
        con.close()

    print(f"\nAll outputs written to {OUT.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
