"""Interactive dashboard for the Loblaw Bio cell-count analysis.

    streamlit run dashboard.py      (or: make dashboard)

Reads the SQLite database produced by ``make pipeline``.
"""

from __future__ import annotations

import subprocess
import sys
from contextlib import closing
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

from loblaw import analysis

ROOT = Path(__file__).resolve().parent
COLORS = {"yes": "#2a9d8f", "no": "#e76f51"}
LABELS = {"yes": "Responder", "no": "Non-responder"}

st.set_page_config(page_title="Loblaw Bio: immune cell dashboard", layout="wide")


def ensure_db() -> None:
    """Build the database on first launch (e.g. on Streamlit Community Cloud)."""
    if not analysis.DB_PATH.exists():
        with st.spinner("Database not found - running load_data.py..."):
            subprocess.run([sys.executable, str(ROOT / "load_data.py")], check=True, cwd=ROOT)


@st.cache_data
def load_frequency() -> pd.DataFrame:
    with closing(analysis.connect()) as con:
        return analysis.frequency_table(con)


@st.cache_data
def load_cohort() -> pd.DataFrame:
    with closing(analysis.connect()) as con:
        return analysis.responder_frequencies(con)


@st.cache_data
def load_baseline():
    with closing(analysis.connect()) as con:
        return analysis.baseline_samples(con), analysis.baseline_summary(con)


ensure_db()

st.title("Loblaw Bio: miraclib immune profiling")
st.caption(f"Source: `{analysis.DB_PATH.name}` (built by `load_data.py`)")

tab2, tab3, tab4 = st.tabs([
    "Part 2: Cell frequencies",
    "Part 3: Responders vs non-responders",
    "Part 4: Baseline subset",
])

# --------------------------------------------------------------------------- #
with tab2:
    freq = load_frequency()
    n_samples = freq["sample"].nunique()
    c1, c2, c3 = st.columns(3)
    c1.metric("Samples", f"{n_samples:,}")
    c2.metric("Populations", freq["population"].nunique())
    c3.metric("Rows in summary table", f"{len(freq):,}")

    f1, f2 = st.columns([2, 1])
    samples_sel = f1.multiselect("Filter samples (blank = all)", sorted(freq["sample"].unique()))
    pops_sel = f2.multiselect("Filter populations", analysis.POPULATIONS, default=analysis.POPULATIONS)
    view = freq[freq["population"].isin(pops_sel)]
    if samples_sel:
        view = view[view["sample"].isin(samples_sel)]

    st.dataframe(
        view, use_container_width=True, hide_index=True, height=380,
        column_config={"percentage": st.column_config.NumberColumn(format="%.2f %%")},
    )
    st.download_button("Download CSV", view.to_csv(index=False), "frequency_summary.csv", "text/csv")

    st.subheader("Composition per sample")
    shown = samples_sel or sorted(freq["sample"].unique())[:40]
    if not samples_sel:
        st.caption("Showing the first 40 samples; pick samples above to choose others.")
    comp = freq[freq["sample"].isin(shown) & freq["population"].isin(pops_sel)]
    fig = px.bar(comp, x="sample", y="percentage", color="population",
                 category_orders={"population": analysis.POPULATIONS},
                 labels={"percentage": "Relative frequency (%)"})
    fig.update_layout(barmode="stack", height=420, xaxis_tickangle=-60, legend_title=None)
    st.plotly_chart(fig, use_container_width=True)

# --------------------------------------------------------------------------- #
with tab3:
    cohort_all = load_cohort()
    st.markdown("Cohort: **melanoma** patients treated with **miraclib**, **PBMC** samples only.")

    times = sorted(cohort_all["time_from_treatment_start"].dropna().unique().tolist())
    o1, o2 = st.columns([2, 1])
    times_sel = o1.multiselect("Timepoints (days from treatment start)", times, default=times)
    unit = o2.radio(
        "Unit of analysis", ["sample", "subject"], horizontal=True,
        help="sample: every PBMC sample is one observation (as requested). "
             "subject: each patient's samples are averaged first, which avoids counting "
             "repeated samples from one patient as independent.",
    )
    cohort = cohort_all[cohort_all["time_from_treatment_start"].isin(times_sel)]

    if cohort.empty:
        st.warning("No samples for the selected timepoints.")
    else:
        stats_df = analysis.compare_responders(cohort)
        s = stats_df[stats_df["unit"] == unit].reset_index(drop=True)

        plot_df = cohort
        if unit == "subject":
            plot_df = (cohort.groupby(["subject", "response", "population"], observed=True)
                       ["percentage"].mean().reset_index())
        plot_df = plot_df.assign(group=plot_df["response"].map(LABELS))

        fig = px.box(plot_df, x="population", y="percentage", color="group", points="all",
                     category_orders={"population": analysis.POPULATIONS,
                                      "group": ["Responder", "Non-responder"]},
                     color_discrete_map={LABELS[k]: v for k, v in COLORS.items()},
                     labels={"percentage": "Relative frequency (%)", "population": "", "group": ""})
        fig.update_traces(marker=dict(size=3, opacity=0.4), jitter=0.4)
        for i, row in s.iterrows():
            if pd.notna(row["q_value_bh"]):
                fig.add_annotation(x=row["population"], y=1.04, yref="paper", showarrow=False,
                                   text=f"q={row['q_value_bh']:.3g}{' *' if row['significant'] else ''}")
        fig.update_layout(height=520, boxmode="group", margin=dict(t=60))
        st.plotly_chart(fig, use_container_width=True)

        st.subheader("Statistical test")
        st.caption(
            "Two-sided Mann-Whitney U test per population; p-values adjusted across the five "
            "populations with Benjamini-Hochberg FDR. Significant = q < 0.05. "
            "Rank-biserial r ranges from -1 to 1; positive means responders tend to be higher."
        )
        st.dataframe(
            s.drop(columns=["unit"]), use_container_width=True, hide_index=True,
            column_config={
                "median_responders": st.column_config.NumberColumn(format="%.2f"),
                "median_non_responders": st.column_config.NumberColumn(format="%.2f"),
                "median_difference": st.column_config.NumberColumn(format="%.2f"),
                "mann_whitney_u": st.column_config.NumberColumn(format="%.0f"),
                "rank_biserial": st.column_config.NumberColumn(format="%.3f"),
                "p_value": st.column_config.NumberColumn(format="%.2e"),
                "q_value_bh": st.column_config.NumberColumn(format="%.2e"),
            },
        )
        sig = s[s["significant"]]
        if sig.empty:
            msg = "No population differs significantly after FDR correction (q < 0.05) for this selection."
            nominal = s[s["p_value"] < analysis.ALPHA]
            if not nominal.empty:
                msg += " Nominally significant before correction (p < 0.05): " + ", ".join(
                    f"**{r.population}** (p = {r.p_value:.2g}, q = {r.q_value_bh:.2g}; "
                    f"median {r.median_responders:.2f}% vs {r.median_non_responders:.2f}%)"
                    for r in nominal.itertuples()
                ) + ". Treat as a hypothesis to confirm, not a finding."
            st.info(msg)
        else:
            lines = [
                f"- **{r.population}**: median {r.median_responders:.2f}% (responders) vs "
                f"{r.median_non_responders:.2f}% (non-responders), q = {r.q_value_bh:.2g}"
                for r in sig.itertuples()
            ]
            st.success("Significant differences (q < 0.05):\n" + "\n".join(lines))

# --------------------------------------------------------------------------- #
with tab4:
    base, summary = load_baseline()
    st.markdown("Melanoma **PBMC** samples at **baseline** (time_from_treatment_start = 0) "
                "from patients treated with **miraclib**.")
    m1, m2, m3 = st.columns(3)
    m1.metric("Baseline samples", len(base))
    m2.metric("Subjects", base["subject"].nunique())
    m3.metric("Projects", base["project"].nunique())

    cols = st.columns(3)
    specs = [
        ("samples_per_project", "Samples per project", "project", "n_samples"),
        ("subjects_by_response", "Subjects by response", "response", "n_subjects"),
        ("subjects_by_sex", "Subjects by sex", "sex", "n_subjects"),
    ]
    for col, (key, title, x, y) in zip(cols, specs):
        with col:
            st.subheader(title)
            df = summary[key]
            st.dataframe(df, hide_index=True, use_container_width=True)
            fig = px.bar(df, x=x, y=y, text=y)
            fig.update_layout(height=280, margin=dict(t=10, b=10), xaxis_title=None, yaxis_title=None)
            st.plotly_chart(fig, use_container_width=True, key=f"bar_{key}")

    with st.expander("All baseline samples"):
        st.dataframe(base, hide_index=True, use_container_width=True)
        st.download_button("Download CSV", base.to_csv(index=False), "baseline_samples.csv", "text/csv")
