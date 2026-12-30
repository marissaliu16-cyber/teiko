"""Part 1 - initialise the SQLite database and load cell-count.csv.

Usage (from the repository root):

    python load_data.py

Creates ``cell_counts.db`` in the repository root, (re)building it from
``schema.sql`` and loading every row of ``cell-count.csv``. Safe to re-run:
the schema drops and recreates all tables, so the load is idempotent.
"""

from __future__ import annotations

import csv
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"
SCHEMA_PATH = ROOT / "schema.sql"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

# The task description and the CSV header use slightly different names for a
# few fields; accept either so the loader is robust to both.
ALIASES = {
    "condition": ("condition", "indication"),
    "sex": ("sex", "gender"),
    "sample": ("sample", "sample_id"),
    "subject": ("subject", "subject_id"),
    "project": ("project", "project_id"),
}

SUBJECT_FIELDS = ("project", "condition", "age", "sex", "treatment", "response")


def _resolve_columns(header: list[str]) -> dict[str, str | None]:
    """Map canonical field names to the actual CSV column names."""
    lower = {h.strip().lower(): h for h in header}
    mapping: dict[str, str | None] = {}
    canonical = [
        "project", "subject", "condition", "age", "sex", "treatment", "response",
        "sample", "sample_type", "time_from_treatment_start", *POPULATIONS,
    ]
    for field in canonical:
        candidates = ALIASES.get(field, (field,))
        mapping[field] = next((lower[c] for c in candidates if c in lower), None)

    required = ["subject", "sample", *POPULATIONS]
    missing = [f for f in required if mapping[f] is None]
    if missing:
        sys.exit(f"cell-count.csv is missing required column(s): {', '.join(missing)}")
    return mapping


def _clean(value: str | None) -> str | None:
    if value is None:
        return None
    value = value.strip()
    return value if value != "" else None


def _to_int(value: str | None) -> int | None:
    value = _clean(value)
    if value is None:
        return None
    return int(float(value))


def load(csv_path: Path = CSV_PATH, db_path: Path = DB_PATH) -> None:
    if not csv_path.exists():
        sys.exit(f"Input file not found: {csv_path}\n"
                 "Place cell-count.csv in the repository root and re-run.")

    with csv_path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        cols = _resolve_columns(reader.fieldnames or [])
        rows = list(reader)

    def get(row: dict, field: str) -> str | None:
        col = cols[field]
        return _clean(row.get(col)) if col else None

    projects: set[str] = set()
    subjects: dict[str, tuple] = {}
    samples: list[tuple] = []
    counts: list[tuple] = []
    seen_samples: set[str] = set()

    for line_no, row in enumerate(rows, start=2):
        subject_id = get(row, "subject")
        sample_id = get(row, "sample")
        if not subject_id or not sample_id:
            sys.exit(f"Line {line_no}: missing subject or sample id")
        if sample_id in seen_samples:
            sys.exit(f"Line {line_no}: duplicate sample id {sample_id!r}")
        seen_samples.add(sample_id)

        project_id = get(row, "project") or "unknown"
        projects.add(project_id)

        subject_row = (
            subject_id,
            project_id,
            get(row, "condition"),
            _to_int(get(row, "age")),
            get(row, "sex"),
            get(row, "treatment"),
            get(row, "response"),
        )
        prev = subjects.get(subject_id)
        if prev is None:
            subjects[subject_id] = subject_row
        elif prev != subject_row:
            # Subject-level attributes must be constant across a subject's samples.
            diffs = [f for f, a, b in zip(("subject",) + SUBJECT_FIELDS, prev, subject_row) if a != b]
            sys.exit(f"Line {line_no}: subject {subject_id!r} has inconsistent "
                     f"values for {', '.join(diffs)} across samples")

        samples.append((
            sample_id,
            subject_id,
            get(row, "sample_type"),
            _to_int(get(row, "time_from_treatment_start")),
        ))
        for pop in POPULATIONS:
            count = _to_int(get(row, pop))
            if count is None:
                sys.exit(f"Line {line_no}: missing {pop} count for sample {sample_id!r}")
            counts.append((sample_id, pop, count))

    if db_path.exists():
        db_path.unlink()

    con = sqlite3.connect(db_path)
    try:
        con.executescript(SCHEMA_PATH.read_text())
        with con:
            con.executemany("INSERT INTO projects(project_id) VALUES (?)",
                            [(p,) for p in sorted(projects)])
            con.executemany(
                "INSERT INTO subjects(subject_id, project_id, condition, age, sex, treatment, response) "
                "VALUES (?, ?, ?, ?, ?, ?, ?)",
                subjects.values(),
            )
            con.executemany(
                "INSERT INTO samples(sample_id, subject_id, sample_type, time_from_treatment_start) "
                "VALUES (?, ?, ?, ?)",
                samples,
            )
            con.executemany("INSERT INTO populations(name) VALUES (?)",
                            [(p,) for p in POPULATIONS])
            pop_ids = dict(con.execute("SELECT name, population_id FROM populations"))
            con.executemany(
                "INSERT INTO cell_counts(sample_id, population_id, count) VALUES (?, ?, ?)",
                [(s, pop_ids[p], c) for s, p, c in counts],
            )
    finally:
        con.close()

    print(f"Loaded {len(rows)} rows into {db_path.name}: "
          f"{len(projects)} projects, {len(subjects)} subjects, "
          f"{len(samples)} samples, {len(counts)} cell counts.")


if __name__ == "__main__":
    load()
