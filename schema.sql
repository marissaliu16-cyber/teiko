-- Loblaw Bio immune cell-count database schema (SQLite)
--
-- Normalised into four entities so that each fact is stored once:
--   projects     one row per study/project
--   subjects     one row per patient; clinical attributes that are fixed per patient
--   samples      one row per biological sample; attributes of the draw itself
--   populations  lookup of immune cell populations (extensible: add a row, no ALTER TABLE)
--   cell_counts  one row per (sample, population) -- the measurements, in long format
--
-- Long-format counts mean a new cell population never requires a schema change,
-- and per-population aggregation is a plain GROUP BY.

PRAGMA foreign_keys = ON;

DROP VIEW  IF EXISTS v_cell_counts;
DROP TABLE IF EXISTS cell_counts;
DROP TABLE IF EXISTS populations;
DROP TABLE IF EXISTS samples;
DROP TABLE IF EXISTS subjects;
DROP TABLE IF EXISTS projects;

CREATE TABLE projects (
    project_id  TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_id  TEXT PRIMARY KEY,
    project_id  TEXT NOT NULL REFERENCES projects(project_id),
    condition   TEXT,            -- indication, e.g. melanoma, carcinoma, healthy
    age         INTEGER,
    sex         TEXT,            -- M / F
    treatment   TEXT,            -- e.g. miraclib, phauximab, none
    response    TEXT             -- yes / no / NULL (not applicable)
);

CREATE TABLE samples (
    sample_id                  TEXT PRIMARY KEY,
    subject_id                 TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type                TEXT,     -- e.g. PBMC, WB
    time_from_treatment_start  INTEGER
);

CREATE TABLE populations (
    population_id  INTEGER PRIMARY KEY AUTOINCREMENT,
    name           TEXT NOT NULL UNIQUE
);

CREATE TABLE cell_counts (
    sample_id      TEXT    NOT NULL REFERENCES samples(sample_id) ON DELETE CASCADE,
    population_id  INTEGER NOT NULL REFERENCES populations(population_id),
    count          INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population_id)
);

CREATE INDEX idx_subjects_filter ON subjects(condition, treatment, response);
CREATE INDEX idx_subjects_project ON subjects(project_id);
CREATE INDEX idx_samples_subject ON samples(subject_id);
CREATE INDEX idx_samples_filter  ON samples(sample_type, time_from_treatment_start);

-- Convenience view: one row per (sample, population) with all metadata attached.
CREATE VIEW v_cell_counts AS
SELECT
    sa.sample_id,
    su.subject_id,
    su.project_id,
    su.condition,
    su.age,
    su.sex,
    su.treatment,
    su.response,
    sa.sample_type,
    sa.time_from_treatment_start,
    p.name  AS population,
    cc.count
FROM cell_counts cc
JOIN samples     sa ON sa.sample_id     = cc.sample_id
JOIN subjects    su ON su.subject_id    = sa.subject_id
JOIN populations p  ON p.population_id  = cc.population_id;
