-- Download the candidate + background subset (52,645 rows, ~15 MB) with orbit, M1, photometry and extinction.
-- Run from the data directory ($DR4CB_DATA):
--   # WSDB-PLAN: rows=52645 mb=15 link=<measured> time=<est> where=download
--   psql -d wsdb -f /path/to/sql/03_subset_download.sql
SET statement_timeout = '300s';
\copy (SELECT o.source_id, o.solution_type, p.is_cand, p.is_bg, o.parallax, o.parallax_error, o.period, o.period_error, o.eccentricity, o.a0, o.ea0, o.m1, o.m2_nss, o.fm, o.slnf, o.significance, p.phot_g_mean_mag, p.bp_rp, p.tentative_parallax_bias, p.ag, p.ebpminrp, p.l, p.b FROM vasily.dr4_cb_phot p JOIN vasily.dr4_cb_orbits o ON o.source_id = p.source_id AND o.solution_type = p.solution_type) TO 'subset.csv' CSV HEADER
