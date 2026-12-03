-- gaia_source columns for a SUBSET only: f_M 2-sigma lower bound > 0.3 Msun (candidates, ~16k) plus a 1% hash-random
-- background of the quality sample (~37k). ~5e4 index lookups into gaia_source (~2 min cold); nothing downloaded.
DROP TABLE IF EXISTS vasily.dr4_cb_phot;
CREATE TABLE vasily.dr4_cb_phot AS
SELECT o.source_id, o.solution_type,
       (o.fm * exp(-2 * o.slnf) > 0.3) AS is_cand, (abs(hashint8(o.source_id)) % 100 = 0) AS is_bg,
       g.phot_g_mean_mag, g.bp_rp, g.tentative_parallax_bias, g.radial_velocity, g.l, g.b, g.ag, g.ebpminrp
FROM vasily.dr4_cb_orbits o
JOIN gaia_dr4.gaia_source g ON g.source_id = o.source_id
WHERE o.q AND (o.fm * exp(-2 * o.slnf) > 0.3 OR abs(hashint8(o.source_id)) % 100 = 0);
CREATE INDEX ON vasily.dr4_cb_phot (source_id);
ANALYZE vasily.dr4_cb_phot;
