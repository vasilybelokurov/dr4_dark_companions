-- Server-side table of DR4 astrometric orbits (Orbital, AstroSpectroSB1) + nss_masses M1 + derived dark-companion
-- quantities. Built on WSDB so that only histograms and candidate lists cross the network.
-- f_M = (a0/plx)^3 / P_yr^2 uses the UNCORRECTED NSS parallax (tentative_parallax_bias lives in gaia_source; it is
-- applied later for the candidate subset only). AMRF A = (f_M/M1)^(1/3).
-- Q: plx/(1.3 sigma_plx) > 5, a0/sigma_a0 > 5, e < 0.98.
DROP TABLE IF EXISTS vasily.dr4_cb_orbits;
CREATE TABLE vasily.dr4_cb_orbits AS
WITH m AS (
  SELECT DISTINCT ON (source_id, st) source_id, st, m1, m2 AS m2_nss, fluxratio, combination_method
  FROM (SELECT source_id, m1, m2, fluxratio, combination_method,
               CASE WHEN combination_method = 'ASTROSPECTROSB1_M1' THEN 'AstroSpectroSB1' ELSE 'Orbital' END AS st,
               CASE combination_method WHEN 'ORBITAL_SB1_M1' THEN 0 WHEN 'ORBITAL_M1' THEN 1 WHEN 'ORBITAL_LIA_M1' THEN 2
                                       WHEN 'ASTROSPECTROSB1_M1' THEN 0 END AS pri
        FROM gaia_dr4.nss_masses
        WHERE combination_method IN ('ORBITAL_SB1_M1','ORBITAL_M1','ORBITAL_LIA_M1','ASTROSPECTROSB1_M1')) s
  ORDER BY source_id, st, pri
)
SELECT o.source_id, o.solution_type, o.ra, o.dec, o.parallax, o.parallax_error, o.pmra, o.pmdec,
       o.period, o.period_error, o.eccentricity, o.eccentricity_error, o.semi_major_axis AS a0,
       o.semi_major_axis_error AS ea0, o.inclination, o.significance, o.bootstrap_probability, o.flags,
       m.m1, m.m2_nss, m.fluxratio, m.combination_method,
       CASE WHEN o.parallax > 0 THEN power(o.semi_major_axis / o.parallax, 3) / power(o.period / 365.25, 2) END AS fm,
       sqrt(power(3 * o.semi_major_axis_error / o.semi_major_axis, 2) + power(3 * 1.3 * o.parallax_error / o.parallax, 2)
            + power(2 * coalesce(o.period_error, 0) / o.period, 2)) AS slnf,
       (o.parallax / (1.3 * o.parallax_error) > 5 AND o.semi_major_axis / o.semi_major_axis_error > 5
        AND o.eccentricity < 0.98) AS q
FROM gaia_dr4.nss_two_body_orbit o
LEFT JOIN m ON m.source_id = o.source_id AND m.st = o.solution_type
WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1');
ALTER TABLE vasily.dr4_cb_orbits ADD COLUMN amrf double precision;
UPDATE vasily.dr4_cb_orbits SET amrf = cbrt(fm / m1) WHERE fm > 0 AND m1 > 0;
CREATE INDEX ON vasily.dr4_cb_orbits (source_id);
ANALYZE vasily.dr4_cb_orbits;
