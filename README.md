# Dark compact companions in Gaia DR4 astrometric orbits

A direct, model-light test of whether the unseen companion in a Gaia DR4 astrometric binary **must be dark**
(white dwarf, neutron star or black hole), applied to all 3.66 M `Orbital` and `AstroSpectroSB1` solutions in the
DR4 non-single-star (NSS) catalogue.

![dark-companion test](plots/dark_test.png)

## Summary

- **The test.** For every orbit, compute the *minimum* companion mass allowed by the astrometric orbit, M₂,min, and
  ask whether a main-sequence (MS) star of that mass would be brighter than the whole observed system. If it would,
  the companion cannot be an MS star; if even an MS *binary* of the same total mass would be too bright, it cannot be
  a hierarchical triple either. What remains is a dark companion, or a wrong orbit.
- **Validation.** All 23 of the 26 DR4 black holes (Gaia Collaboration, Mazeh et al. 2026) that have an `nss_masses`
  primary mass land in the excluded region (ΔG between −1.7 and −14 mag). BH4 has only an SB1 solution, and BH6 and
  BH10 have no `nss_masses` M₁.
- **Result.** Of 14,981 orbits with M₁ and 2σ-lower f_M > 0.3 M⊙, 211 pass both exclusions: the 23 known BHs and
  188 new systems, 108 with M₂,min < 1.3 M⊙ (WD range), 57 with 1.3–3 M⊙ (NS range) and 23 with > 3 M⊙ (BH range).
- **Status.** These are *candidates*: the test says whether the companion must be dark **if the orbit is right**.
  Orbit reliability (period aliases, low-significance short-period solutions) has not been vetted yet; see Caveats.

## Motivation

The standard tools for this question each fail in a specific way on the DR4 orbits:

| Diagnostic | What it does | Problem |
|---|---|---|
| Astrometric mass function f_M vs P | f_M = M₂³/(M₁+M₂)² needs no M₁; a dark companion has M₂ > f_M | Separates only BHs. WD and NS companions have f_M ≲ 1 M⊙, inside the cloud of ordinary binaries. |
| AMRF 𝒜 vs M₁ (Shahaf et al. 2019, 2023) | Compares the photocentre orbit with the largest one an MS or MS-binary companion could produce | The luminous-companion limits assume the primary is an MS star. In DR4, 89% (14,839/16,039) of orbits with f_M,lo > 0.3 M⊙ have giant or subgiant primaries, next to which a ~2 M⊙ MS companion is effectively dark. With an approximate L_G ∝ M⁴ limit, 6,378 orbits looked "NS-like"; only 702 of them have dwarf primaries. |
| M₂ vs M₁ | Mass class of the companion | Says nothing about whether the companion could simply be a faint star. |

The test here keeps the logic of the AMRF but replaces the assumed mass–luminosity relation of the primary with the
**measured luminosity of the system**. Giants, subgiants and hot primaries then fall at large ΔG automatically, and
the WD, NS and BH mass ranges separate along the other axis.

## Method

### 1. Inputs per orbit

From `gaia_dr4.nss_two_body_orbit` (solution types `Orbital`, `AstroSpectroSB1`): photocentre semi-major axis a₀
(`semi_major_axis`, mas) and its error, period P (d), eccentricity, parallax ϖ and its error, `significance`.
From `gaia_dr4.nss_masses`: primary mass M₁ (`m1`), matched by `source_id` and `combination_method`
(`Orbital`: `ORBITAL_SB1_M1` > `ORBITAL_M1` > `ORBITAL_LIA_M1`; `AstroSpectroSB1`: `ASTROSPECTROSB1_M1`).
From `gaia_dr4.gaia_source`: G, BP−RP, `tentative_parallax_bias`, A_G (`ag`, from GSP-Phot).

Conventions (as in the parent DR4 project):
- ϖ_corr = `parallax` − `tentative_parallax_bias`.
- σ_ϖ is inflated by 1.3 (DR4 astrometric validation).
- Quality sample: ϖ/(1.3σ_ϖ) > 5, a₀/σ_a₀ > 5, e < 0.98. In practice this removes only 85 of 3,664,586 orbits,
  because the published solutions already satisfy it.

### 2. Minimum companion mass

The astrometric mass function, exact for a dark companion (photocentre = luminous star):

$$ f_M \equiv \frac{(a_0/\varpi)^3}{P_{\rm yr}^2} = \frac{M_2^3}{(M_1+M_2)^2} \quad [M_\odot], \qquad a_0/\varpi\ \text{in au}. $$

Its error is propagated linearly, σ_ln f = √[(3σ_a₀/a₀)² + (3σ_ϖ/ϖ)² + (2σ_P/P)²]. This ignores the a₀–ϖ
covariance. f_M,lo = f_M · exp(−2σ_ln f) is the 2σ lower bound.

M₂,min is the root of M₂³ = f_M,lo (M₁ + M₂)², solved by vectorised Newton iteration (`cobin.m2_dark`). It is a
**lower limit for any companion**. With companion light, the photocentre semi-major axis is
a₀ = a (B − β), with B = M₂/(M₁+M₂) and β = F₂/(F₁+F₂), the companion's flux fraction. Any luminous companion
(β > 0) therefore needs a larger M₂ to produce the same a₀.

### 3. Brightness test

Let M_G,MS(M) be the G-band absolute magnitude of a dwarf of mass M, and
M_G,obs = G + 5 log₁₀ ϖ_corr − 10 − A_G the extinction-corrected absolute magnitude of the system (A_G clipped at 0).

$$ \Delta G \equiv M_{G,\rm MS}(M_{2,\min}) - M_{G,\rm obs}. $$

- **ΔG < 0**: an MS star of mass M₂,min would alone be at least as bright as the whole system (primary + companion).
  MS stars brighten with mass, and the true M₂ ≥ M₂,min, so **no single MS companion is possible**.
- **Triple**: an inner binary of two equal MS stars of M₂/2 each has M_G = M_G,MS(M₂/2) − 0.753 (2.5 log₁₀ 2). It is
  excluded when ΔG < M_G,MS(M₂,min) − M_G,MS(M₂,min/2) + 0.753. This is the dashed curve. It lies between −0.6 and
  −3.4 mag at all masses.

Both conditions are strict and conservative: they do not model the dilution of a₀ by companion light, which would
push a luminous companion to even higher mass and brightness.

**MS relation.** Pecaut & Mamajek (2013) dwarf table, version 2022.04.16, columns `Msun` and `M_G`, interpolated
linearly in log M:
- For O/B dwarfs above 5.4 M⊙ the table gives Mv but no M_G. I use M_G = Mv + (G−V), with G−V = 0 where it is
  missing; |G−V| < 0.03 for B1.5–B9.5V in the table. This extends the relation to 59 M⊙.
- The table is not strictly monotonic: the A3V–A8V masses are out of order, and M7.5V/M8V share M_G = 15.2. I keep
  only rows that are brighter and more massive than every fainter row (6 rows dropped, none invented).
- Self-tests: M_G(1 M⊙) = 4.63; M_G brightens monotonically; the triple boundary is negative at every mass.

**Mass ranges** (x axis): M₂,min < 1.3 M⊙ WD; 1.3–3 M⊙ NS; > 3 M⊙ BH. The 1.2–1.4 M⊙ range is shared by massive
WDs and NSs.

### 4. Where the computation runs

The full orbit table never leaves the database server. Only a 52,645-row subset (15 MB) is downloaded:

1. `sql/01_orbits_table.sql` → `vasily.dr4_cb_orbits` on WSDB: 3,664,586 orbits ⋈ `nss_masses` with f_M, σ_ln f,
   AMRF and the quality flag (23 s).
2. `sql/02_phot_subset.sql` → `vasily.dr4_cb_phot`: `gaia_source` columns for the quality-sample **candidates** with
   f_M,lo > 0.3 M⊙ (16,039, computed with the uncorrected NSS parallax) plus a **1% random background**
   (36,745, `abs(hashint8(source_id)) % 100 = 0`; plain `source_id % N` is not uniform). About 5×10⁴ index lookups
   into `gaia_source` (3 min).
3. `sql/03_subset_download.sql` → `subset.csv` (52,645 rows, 15 MB).
4. `dark_test.py` recomputes everything with the corrected parallax, then writes `plots/dark_test.png` and
   `dark_candidates.csv`.

The grey background in the plot is the 1% random sample; coloured points are the f_M,lo > 0.3 candidates, bold if
they pass both exclusions.

## Reproduce

```bash
source ~/Work/venvs/.venv/bin/activate          # numpy, pandas, matplotlib
export DR4CB_DATA=~/data/gaia_dr4/derived/compact_binaries
mkdir -p $DR4CB_DATA/ext_mamajek

# MS relation (Pecaut & Mamajek 2013, version 2022.04.16)
curl -sS -o $DR4CB_DATA/ext_mamajek/EEM_dwarf.txt \
  https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt

# Server-side tables on WSDB (needs write access to schema vasily)
psql -d wsdb -c "SET statement_timeout='580s'" -f sql/01_orbits_table.sql
psql -d wsdb -c "SET statement_timeout='580s'" -f sql/02_phot_subset.sql

# Download the subset (15 MB)
(cd $DR4CB_DATA && psql -d wsdb -f "$OLDPWD/sql/03_subset_download.sql")

python dark_test.py --test     # self-tests only
python dark_test.py            # plot + candidate list
```

Expected output: 14,981 candidates with M₁; single + triple excluded 108 / 57 / 46 in the WD / NS / BH ranges;
23/23 DR4 BHs with M₁ pass; 188 new candidates. Verified on 2026-12-03: the repo pipeline reproduces the
original run's 188 `source_id`s exactly (|ΔΔG| < 4×10⁻¹⁵).

## Files

| File | Content |
|---|---|
| `cobin.py` | f_M, its error, AMRF, M₂ solver, luminous-companion AMRF curves; `BH26` (source_id → BH number, Table 1 of arXiv:2612.04279); self-tests (`python cobin.py`) |
| `dark_test.py` | MS relation, ΔG test, plot, candidate list |
| `sql/01_orbits_table.sql` | server-side orbit table with M₁ and derived columns |
| `sql/02_phot_subset.sql` | server-side `gaia_source` join for candidates + 1% background |
| `sql/03_subset_download.sql` | the only download |
| `plots/dark_test.png` | the figure |

`dark_candidates.csv` (written to `$DR4CB_DATA`) columns: `source_id`, `solution_type`, `period` [d], `eccentricity`,
`significance`, `phot_g_mean_mag`, `bp_rp`, `ag`, `plx` (ϖ_corr, mas), `MG0` (M_G,obs), `m1`, `fm_c` (f_M with ϖ_corr),
`fm_lo` (2σ lower), `m2min`, `dG`, `ytr` (triple boundary at that M₂,min), `mcls` (mass range).

## Caveats

1. **Orbit reliability is not tested.** Many new candidates have P < 200 d and `significance` 5–15, the period range
   where the fraction of large-f_M solutions shows spikes (likely aliases). The DR4 BH paper rejected 60 astrometric
   solutions as unreliable after vetting; that list has not been cross-matched yet.
2. **A_G is a single-star fit** (GSP-Phot). Under-corrected extinction makes the primary look too faint, which
   pushes systems toward "dark".
3. **M₁ dependence.** M₂,min depends on M₁ from `nss_masses`, which is the weakest input for evolved primaries.
   Orbits without an `nss_masses` M₁ (including BH6 and BH10) are not tested.
4. **Covariances.** The a₀–ϖ correlation from the NSS covariance matrix is not propagated.
5. **Triple model.** The triple boundary assumes an equal-mass inner pair. For a convex mass–luminosity relation
   (MS stars), splitting a fixed total mass equally *minimises* the total light, so the equal pair is the faintest
   possible MS binary of that mass: the hardest triple to exclude, i.e. the conservative choice.
6. **No metallicity or age dependence** in the MS relation (solar-neighbourhood dwarfs). At fixed mass, metal-poor
   dwarfs are brighter than the table, so for metal-poor companions the test is, if anything, more conservative.
   Evolved (post-MS) companions are not considered; at fixed mass they are brighter still.

## References

- Gaia Collaboration, Mazeh, T. et al. 2026, *Gaia DR4: Dormant black holes discovered in binaries*,
  [arXiv:2612.04279](https://arxiv.org/abs/2612.04279)
- Shahaf, S. et al. 2019, MNRAS 487, 5610, *Triage of astrometric binaries*,
  [2019MNRAS.487.5610S](https://ui.adsabs.harvard.edu/abs/2019MNRAS.487.5610S)
- Shahaf, S. et al. 2023, MNRAS 518, 2991, *Triage of the Gaia DR3 astrometric orbits I*,
  [2023MNRAS.518.2991S](https://ui.adsabs.harvard.edu/abs/2023MNRAS.518.2991S)
- Shahaf, S. et al. 2024, MNRAS 529, 3729, *Triage of the Gaia DR3 astrometric orbits II: white dwarfs*,
  [2024MNRAS.529.3729S](https://ui.adsabs.harvard.edu/abs/2024MNRAS.529.3729S)
- El-Badry, K. et al. 2024, OJAp 7, 58, *A population of neutron star candidates in wide orbits from Gaia astrometry*,
  [2024OJAp....7E..58E](https://ui.adsabs.harvard.edu/abs/2024OJAp....7E..58E)
- Gaia Collaboration, Panuzzo, P. et al. 2024, A&A 686, L2, *Gaia BH3*,
  [2024A&A...686L...2G](https://ui.adsabs.harvard.edu/abs/2024A&A...686L...2G)
- Pecaut, M. J. & Mamajek, E. E. 2013, ApJS 208, 9, [2013ApJS..208....9P](https://ui.adsabs.harvard.edu/abs/2013ApJS..208....9P);
  table version 2022.04.16 at https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt
- WSDB queries use q3c: Koposov & Bartunov 2006, ASPC 351, 735,
  [2006ASPC..351..735K](https://ui.adsabs.harvard.edu/abs/2006ASPC..351..735K)
