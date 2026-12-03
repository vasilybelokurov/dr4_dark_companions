"""Direct dark-companion tests for Gaia DR4 astrometric orbits. Test 1 (total light): minimum companion mass vs how
bright that companion would be if it were a main-sequence (MS) star. Test 2 (light split): observed photocentre
orbit vs the largest one any MS+MS (or MS + MS-pair) system sharing the observed light can produce. Makes plots/dark_test.png and dark_candidates.csv.

Logic (details and motivation in README.md)
  * M2,min: dark-companion solution of f_M = M2^3/(M1+M2)^2 = (a0/varpi)^3/P_yr^2, with f_M at its 2-sigma lower
    bound. It is a lower limit for ANY companion: companion light pulls the photocentre back (a0 = a(B - beta) <= a B),
    so a luminous companion must be heavier still.
  * MS stars brighten with mass. If an MS star of mass M2,min alone would be at least as bright as the whole system,
        dG = M_G,MS(M2,min) - M_G,obs < 0,
    no MS companion is possible: the companion is dark (WD/NS/BH) or an inner binary (triple).
  * Triple: two MS stars of M2/2 each, M_G = M_G,MS(M2/2) - 0.753; also excluded when
        dG < M_G,MS(M2,min) - M_G,MS(M2,min/2) + 0.753.
  * M_G,obs = G + 5 log10(varpi_corr) - 10 - A_G; varpi_corr = parallax - tentative_parallax_bias; sigma_varpi x 1.3;
    A_G = gaia_source.ag (GSP-Phot), clipped at 0.

Inputs in $DR4CB_DATA (default ~/data/gaia_dr4/derived/compact_binaries):
  subset.csv                  sql/03_subset_download.sql
  ext_mamajek/EEM_dwarf.txt   Pecaut & Mamajek (2013) dwarf table, version 2022.04.16 (download command in README)

Usage:
  python dark_test.py --test   # self-tests only (cobin + MS relation)
  python dark_test.py          # self-tests, then plot + candidate list
"""
import argparse, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import cobin as cb

HERE = os.path.dirname(os.path.abspath(__file__)); PLOTS = os.path.join(HERE, 'plots'); os.makedirs(PLOTS, exist_ok=True)
DATA = os.path.expanduser(os.environ.get('DR4CB_DATA', '~/data/gaia_dr4/derived/compact_binaries'))
C_WD, C_NS, C_BH, C_KNOWN, C_SHADE, INK2 = '#00b894', '#257de0', '#ec4647', '#f47230', '#6a4ce2', '#666666'
TWO = 2.5 * np.log10(2)  # 0.753 mag: two equal stars


# ----------------------------------------------------------------------------------------------- MS mass-M_G relation
def load_ms(path):
    """(log10 M [Msun], M_G [mag]) of the dwarf sequence from the Pecaut & Mamajek table, monotonic in mass."""
    rows, hdr = [], None
    for line in open(path, errors='ignore'):
        if line.startswith('#SpT'):
            if hdr is not None:
                break                       # the second '#SpT' header ends the main table
            hdr = line[1:].split(); continue
        if hdr is None or not line.strip() or line.startswith('#'):
            continue
        rows.append(line.split()[:len(hdr)])
    t = pd.DataFrame(rows, columns=hdr[:len(rows[0])])
    m = pd.to_numeric(t['Msun'], errors='coerce'); g = pd.to_numeric(t['M_G'], errors='coerce')
    # O/B dwarfs above 5.4 Msun have Mv but no M_G. G - V is ~0 for hot stars (|G-V| < 0.03 for B1.5-B9.5V in this
    # table), so M_G = Mv + (G-V, 0 if missing). Extends the relation to 59 Msun at <~0.05 mag accuracy.
    ob = t['SpT'].str.match(r'^[OB]') & g.isna()
    g = g.where(~ob, pd.to_numeric(t['Mv'], errors='coerce') + pd.to_numeric(t['G-V'], errors='coerce').fillna(0))
    ok = m.notna() & g.notna() & (m > 0)
    lm, mg = np.log10(m[ok].to_numpy()), g[ok].to_numpy()
    # The table is not strictly monotonic (A3V-A8V masses; M7.5V/M8V share M_G = 15.2). Order faint -> bright and keep a
    # row only if its mass exceeds that of every fainter row: a monotonic subset, no values invented.
    o = np.lexsort((lm, -mg)); lm, mg = lm[o], mg[o]
    keep = np.r_[True, lm[1:] > np.maximum.accumulate(lm)[:-1]] & np.r_[True, mg[1:] < mg[:-1]]
    return lm[keep], mg[keep]


def load_ms_colour(path):
    """(BP-RP, M_G) dwarf ridge line from the same table, sorted by colour (rows with both values, monotonic subset)."""
    rows, hdr = [], None
    for line in open(path, errors='ignore'):
        if line.startswith('#SpT'):
            if hdr is not None:
                break
            hdr = line[1:].split(); continue
        if hdr is None or not line.strip() or line.startswith('#'):
            continue
        rows.append(line.split()[:len(hdr)])
    t = pd.DataFrame(rows, columns=hdr[:len(rows[0])])
    c = pd.to_numeric(t['Bp-Rp'], errors='coerce').to_numpy(); g = pd.to_numeric(t['M_G'], errors='coerce').to_numpy()
    ok = np.isfinite(c) & np.isfinite(g); c, g = c[ok], g[ok]
    o = np.argsort(c); c, g = c[o], g[o]
    keep = np.r_[True, np.diff(c) > 0] & np.r_[True, g[1:] >= np.maximum.accumulate(g)[:-1]]
    return c[keep], g[keep]


def mg_ms(m, lm, mg):
    """M_G of an MS star of mass m [Msun], linear in log M. Outside the table: clipped at the end values (above
    59 Msun a real star is brighter, so clipping makes the dark test harder to pass, i.e. conservative)."""
    return np.interp(np.log10(np.clip(m, 10 ** lm[0], None)), lm, mg, left=mg[0], right=mg[-1])


def test_ms(lm, mg):
    assert len(lm) > 50, len(lm)
    assert np.all(np.diff(mg) < 0), 'M_G must brighten with mass'
    assert 10 ** lm[-1] > 50, 'O/B extension missing'
    sun = mg_ms(1.0, lm, mg)
    assert 4.2 < sun < 5.0, f'M_G(1 Msun) = {sun}'     # Sun: M_G ~ 4.6-4.7
    assert mg_ms(0.5, lm, mg) > 7.5 and mg_ms(2.0, lm, mg) < 3.0
    x = np.array([0.5, 1, 2, 5, 10, 30]); ytr = mg_ms(x, lm, mg) - mg_ms(x / 2, lm, mg) + TWO
    assert np.all(ytr < 0), ytr                         # two half-mass stars are always fainter than one full-mass star
    print(f'MS relation: {len(lm)} rows, {10**lm[0]:.3f}-{10**lm[-1]:.1f} Msun, M_G(1 Msun) = {sun:.2f}; '
          f'triple boundary at M2 = {x.tolist()}: {np.round(ytr, 2).tolist()}')


# ------------------------------------------------------------------- test 2: self-consistent light split (dilution)
M2_GRID = np.logspace(np.log10(0.08), np.log10(59.0), 400)   # luminous-companion masses scanned [Msun]


def m_of_mg(mg_abs, lm, mg):
    """Inverse MS relation: mass [Msun] of a dwarf with absolute magnitude mg_abs (clipped to the table range)."""
    return 10 ** np.interp(mg_abs, mg[::-1], lm[::-1])


def a0_max_luminous(p_yr, mg_tot, lm, mg, kind='single'):
    """Largest photocentre semi-major axis [au] that a fully luminous MS system can produce, given the period and the
    observed total absolute magnitude M_G,tot. Both components are MS stars and together supply the observed light:

    For each trial companion mass M2 (single MS star, or an equal-mass MS inner pair for kind='triple'):
        L2 = 10^(-0.4 M_G,MS(M2))  [or 2 x 10^(-0.4 M_G,MS(M2/2))],    allowed only if L2 < L_tot,
        M1 from L_MS(M1) = L_tot - L2  (the primary supplies the rest),
        beta = L2 / L_tot,  a = (M1 + M2)^(1/3) P_yr^(2/3) [au],  B = M2 / (M1 + M2),  a0 = a |B - beta|.
    Returns the maximum over allowed M2. M1 from nss_masses is not used.
    VALID ONLY FOR MAIN-SEQUENCE SYSTEMS: a0 ~ M2/(M1+M2)^(2/3) falls with M1, so for an evolved (overluminous)
    primary the MS inversion gives too large an M1 and too small an a0_max, i.e. false 'dark' flags. load_subset
    applies the test only to stars within [-1, +1] mag of the dwarf ridge line in the dereddened CMD."""
    p_yr, mg_tot = (np.asarray(v, float)[:, None] for v in (p_yr, mg_tot))
    m2 = M2_GRID[None, :]
    l2 = 10 ** (-0.4 * mg_ms(m2, lm, mg)) if kind == 'single' else 2 * 10 ** (-0.4 * mg_ms(m2 / 2, lm, mg))
    ltot = 10 ** (-0.4 * mg_tot)
    beta = l2 / ltot
    allowed = beta < 1
    m1 = m_of_mg(-2.5 * np.log10(np.where(allowed, ltot - l2, ltot)), lm, mg)
    a0 = np.cbrt(m1 + m2) * np.cbrt(p_yr ** 2) * np.abs(m2 / (m1 + m2) - beta)
    return np.where(allowed, a0, 0.0).max(axis=1)


def dark_ratio(m1, m2, lm, mg, p_yr=1.0):
    """a0 of a dark companion M2 around an MS primary M1, divided by a0_max of any luminous MS configuration
    (single or MS-pair companion) with the same total light and period. > 1: distinguishable from luminous."""
    p = np.array([p_yr]); mgt = np.array([mg_ms(m1, lm, mg)])
    a0 = np.cbrt(m1 + m2) * np.cbrt(p_yr ** 2) * m2 / (m1 + m2)
    return a0 / max(a0_max_luminous(p, mgt, lm, mg)[0], a0_max_luminous(p, mgt, lm, mg, 'triple')[0])


def test_luminous(lm, mg):
    """Synthetic checks of the light-split test."""
    # 1. a real MS+MS binary is never flagged (its own configuration is on the grid)
    p = np.array([1.0, 3.0])
    for m1, m2 in [(1.0, 0.7), (1.0, 0.95), (0.8, 0.3), (2.0, 1.5)]:
        l1, l2 = 10 ** (-0.4 * mg_ms(m1, lm, mg)), 10 ** (-0.4 * mg_ms(m2, lm, mg))
        mgt = -2.5 * np.log10(l1 + l2)
        a0_true = np.cbrt(m1 + m2) * np.cbrt(p ** 2) * abs(m2 / (m1 + m2) - l2 / (l1 + l2))
        amax = a0_max_luminous(p, np.full(2, mgt), lm, mg)
        assert np.all(a0_true <= amax * (1 + 1e-3)), (m1, m2, a0_true, amax)    # grid resolution tolerance
    # 2. a 1.4 Msun dark companion of a K dwarf is flagged, although its dG > 0 (missed by the total-light test)
    r, dg = dark_ratio(0.8, 1.4, lm, mg), mg_ms(1.4, lm, mg) - mg_ms(0.8, lm, mg)
    assert r > 1.4, (r, dg)
    r2, dg2 = dark_ratio(1.3, 1.2, lm, mg), mg_ms(1.2, lm, mg) - mg_ms(1.3, lm, mg)
    assert r2 > 1 and dg2 > 0, (r2, dg2)
    # 3. a 0.9 Msun dark companion of a solar-type dwarf is degenerate with an M-dwarf-pair triple (Shahaf class II)
    r3 = dark_ratio(1.0, 0.9, lm, mg)
    assert 0.9 < r3 < 1.05, r3
    # 4. ratio is independent of the period (both a0 scale as P^(2/3))
    assert np.isclose(dark_ratio(1.0, 1.4, lm, mg, 0.3), dark_ratio(1.0, 1.4, lm, mg, 5.0))
    print(f'light-split test: MS+MS binaries never flagged; dark 1.4 around 0.8: ratio {r:.2f}; dark 1.2 around 1.3: '
          f'ratio {r2:.2f} with dG = {dg2:+.2f} (missed by the total-light test); dark 0.9 around 1.0: {r3:.2f} '
          f'(degenerate with a triple)')


# ------------------------------------------------------------------------------------------------------------ data
def load_subset(path, lm, mg, ms_col):
    s = pd.read_csv(path, dtype={'source_id': np.int64})
    for c in ['is_cand', 'is_bg']:                      # psql CSV writes booleans as t/f
        s[c] = s[c].map({'t': True, 'f': False}).astype(bool)
    s['plx'] = s.parallax - s.tentative_parallax_bias.fillna(0)
    s['eplx'] = 1.3 * s.parallax_error
    s['fm_c'] = cb.mass_function(s.a0, s.plx, s.period)
    s['slnf_c'] = cb.sigma_ln_fm(s.a0, s.ea0, s.plx, s.eplx, s.period, s.period_error.fillna(0))
    s['fm_lo'] = s.fm_c * np.exp(-2 * s.slnf_c)
    s['m2min'] = cb.m2_dark(s.fm_lo, s.m1)
    s['MG0'] = s.phot_g_mean_mag + 5 * np.log10(s.plx.where(s.plx > 0)) - 10 - s.ag.clip(lower=0).fillna(0)
    s['dG'] = mg_ms(s.m2min, lm, mg) - s.MG0
    s['ytr'] = mg_ms(s.m2min, lm, mg) - mg_ms(s.m2min / 2, lm, mg) + TWO
    s['dark1'] = s.dG < 0
    s['dark3'] = s.dG < s.ytr
    # test 2: observed photocentre orbit (2-sigma lower bound, au) vs the largest one a luminous companion can make
    p_yr = s.period / 365.25
    a0au = s.a0 / s.plx
    a0au_lo = a0au * np.exp(-2 * np.sqrt((s.ea0 / s.a0) ** 2 + (s.eplx / s.plx) ** 2))
    # main-sequence gate: dereddened CMD offset from the dwarf ridge line; an equal-mass MS pair is 0.753 mag brighter,
    # +0.25 mag margin; the faint side (+1) allows metal-poor dwarfs and photometric/extinction errors
    c0 = s.bp_rp - s.ebpminrp.clip(lower=0).fillna(0)
    inrange = (c0 > ms_col[0][0]) & (c0 < ms_col[0][-1])
    s['dMS'] = np.where(inrange, s.MG0 - np.interp(c0, *ms_col), np.nan)   # < 0: brighter than the ridge line
    s['onMS'] = (s.dMS > -1.0) & (s.dMS < 1.0)
    ok = np.isfinite(s.MG0) & (s.plx > 0) & s.onMS
    amax = np.full(len(s), np.nan)
    if ok.any():
        args = (p_yr[ok], s.MG0[ok], lm, mg)
        amax[ok.values] = np.maximum(a0_max_luminous(*args, 'single'), a0_max_luminous(*args, 'triple'))
    s['a0max_lum'] = amax
    s['logR'] = np.log10(a0au_lo / np.maximum(amax, 1e-6))   # > 0: no luminous companion (single or pair) fits
    s['dark_ls'] = s.onMS & (s.logR > 0)
    s['bh'] = s.source_id.map(cb.BH26)
    return s


# ------------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--test', action='store_true', help='run the self-tests only')
    a = ap.parse_args()
    cb._tests()
    lm, mg = load_ms(os.path.join(DATA, 'ext_mamajek', 'EEM_dwarf.txt'))
    test_ms(lm, mg)
    test_luminous(lm, mg)
    if a.test:
        return
    ms_col = load_ms_colour(os.path.join(DATA, 'ext_mamajek', 'EEM_dwarf.txt'))
    s = load_subset(os.path.join(DATA, 'subset.csv'), lm, mg, ms_col)
    ok = np.isfinite(s.m2min) & np.isfinite(s.dG)
    c, bg = s[s.is_cand & ok], s[s.is_bg & ok]

    # ---------- numbers
    lab = ['M2,min < 1.3 (WD range)', '1.3-3 (NS range)', '> 3 (BH range)']
    c = c.assign(mcls=pd.cut(c.m2min, [0, 1.3, 3, np.inf], labels=lab), dark_both=c.dark3 & c.dark_ls,
                 dark_any=c.dark3 | c.dark_ls)
    print(f'\nsubset {len(s)} rows: candidates {s.is_cand.sum()} (with M1 and finite dG: {len(c)}), '
          f'background {s.is_bg.sum()}')
    print('test 1 = total light (single+triple excluded); test 2 = light split (logR > 0)')
    print(c.groupby('mcls', observed=False).agg(N=('dG', 'size'), test1=('dark3', 'sum'), test2=('dark_ls', 'sum'),
                                                both=('dark_both', 'sum'), either=('dark_any', 'sum')).to_string())
    nb = bg.is_bg.sum()
    print(f'candidates on the MS (test 2 applicable): {int(c.onMS.sum())} of {len(c)} '
          f'({c.groupby("mcls", observed=False).onMS.sum().to_dict()})')
    print(f'background (1% of quality sample, {nb}): on MS {int(bg.onMS.sum())}; test1 {int(bg.dark3.sum())}, '
          f'test2 {int(bg.dark_ls.sum())}')
    k = s[s.bh.notna()].sort_values('bh')
    print(f'\nDR4 BHs in subset: {k.bh.nunique()}/26; with M1: {int(k.m1.notna().sum())}; '
          f'test 1: {int(k.dark3.sum())}; test 2: {int(k.dark_ls.sum())} (test 2 needs no M1)')
    print(k[['bh', 'solution_type', 'm1', 'm2min', 'MG0', 'dMS', 'dG', 'ytr', 'dark3', 'logR', 'dark_ls']]
          .to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    sel = c[c.dark_any & c.bh.isna()].sort_values('m2min', ascending=False)
    cols = ['source_id', 'solution_type', 'period', 'eccentricity', 'significance', 'phot_g_mean_mag', 'bp_rp', 'ag',
            'plx', 'MG0', 'm1', 'fm_c', 'fm_lo', 'm2min', 'dG', 'ytr', 'dark3', 'dMS', 'logR', 'dark_ls', 'mcls']
    sel[cols].to_csv(os.path.join(DATA, 'dark_candidates.csv'), index=False)
    print(f'\nnew candidates passing test 1 or test 2: {len(sel)} (test 1: {int(sel.dark3.sum())}, '
          f'test 2: {int(sel.dark_ls.sum())}, both: {int(sel.dark_both.sum())}) -> {DATA}/dark_candidates.csv')
    g2 = sel[sel.dark_ls & ~sel.dark3]
    print(f'found by test 2 only: {len(g2)} ({g2.mcls.value_counts().reindex(lab).to_dict()})')

    # ---------- plot
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(20, 8.5))
    XR, YR = (-1.0, 1.75), (-8, 12)
    col = np.select([c.m2min < 1.3, c.m2min < 3], [C_WD, C_NS], C_BH)
    xg = np.linspace(*XR, 300); m_ = 10 ** xg

    # panel 1: total-light test
    h = ax.hist2d(np.log10(bg.m2min), bg.dG, bins=[150, 160], range=[XR, YR], cmap='Greys', norm=LogNorm())
    fig.colorbar(h[3], ax=ax, label='N per pixel (1% random background of the quality sample)')
    ytr = mg_ms(m_, lm, mg) - mg_ms(m_ / 2, lm, mg) + TWO
    ax.fill_between(xg, YR[0], np.minimum(0, ytr), color=C_SHADE, alpha=0.07, lw=0)
    ax.axhline(0, color='k', lw=1.2)
    ax.plot(xg, ytr, color='k', ls='--', lw=1.2)
    ax.text(-0.97, -0.15, 'single MS companion excluded above the solid line', fontsize=9, va='bottom')
    ax.text(-0.97, -4.2, 'MS-binary (triple) companion also\nexcluded above the dashed line', fontsize=9, va='bottom')
    ax.scatter(np.log10(c.m2min), c.dG, s=np.where(c.dark3, 10, 3), c=col, lw=0,
               alpha=np.where(c.dark3, 0.9, 0.35), zorder=3)
    ax.scatter(np.log10(k.m2min), k.dG, s=110, marker='*', color=C_KNOWN, edgecolor='k', lw=0.6, zorder=6,
               label=f'DR4 BHs with M$_1$ ({int(k.m1.notna().sum())} of 26)')
    ax.set(ylim=YR, ylabel=r'$\Delta G$ = M$_{G,\rm MS}$(M$_{2,\min}$) − M$_{G,\rm obs}$  [mag]',
           title=f'Test 1, total light: is an MS companion of mass M$_{{2,\\min}}$ brighter than the whole system?\n'
                 f'candidates flagged (single + triple excluded, incl. known BHs): {int(c.dark3.sum())} of {len(c)}')
    ax.invert_yaxis()                                   # more strongly excluded at the top
    ax.text(-0.97, -7.6, 'shaded: companion must be dark (or the orbit is wrong)', fontsize=10, va='top', color=C_SHADE)

    # panel 2: light-split test
    YR2 = (-1.5, 1.0)
    h = bx.hist2d(np.log10(bg.m2min), bg.logR.clip(*YR2), bins=[150, 160], range=[XR, YR2], cmap='Greys',
                  norm=LogNorm())
    fig.colorbar(h[3], ax=bx, label='N per pixel (1% random background of the quality sample)')
    bx.axhspan(0, YR2[1], color=C_SHADE, alpha=0.07, lw=0)
    bx.axhline(0, color='k', lw=1.2)
    bx.axhline(0.1, color='k', lw=0.8, ls='--')
    bx.text(-0.97, 0.105, 'logR = 0.1: WD-mass companions of solar-type dwarfs are marginal below this', fontsize=8,
            ha='left', va='bottom')
    bx.scatter(np.log10(c.m2min), c.logR.clip(*YR2), s=np.where(c.dark_ls, 10, 3), c=col, lw=0,
               alpha=np.where(c.dark_ls, 0.9, 0.35), zorder=3)
    bx.scatter(np.log10(k.m2min), k.logR.clip(*YR2), s=110, marker='*', color=C_KNOWN, edgecolor='k', lw=0.6, zorder=6)
    bx.set(ylim=YR2, ylabel=r'log$_{10}$ [ a$_{0,\rm obs}$(2$\sigma$ low) / a$_{0,\max}$(any MS+MS or MS+MS-pair) ]',
           title=f'Test 2, light split: can any luminous MS companion (single or pair) plus an MS primary that\n'
                 f'share the observed light produce the photocentre orbit?  Only stars within 1 mag of the dwarf sequence.\n'
                 f'candidates flagged (incl. known BHs): {int(c.dark_ls.sum())} of {int(c.onMS.sum())} on the MS')
    bx.text(-0.97, 0.95, 'shaded: no luminous configuration fits -> companion must be dark (or the orbit is wrong)',
            fontsize=10, va='top', color=C_SHADE)
    bx.text(-0.97, -1.45, 'values clipped to the panel range', fontsize=8, va='bottom', color=INK2)

    for a_, y in [(ax, 1.2), (bx, 0.8)]:
        for x in [1.3, 3]:
            a_.axvline(np.log10(x), color=INK2, ls=':', lw=1)
        for x0, x1, t, cc in [(XR[0], np.log10(1.3), 'WD', C_WD), (np.log10(1.3), np.log10(3), 'NS', C_NS),
                              (np.log10(3), XR[1], 'BH', C_BH)]:
            a_.text(0.5 * (x0 + x1), y if a_ is ax else -1.25, t, ha='center', va='center', fontsize=14, color=cc,
                    weight='bold')
        a_.set(xlim=XR, xlabel=r'log$_{10}$ M$_{2,\min}$ [M$_\odot$]  (dark-companion solution, 2$\sigma$ lower f$_M$)')
    for cc, t in [(C_WD, 'WD range'), (C_NS, 'NS range'), (C_BH, 'BH range')]:
        ax.scatter([], [], s=10, color=cc, label=f'candidate, M$_{{2,min}}$ in {t}')
    ax.legend(loc='lower right', fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, 'dark_test.png'), dpi=120); plt.close(fig)
    print('plot: plots/dark_test.png')


if __name__ == '__main__':
    main()
