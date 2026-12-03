"""Direct dark-companion test for Gaia DR4 astrometric orbits: minimum companion mass vs how bright that companion
would be if it were a main-sequence (MS) star. Makes plots/dark_test.png and dark_candidates.csv.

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


# ------------------------------------------------------------------------------------------------------------ data
def load_subset(path, lm, mg):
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
    if a.test:
        return
    s = load_subset(os.path.join(DATA, 'subset.csv'), lm, mg)
    ok = np.isfinite(s.m2min) & np.isfinite(s.dG)
    c, bg = s[s.is_cand & ok], s[s.is_bg & ok]

    # ---------- numbers
    lab = ['M2,min < 1.3 (WD range)', '1.3-3 (NS range)', '> 3 (BH range)']
    c = c.assign(mcls=pd.cut(c.m2min, [0, 1.3, 3, np.inf], labels=lab))
    print(f'\nsubset {len(s)} rows: candidates {s.is_cand.sum()} (with M1 and finite dG: {len(c)}), '
          f'background {s.is_bg.sum()}')
    print(c.groupby('mcls', observed=False).agg(N=('dG', 'size'), single_MS_excluded=('dark1', 'sum'),
                                                single_and_triple_excluded=('dark3', 'sum')).to_string())
    k = s[s.bh.notna()].sort_values('bh')
    print(f'\nDR4 BHs in subset: {k.bh.nunique()}/26; with M1: {int(k.m1.notna().sum())}; '
          f'pass single+triple exclusion: {int(k.dark3.sum())}')
    print(k[['bh', 'solution_type', 'm1', 'm2min', 'MG0', 'dG', 'ytr', 'dark3']]
          .to_string(index=False, float_format=lambda v: f'{v:.2f}'))
    sel = c[c.dark3 & c.bh.isna()].sort_values('m2min', ascending=False)
    cols = ['source_id', 'solution_type', 'period', 'eccentricity', 'significance', 'phot_g_mean_mag', 'bp_rp', 'ag',
            'plx', 'MG0', 'm1', 'fm_c', 'fm_lo', 'm2min', 'dG', 'ytr', 'mcls']
    sel[cols].to_csv(os.path.join(DATA, 'dark_candidates.csv'), index=False)
    print(f'\nnew candidates passing single+triple exclusion: {len(sel)} '
          f'({sel.mcls.value_counts().reindex(lab).to_dict()}) -> {DATA}/dark_candidates.csv')

    # ---------- plot
    fig, ax = plt.subplots(figsize=(11, 8))
    XR, YR = (-1.0, 1.75), (-8, 12)
    h = ax.hist2d(np.log10(bg.m2min), bg.dG, bins=[150, 160], range=[XR, YR], cmap='Greys', norm=LogNorm())
    fig.colorbar(h[3], ax=ax, label='N per pixel (1% random background of the quality sample)')
    xg = np.linspace(*XR, 300); m_ = 10 ** xg
    ytr = mg_ms(m_, lm, mg) - mg_ms(m_ / 2, lm, mg) + TWO
    ax.fill_between(xg, YR[0], np.minimum(0, ytr), color=C_SHADE, alpha=0.07, lw=0)
    ax.axhline(0, color='k', lw=1.2)
    ax.plot(xg, ytr, color='k', ls='--', lw=1.2)
    ax.text(-0.97, -0.15, 'single MS companion excluded above the solid line', fontsize=9, va='bottom')
    ax.text(-0.97, -4.2, 'MS-binary (triple) companion also\nexcluded above the dashed line', fontsize=9, va='bottom')
    for x in [1.3, 3]:
        ax.axvline(np.log10(x), color=INK2, ls=':', lw=1)
    for x0, x1, t, col in [(XR[0], np.log10(1.3), 'WD', C_WD), (np.log10(1.3), np.log10(3), 'NS', C_NS),
                           (np.log10(3), XR[1], 'BH', C_BH)]:
        ax.text(0.5 * (x0 + x1), 1.2, t, ha='center', va='center', fontsize=14, color=col, weight='bold')
    col = np.select([c.m2min < 1.3, c.m2min < 3], [C_WD, C_NS], C_BH)
    ax.scatter(np.log10(c.m2min), c.dG, s=np.where(c.dark3, 10, 3), c=col, lw=0,
               alpha=np.where(c.dark3, 0.9, 0.35), zorder=3)
    for cc, t in [(C_WD, 'WD range'), (C_NS, 'NS range'), (C_BH, 'BH range')]:
        ax.scatter([], [], s=10, color=cc, label=f'candidate, M$_{{2,min}}$ in {t}')
    ax.scatter(np.log10(k.m2min), k.dG, s=110, marker='*', color=C_KNOWN, edgecolor='k', lw=0.6, zorder=6,
               label=f'DR4 BHs with M$_1$ ({int(k.m1.notna().sum())} of 26)')
    ax.set(xlim=XR, ylim=YR,
           xlabel=r'log$_{10}$ M$_{2,\min}$ [M$_\odot$]  (dark-companion solution, 2$\sigma$ lower f$_M$)',
           ylabel=r'$\Delta G$ = M$_{G,\rm MS}$(M$_{2,\min}$) − M$_{G,\rm obs}$  [mag]',
           title='Must the companion be dark? Minimum companion mass vs its brightness if it were an MS star')
    ax.invert_yaxis()                                   # more strongly excluded at the top
    ax.legend(loc='lower right', fontsize=9)
    ax.text(-0.97, -7.6, 'shaded: companion must be dark (or the orbit is wrong)', fontsize=10, va='top', color=C_SHADE)
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, 'dark_test.png'), dpi=130); plt.close(fig)
    print('plot: plots/dark_test.png')


if __name__ == '__main__':
    main()
