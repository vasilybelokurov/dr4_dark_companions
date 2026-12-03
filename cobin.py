"""Dark-companion diagnostics for Gaia astrometric orbits (photocentre orbits, solution_type Orbital/AstroSpectroSB1).

Units: a0 [mas], parallax [mas], P [d], masses [Msun].

Astrometric mass function (exact for a dark companion, where the photocentre is the luminous star):
    f_M = (a0/varpi)^3 / P_yr^2 = M2^3 / (M1 + M2)^2                         [a0/varpi in au]
It is M1-free and a strict lower bound on M2 (M2 > f_M for any M1 > 0).

Astrometric mass-ratio function (AMRF; Shahaf et al. 2019, MNRAS 487, 5610):
    A = (a0/varpi) / (M1^(1/3) P_yr^(2/3)) = (f_M / M1)^(1/3)
For a companion of mass ratio q = M2/M1 and G-band flux ratio S:
    A(q, S) = (1 + q)^(1/3) * (q/(1+q) - S/(1+S))
    dark companion (S = 0):          A = q / (1+q)^(2/3)
    single main-sequence companion:  S = q^alpha                 (q <= 1)
    triple, two equal MS stars:      S = 2 (q/2)^alpha           (q <= 2)
The MS and triple curves have maxima A_MS and A_triple; A > A_triple cannot be produced by luminous MS companions.
alpha is the G-band mass-luminosity slope (L_G ~ M^alpha); alpha = 4 is an approximation for ~0.5-1.5 Msun dwarfs.

Run the self-tests:  ~/Work/venvs/.venv/bin/python cobin.py
"""
import numpy as np

ALPHA = 4.0
DAYS_PER_YR = 365.25

# 26 'solid' DR4 BHs, Gaia Collaboration, Mazeh et al. 2026 (arXiv:2612.04279), Table 1: source_id -> BH number
BH26 = {4373465352415301632: 1, 5870569352746779008: 2, 4318465066420528000: 3, 6081751760764752640: 4,
        269409795101728128: 5, 482419939396318208: 6, 1107730481491145216: 7, 1857856724589659776: 8,
        1967933059893033472: 9, 2047645660063606144: 10, 2078568806098099840: 11, 2898663433685425024: 12,
        3454703849879783936: 13, 4103755493819511168: 14, 4144158418573343744: 15, 4235627310590648832: 16,
        4306674419080509312: 17, 4631221011454900864: 18, 4649839827835173120: 19, 4794771545020267136: 20,
        4967649197068254080: 21, 5318768172295153664: 22, 5370984769776187008: 23, 5599968713481553664: 24,
        5842914917272391424: 25, 6905816175086865792: 26}


def mass_function(a0, plx, period):
    """Astrometric mass function f_M [Msun] from a0 [mas], parallax [mas], period [d]."""
    return (a0 / plx) ** 3 / (period / DAYS_PER_YR) ** 2


def sigma_ln_fm(a0, ea0, plx, eplx, period, eperiod):
    """1-sigma error on ln f_M by linear propagation, ignoring the a0-parallax covariance."""
    return np.sqrt((3 * ea0 / a0) ** 2 + (3 * eplx / plx) ** 2 + (2 * eperiod / period) ** 2)


def amrf(fm, m1):
    """AMRF A = (f_M / M1)^(1/3)."""
    return np.cbrt(fm / m1)


def m2_dark(fm, m1, n_iter=60):
    """Solve M2^3 = f_M (M1 + M2)^2 for M2 (dark companion). Vectorised Newton; NaN where inputs are not finite/positive."""
    fm, m1 = np.broadcast_arrays(np.asarray(fm, float), np.asarray(m1, float))
    ok = np.isfinite(fm) & np.isfinite(m1) & (fm > 0) & (m1 > 0)
    f, m = fm[ok], m1[ok]
    x = np.maximum(f, np.cbrt(f * m ** 2)) * 1.5 + 0.1          # start above the root: g(x) is convex there
    for _ in range(n_iter):
        g = x ** 3 - f * (m + x) ** 2
        dg = 3 * x ** 2 - 2 * f * (m + x)
        x = x - g / dg
    out = np.full(fm.shape, np.nan); out[ok] = x
    return out


def amrf_curve(q, kind, alpha=ALPHA):
    """A(q) for kind in {'dark', 'ms', 'triple'}."""
    q = np.asarray(q, float)
    s = {'dark': 0 * q, 'ms': q ** alpha, 'triple': 2 * (q / 2) ** alpha}[kind]
    return (1 + q) ** (1 / 3) * (q / (1 + q) - s / (1 + s))


def amrf_limits(alpha=ALPHA):
    """(A_MS, A_triple): maxima of the luminous-companion curves."""
    return (amrf_curve(np.linspace(1e-4, 1, 20001), 'ms', alpha).max(),
            amrf_curve(np.linspace(1e-4, 2, 40001), 'triple', alpha).max())


def amrf_dark_m1(m1, m2):
    """AMRF of a dark companion of mass m2 around a star of mass m1."""
    return m2 / (m1 + m2) ** (2 / 3) / m1 ** (1 / 3)


def _tests():
    rng = np.random.default_rng(0)
    m1, m2 = rng.uniform(0.3, 3, 1000), rng.uniform(0.1, 50, 1000)
    fm = m2 ** 3 / (m1 + m2) ** 2
    assert np.allclose(m2_dark(fm, m1), m2, rtol=1e-10), 'M2 solver round trip'
    assert np.all(m2_dark(fm, m1) > fm), 'M2 > f_M'
    assert np.allclose(amrf(fm, m1), amrf_dark_m1(m1, m2)), 'AMRF definitions agree'
    q = m2 / m1
    assert np.allclose(amrf_curve(q, 'dark'), amrf_dark_m1(m1, m2)), 'dark curve = dark AMRF'
    # Kepler check: Sun + Jupiter-mass dark companion at 1 au -> a0 (au) = a * M2/Mtot, P = sqrt(a^3/Mtot) yr
    mt, a = 1.001, 1.0
    a0_au, p_yr = a * 0.001 / mt, np.sqrt(a ** 3 / mt)
    assert np.isclose(mass_function(a0_au * 10, 10.0, p_yr * DAYS_PER_YR), 0.001 ** 3 / mt ** 2), 'Kepler f_M'
    ams, atr = amrf_limits()
    assert 0.25 < ams < atr < 0.6, (ams, atr)
    # Gaia BH3 (DR4 catalogue values queried from WSDB on 2026-12-03): a0 = 26.885 mas, plx = 1.6599 mas, P = 4142.85 d
    fm3 = mass_function(26.885075, 1.659897, 4142.8534)
    assert 25 < fm3 < 40, fm3
    print(f'cobin tests passed: A_MS = {ams:.3f}, A_triple = {atr:.3f} (alpha = {ALPHA}); '
          f'BH3 f_M = {fm3:.2f} Msun, M2(M1=0.81) = {m2_dark(fm3, 0.81):.2f} Msun')


if __name__ == '__main__':
    _tests()
