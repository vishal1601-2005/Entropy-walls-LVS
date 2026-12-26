"""Heavy-pair yield from final-state showers in modulus decay, and the light-Higgs test.

phi (mass m) -> H H^dagger, each parent of energy E = m/2.  Each emits a virtual gauge boson
(mass^2 s, energy fraction z) which splits into a higgsino pair:
  n = sum_{SU(2),U(1)} int ds/s [a(s) T/(3 pi)] h(s) int_{sqrt(s)/E}^1 dz (a(s) C/pi) (1-z)/z
                                                    * ln(1 + z^2 E^2/((1-z) s))
h = (1+2M^2/s) sqrt(1-4M^2/s).  One-loop SM running, evaluated at sqrt(s).
No Sudakov factors, no secondary branching, no production in the plasma.
Writes paper/tab_shower.tex.  Inputs: dr_baryo.json and darkrad.eps_req.
Band: s_max = E^2/4 ... E^2, couplings scaled by 0.85 ... 1.15 (a rough guide, not an error bar).
"""
import numpy as np
from scipy.integrate import quad

MZ = 91.19
alpha2 = lambda q: 1 / (29.6 + (19 / 6) / (2 * np.pi) * np.log(q / MZ))
alphaY = lambda q: 1 / (98.4 - (41 / 6) / (2 * np.pi) * np.log(q / MZ))
GROUPS = [(alpha2, 0.5, 0.75), (alphaY, 0.5, 0.25)]   # (coupling, T of higgsinos, C of parent)


def pairs_per_parent(E, M, smax_frac=1.0, k=1.0):
    total = 0.0
    for alpha, T, C in GROUPS:
        def outer(u):
            s = np.exp(u)
            a = k * alpha(np.sqrt(s))
            h = (1 + 2 * M**2 / s) * np.sqrt(max(1 - 4 * M**2 / s, 0))
            f = lambda z: (1 - z) / z * np.log1p(z * z * E * E / ((1 - z) * s))
            z0 = min(np.sqrt(s) / E, 1.0)
            return a * T / (3 * np.pi) * h * a * C / np.pi * quad(f, z0, 1 - 1e-12, limit=200)[0]
        lo, hi = np.log(4 * M**2), np.log(smax_frac * E**2)
        if hi > lo:
            total += quad(outer, lo, hi, limit=200)[0]
    return total


def band(E, M):
    return (pairs_per_parent(E, M), pairs_per_parent(E, M, 0.25, 0.85), pairs_per_parent(E, M, 1.0, 1.15))


def sci(x):
    e = int(np.floor(np.log10(x))); m = x / 10**e
    if round(m, 1) >= 10: m /= 10; e += 1
    return "$%.1f\\times10^{%d}$" % (m, e)


if __name__ == "__main__":
    import json, os, warnings
    warnings.filterwarnings("ignore")
    from darkrad import eps_req
    D = json.load(open('dr_baryo.json'))['hh']
    lines = []
    for r in D:
        V, m, B = r['V'], r['m'], r['Bmax']
        need = r['eps_req'] * (1 - B) / 2              # pairs per decay, times 1/eps_CP
        cells = []
        for M in (1e3, 1e4, 1e5):
            n, lo, hi = (2 * (1 - B) * x for x in band(m / 2, M))
            cells += [sci(n), sci(need / n)]
            print(f"V={V:.1e} M={M:.0e} n={n:.2e} [{lo:.1e},{hi:.1e}] need={need:.2e}/eps  eps_min={need/n:.2e}")
        lines.append("%s & %s & %s \\\\" % (sci(V), sci(need), " & ".join(cells)))
    here = os.path.dirname(os.path.abspath(__file__))
    open(os.path.join(here, '..', 'paper', 'tab_shower.tex'), 'w').write("\n".join(lines) + "\n\\bottomrule\n")
    # light-Higgs example: Gamma_hh/Gamma_aa = 500
    for r in D:
        V, m, B = r['V'], r['m'], 1 / 501
        e, dn, TR = eps_req(V, B)
        n = 2 * (1 - B) * pairs_per_parent(m / 2, 1e3)
        print(f"light Higgs V={V:.1e}: T_R={TR:.3g} eps_req={e:.2e} n(1TeV)={n:.2e} eps_min={e*(1-B)/(2*n):.2e}")
