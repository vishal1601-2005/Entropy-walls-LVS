"""LaTeX fragments (paper/tab_*.tex) from twobath_results.json, seq_vacua.json, effic_eps.json. No typed-in numbers."""
import json, os, numpy as np, warnings
warnings.filterwarnings("ignore")
from twobath import *
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper')
R = json.load(open('twobath_results.json'))
def sci(x, d=1):
    if x == 0: return "0"
    e = int(np.floor(np.log10(abs(x)))); mnt = x/10**e
    if round(mnt, d) >= 10: mnt /= 10; e += 1
    return ("$%.*f\\times10^{%d}$" % (d, mnt, e)) if e != 0 else "$%.*f$" % (d, mnt)
rng = lambda a, b, d=0: "%s--%s" % (sci(a, d), sci(b, d))
# ---- tab_twobath: explicit vacua with V >= 4e7 (the regime where the two baths matter) + the extremes
rows = [r for r in R['seq']] + [r for r in R['vacua'] if r['V'] in [x['V'] for x in R['vacua']] and r['V'] > 4e8 and r['V'] < 1e12 or r['V'] > 9e15]
rows = sorted(rows, key=lambda r: r['V'])
L = []
for r in rows:
    m = r['m']; G = Gamma_of_m(m)
    L.append("%s & %s & %s & %s & %s & %s & %s & %s \\\\" % (sci(r['V']), sci(m), sci(r['TR']), sci(T_cross(m, G)), sci(r['D']), sci(D_ss(131.7, G, r['kY'])), sci(D_tr(m, G, r['kY'])), sci(D_ss(131.7, G, r['kY'])+D_tr(m, G, r['kY']))))
open(os.path.join(out, 'tab_twobath.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n")
# ---- tab_fs: blow-up axion on the full history (ten vacua)
L = []
for r in sorted(R['vacua'], key=lambda r: -r['V']):
    L.append("%s & %s & %s & %s & %s & %s & %s \\\\" % (sci(r['V']), sci(r['Fs']), ("%.0f" % r['Tfo']) if r['Tfo'] > 131.75 else "131.7",
            (sci(r['Hfo_over_HRD'], 0) if r['Hfo_over_HRD'] >= 100 else "%.0f" % r['Hfo_over_HRD']) if r['Hfo_over_HRD'] > 1.5 else "1", sci(r['Dfo']) if r['Dfo'] < 0.99 else "1", sci(r['Gr_over_Hfo']), sci(r['Ymax_axion'])))
open(os.path.join(out, 'tab_fs.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n")
# ---- tab_cross rows: ranges over the corner cases; sequestered window from the c_m(V) family
cr = {n: rows_ for n, rows_ in R['cross']}
def rg(rows_, k): return min(r[k] for r in rows_), max(r[k] for r in rows_)
names = [("IIB / KKLT", "IIB/KKLT", "open"), ("heterotic", "heterotic", "open"), ("$G_2$", "G2", "open")]
L = []
for lab, key, gp in names:
    rr = cr[key]
    L.append("%s & %.2g--%.2g & %s & %s & %s & %s \\\\" % (lab, *rg(rr, 'TR'), rng(*rg(rr, 'D')), rng(*rg(rr, 'etaL')), rng(*[min(r['eps'] for r in rr), max(r['eps'] for r in rr)], 1), gp))
# sequestered LVS: window 1.5e7 <= V <= 1.5e8 from the c_m(V) family (effic_eps grid endpoints + explicit vacua)
E = json.load(open('effic_eps.json'))['eps']
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3] + json.load(open('seq_vacua.json')); vac.sort(key=lambda x: x['V'])
lV = np.log([x['V'] for x in vac]); cm = np.log([x['m_light']*x['V']**1.5/M for x in vac]); c_m = lambda V: float(np.exp(np.interp(np.log(V), lV, cm)))
sq = []
for V in (1.5e7, 1.5e8):
    m = c_m(V)*M*V**-1.5; G = Gamma_of_m(m); h = history(m, G); sq.append(dict(V=V, TR=TR_of_Gamma(G), D=D_at(h, 131.7), etaL=h['etaL'], eps=Yobs/(0.75*TR_of_Gamma(G)*h['etaB']/m)))
rs = lambda k: (min(s[k] for s in sq), max(s[k] for s in sq))
L.append("sequestered LVS & %.2g--%.0f & %s & %s & %s & closed \\\\" % (*rs('TR'), rng(*rs('D')), rng(*rs('etaL')), rng(*rs('eps'), 1)))
open(os.path.join(out, 'tab_cross.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n")
print(open(os.path.join(out, 'tab_twobath.tex')).read()); print(open(os.path.join(out, 'tab_fs.tex')).read()); print(open(os.path.join(out, 'tab_cross.tex')).read()); print(sq)
