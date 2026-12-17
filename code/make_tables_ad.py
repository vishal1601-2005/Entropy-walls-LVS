"""Affleck-Dine tables of the paper (paper/tab_ad1.tex, paper/tab_adzeta.tex) from ad_scan_Mstar.py (r_i = 0.025 benchmark)."""
import os, numpy as np
import ad_scan_Mstar as A
from scipy.optimize import brentq
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper')
def sci(x, d=1):
    if not np.isfinite(x): return "--"
    e = int(np.floor(np.log10(x))); m = x/10**e
    if round(m, d) >= 10: m /= 10; e += 1
    return "$%.*f\\times10^{%d}$" % (d, m, e)
def YB4(V, zeta, eps):      # LH_u, n=4:  |phi0|^2 = sqrt(c/3) m_AD M_*/lambda
    mm, TR = A.swiss(V); mAD = 0.1*A.M/V; Mst = zeta*A.M
    phi2 = np.sqrt(A.c/3)*mAD*Mst/A.lam; TAD = (90/(np.pi**2*A.g))**0.25*np.sqrt(mAD*A.M)
    Ti = (90*(1-A.r)/(np.pi**2*A.g))**0.25*np.sqrt(mm*A.M)
    return A.eta*eps*phi2*TAD/(4*mAD*A.M**2)*(TR/Ti)*(1-A.r)/A.r
def V4(eps):
    f = lambda l: np.log(YB4(np.exp(l), 1.0, eps)/A.Yobs); lo, hi = np.log(2.5e2), np.log(1e9)
    return float(np.exp(brentq(f, lo, hi))) if f(lo) > 0 > f(hi) else np.nan
E = (1.2, 0.51, 0.16)
rows = [("$udd$, Swiss-cheese", [A.Vmax(1, e) for e in E]), ("$udd$, K3-fibred", [A.Vmax(1, e, 'k3') for e in E]), ("$LH_u$, Swiss-cheese", [V4(e) for e in E])]
open(os.path.join(out, 'tab_ad1.tex'), 'w').write("\n".join("%s & %s \\\\" % (n, " & ".join(sci(v) for v in vs)) for n, vs in rows)+"\n")
L = []
for lab, z in (("$\\zeta=1$", 1), ("$\\zeta=0.1$", 0.1), ("$|\\phi_0|=M_s$", A.zc), ("$M_*=M_s$", A.zs)):
    L.append("%s & %s \\\\" % (lab, " & ".join([sci(A.Vmax(z, e)) for e in E]+[sci(A.Vmax(z, e, 'k3')) for e in E])))
open(os.path.join(out, 'tab_adzeta.tex'), 'w').write("\n".join(L)+"\n")
V0 = A.Vmax(1, 0.51); mm, TR = A.swiss(V0)
print(open(os.path.join(out, 'tab_ad1.tex')).read()); print(open(os.path.join(out, 'tab_adzeta.tex')).read())
print("baseline V=%.3e: m_3/2=%.3e m_mod=%.3e T_R=%.3e  M_s=%.3e  |phi0|/M_s(zeta=1)=%.0f" % (V0, A.M/V0, mm, TR, A.Ms(V0), (((1/5)**0.5*0.1*(A.M/V0)*A.M**3)**0.5)**0.5/A.Ms(V0)))
print("required m_mod for zeta=1, eps=0.51:", "%.2e" % (A.swiss(V0)[0]))
# ---- robustness table (robustness.json, from robustness.py)
import json
R = json.load(open('robustness.json'))
names = {"benchmark": "benchmark ($c_\\Gamma=1$, $r_i=0.025$)", "c_G=0.3": "$c_\\Gamma=0.3$", "c_G=8": "$c_\\Gamma=8$", "c_G=550 (Higgs)": "$c_\\Gamma=550$ (Higgs channel)",
         "r_i=2.5e-3": "$r_i=2.5\\times10^{-3}$", "r_i=2.5e-4": "$r_i=2.5\\times10^{-4}$", "c_G=550, r_i=2.5e-4": "$c_\\Gamma=550$, $r_i=2.5\\times10^{-4}$"}
L = []
for k, v in R.items():
    L.append("%s & %s & %s & %s & %s--%s & %s & %s & %s \\\\" % (names[k], sci(v['Vpre']), sci(v['Vew']), sci(v['Vbbn']), sci(v['eps_small'], 0), sci(v['eps_bbn'], 0), sci(v['Vad1']), sci(v['Vads']), sci(v['Ymax_axion'])))
open(os.path.join(out, 'tab_rob.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n")
print(open(os.path.join(out, 'tab_rob.tex')).read())
