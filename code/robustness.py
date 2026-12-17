"""Sensitivity of the headline results to the two least-constrained inputs:
   c_Gamma (total width in units of m^3/4 pi M^2; 0.3 = dark-radiation floor, 8 = upper benchmark, 550 = Higgs-boson channel for z0 = 1)
   r_i     (modulus energy fraction at H = m; 0.025 = largest allowed by the LVS barrier, smaller = displacement tuned towards the minimum).
Writes robustness.json."""
import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.optimize import brentq
from twobath import *
import ad_scan_Mstar as AD
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3] + json.load(open('seq_vacua.json')); vac.sort(key=lambda x: x['V'])
lV = np.log([x['V'] for x in vac]); lc = np.log([x['m_light']*x['V']**1.5/M for x in vac])
m_of_V = lambda V: float(np.exp(np.interp(np.log(V), lV, lc)))*M*V**-1.5
variants = [("benchmark", 1.0, 0.025), ("c_G=0.3", 0.3, 0.025), ("c_G=8", 8.0, 0.025), ("c_G=550 (Higgs)", 550.0, 0.025), ("r_i=2.5e-3", 1.0, 0.0025), ("r_i=2.5e-4", 1.0, 0.00025), ("c_G=550, r_i=2.5e-4", 550.0, 0.00025)]
def Vroot(f, lo, hi):
    return float(np.exp(brentq(lambda l: f(np.exp(l)), np.log(lo), np.log(hi))))
res = {}
print("%-22s %10s %10s %10s %10s %10s %10s %10s %10s" % ("variant", "V_preosc", "V_EWdecay", "V_BBN", "eps(2.5e3)", "eps(BBN)", "V_AD(z=1)", "V_AD(Ms)", "Ymax_ax"))
for name, cG, r in variants:
    G_of = lambda V: Gamma_of_m(m_of_V(V), cG)
    TR = lambda V: TR_of_Gamma(G_of(V))
    # (1) any pre-oscillation asymmetry Y_init = 1e-2 :  D_tr * 1e-2 = Y_obs
    Vpre = Vroot(lambda V: np.log(D_tr(m_of_V(V), G_of(V), 0.73, r)*1e-2/Yobs), 1e4, 1e9)
    # (2) EW baryogenesis in the decay bath: T_R = 6.1 GeV
    Vew = Vroot(lambda V: np.log(TR(V)/6.1), 1e5, 1e10)
    # (3) BBN: T_R = 5 MeV ; epsilon there and at the smallest controlled volume
    Vb = Vroot(lambda V: np.log(TR(V)/5e-3), 1e7, 1e11)
    eps_b = Yobs/(0.704*TR(Vb)/m_of_V(Vb))
    eps_s = Yobs/(EQ*0.728*TR(2.5e3)/m_of_V(2.5e3))
    # (4) AD: Y scales as sqrt(c_G) (1-r)^{3/4}/r relative to the tabulated benchmark (c_G=1, r_i=0.025)
    fac = np.sqrt(cG)*((1-r)**0.75/r)/((1-0.025)**0.75/0.025)
    def Vad(zf):
        f = lambda lv_: np.log(fac*AD.YB(np.exp(lv_), zf(np.exp(lv_)) if callable(zf) else zf, 0.51, 'swiss')/Yobs)
        lo, hi = np.log(2.5e2), np.log(1e10)
        return float(np.exp(brentq(f, lo, hi))) if f(lo) > 0 > f(hi) else float('nan')
    Vad1 = Vad(1.0); Vads = Vad(AD.zs)
    # (5) blow-up axion: largest Y_max over the ten vacua on the full history
    Ym = 0
    for x in [v for v in json.load(open('lvs_explicit.json')) if v['V'] > 2e3]:
        m = x['m_light']; G = Gamma_of_m(m, cG); h = history(m, G, r); fo = freezeout(h)
        Tfo, Hfo, Dfo = fo; Nsm = 1/(aW*x['ts']); Fs = M*np.sqrt(2*x['Kss'])/(2*np.pi*Nsm)
        xi = (12/79)/(2*np.pi**2*g(Tfo)/45); Ym = max(Ym, xi*np.sqrt(6)*Hfo*M/(Fs*Tfo)*Dfo)
    res[name] = dict(Vpre=Vpre, Vew=Vew, Vbbn=Vb, eps_small=eps_s, eps_bbn=eps_b, Vad1=Vad1, Vads=Vads, Ymax_axion=Ym)
    print("%-22s %10.2e %10.2e %10.2e %10.2e %10.2e %10.2e %10.2e %10.2e" % (name, Vpre, Vew, Vb, eps_s, eps_b, Vad1, Vads, Ym), flush=True)
json.dump(res, open('robustness.json', 'w'), indent=1)
