"""Conversion efficiencies and required epsilon along the LVS (Swiss-cheese) family, from the full two-bath history.
 (i) eta_B, eta_L vs T_R for a modulus with Gamma = m^3/(4 pi M^2) (c_Gamma = 1), compared with the decay-bath (attractor) closed forms;
 (ii) required epsilon vs V in the sequestered-LVS window (m(V) from c_m(V) of the explicit vacua; eta_B and kappa_Y from the history).
Writes effic_eps.json."""
import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from twobath import *
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3] + json.load(open('seq_vacua.json'))
vac.sort(key=lambda x: x['V'])
lV = np.log([x['V'] for x in vac]); cm = np.log([x['m_light']*x['V']**1.5/M for x in vac])
c_m = lambda V: float(np.exp(np.interp(np.log(V), lV, cm)))
out = {'eff': [], 'eps': []}
# (i) efficiencies vs T_R
from scipy.optimize import brentq
def m_of_TR(TR): return brentq(lambda lm: np.log(TR_of_Gamma(Gamma_of_m(np.exp(lm)))/TR), np.log(1e3), np.log(1e13))
print("T_R   m   T_cross   eta_B   eta_L(two-bath)   eta_L(attractor closed form)")
for TR in [0.005, 0.018, 0.056, 0.2, 1, 3, 10, 30, 100, 300]:
    m = float(np.exp(m_of_TR(TR))); G = Gamma_of_m(m); h = history(m, G)
    from scipy.optimize import brentq as bq
    cl = None
    # decay-bath closed form with T_fo(T_R) from the steady-state window edge
    kap = lambda T: (np.pi**2*g(T)/36)/np.sqrt(np.pi**2*g(TR)/90)
    HE = lambda T: kap(T)*T**4/(TR**2*M)
    try:
        Tfo = bq(lambda T: np.log(lam_sph(T)/HE(T)), 100, 158.9)
        cl = EQ*4/15*g(TR)/g(Tfo)*(TR/Tfo)**4
    except Exception: pass
    out['eff'].append(dict(TR=TR, m=m, Tcross=T_cross(m, G), etaB=h['etaB'], etaL=h['etaL'], etaL_closed=cl))
    print("%.3g  %.2e  %.3g  %.4f  %.3e  %s" % (TR, m, T_cross(m, G), h['etaB'], h['etaL'], ("%.3e" % cl) if cl else "n/a"))
# (ii) epsilon vs V
print("\nV, m, T_R, eta_B, kappa_Y, eps_req")
for V in np.logspace(np.log10(6e6), np.log10(3e8), 14):
    m = c_m(V)*M*V**-1.5; G = Gamma_of_m(m); TR = TR_of_Gamma(G); h = history(m, G)
    eps = Yobs/(h['etaB']*h['kY']*TR/m); eps75 = Yobs/(h['etaB']*0.75*TR/m)
    out['eps'].append(dict(V=V, m=m, TR=TR, etaB=h['etaB'], kY=h['kY'], eps=eps, eps75=eps75))
    print("%.3e  %.3e  %.3e  %.4f  %.3f  %.3e  (kY=3/4: %.3e)" % (V, m, TR, h['etaB'], h['kY'], eps, eps75))
json.dump(out, open('effic_eps.json', 'w'), default=float, indent=1)
