"""Dark radiation and baryogenesis by modulus decay in LVS (paper Sec. 'Dark radiation and the baryon asymmetry').
Gamma_aa = m^3/(48 pi M^2) is fixed by the geometry; Gamma_tot = Gamma_aa/B_a.  Required baryon number per VISIBLE decay
eps_vis,req(B_a,V) from the full history (yield per visible decay y_vis, Y_B = eps_vis eta_B y_vis); Delta N_eff(B_a);
higgsino-chain bound  eps_vis <= 2 eps_CP (Gamma_hh/Gamma_aa) B_a/(1-B_a).  Writes dr_baryo.json."""
import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.optimize import brentq
from darkrad import *
# m_of_V and eps_req are defined in darkrad.py
out = {}
# (1) scaling check at V = 4.3e7:  eps_req = eps0 sqrt(B_a)/(1-B_a)^{1/4}
print("(1) scaling check, V=4.3e7")
V = 4.3e7; base = None
for Ba in (0.02, 0.0833, 0.2, 0.5):
    e, dn, TR = eps_req(V, Ba); f = np.sqrt(Ba)/(1-Ba)**0.25
    base = base or e/f
    print("  B_a=%.4f  eps_req=%.3e  eps_req/[sqrt(Ba)/(1-Ba)^(1/4)]=%.3e  dNeff=%.3f  T_R=%.3g" % (Ba, e, e/f, dn, TR))
# (2) required eps vs B_a and Delta N_eff at the sequestered-window volumes; Higgsino bound
KWmax = 7e-4
hs = {1.24e7: 4.427e-5, 4.52e7: 1.296e-5, 1.66e8: 3.759e-6}      # Gamma_hh/Gamma_aa per z0^2 (higgs_sector.py; mu = -4.0 z0 m32/V)
print("\n(2) V, T_R(B_a^max), B_a^max (dNeff<=0.17), eps_req(B_a^max), z0_min for eps_CP = 7e-4, 1e-2, 1 ; mu_min [GeV] ; eps_max(z0=1)")
out['hh'] = []
for V, r1 in hs.items():
    m = m_of_V(V)
    Bm = brentq(lambda B: eps_req(V, B)[1]-0.17, 0.005, 0.4)               # B_a at Delta N_eff = 0.17 (ACT DR6, 95% CL)
    e, dn, TR = eps_req(V, Bm)
    row = dict(V=V, m=m, Bmax=Bm, TR=TR, eps_req=e, r1=r1)
    for tag, ecp in (("kw", KWmax), ("1e-2", 1e-2), ("1", 1.0)):
        z2 = e/(2*ecp*r1*Bm/(1-Bm)); row['z0_'+tag] = float(np.sqrt(z2)); row['mu_'+tag] = float(4.0*np.sqrt(z2)*(M/V)/V)
    row['eps_max_z1'] = 2*KWmax*r1*Bm/(1-Bm); row['eps_max_z1_ecp1'] = 2*1.0*r1*Bm/(1-Bm)
    out['hh'].append(row)
    print("  V=%.2e m=%.2e T_R=%.3g B_a^max=%.3f eps_req=%.2e | z0_min = %.0f, %.0f, %.1f | mu_min = %.2e, %.2e, %.2e | eps_max(z0=1)=%.1e (eps_CP=1: %.1e)" %
          (V, m, TR, Bm, e, row['z0_kw'], row['z0_1e-2'], row['z0_1'], row['mu_kw'], row['mu_1e-2'], row['mu_1'], row['eps_max_z1'], row['eps_max_z1_ecp1']))
# (3) Delta N_eff upper bound implied by baryogenesis for given eps_max, along V
print("\n(3) V, eps_0 (eps_req at B_a=1/12), dNeff_max for eps_max = 1e-4, 1e-3, 1e-2")
out['dn'] = []
for V in (1e4, 1e5, 1e6, 1e7, 3e7, 1e8, 3e8, 1e9):
    e0, dn0, TR0 = eps_req(V, 1/12.)
    row = dict(V=V, eps0=e0, TR0=TR0); txt = []
    for emax in (1e-4, 1e-3, 1e-2):
        f = lambda B: eps_req(V, B)[0]-emax
        try:
            Bm = brentq(f, 1e-4, 0.8) if f(1e-4) < 0 < f(0.8) else (0.8 if f(0.8) < 0 else 1e-4)
        except Exception: Bm = np.nan
        dn = eps_req(V, Bm)[1] if np.isfinite(Bm) else np.nan; row['dn_%g' % emax] = dn; txt.append("%.3g" % dn)
    out['dn'].append(row); print("  V=%.1e eps0=%.2e T_R(1/12)=%.3g  dNeff_max: %s" % (V, e0, TR0, ", ".join(txt)), flush=True)
json.dump(out, open('dr_baryo.json', 'w'), indent=1, default=float)
