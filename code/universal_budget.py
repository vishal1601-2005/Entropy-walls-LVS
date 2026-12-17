"""Universal dark-radiation baryon budget for a no-scale modulus with a massless axion.
Checks (i) Gamma_aa = m^3/(16 pi n Mpl^2) reproduces the LVS value for n=3 and the repo T_R,
(ii) the required visible-to-axion width ratio R_min = Gamma_X/Gamma_aa for the observed asymmetry."""
import json, numpy as np
Mp = 2.435e18
D = json.load(open('dr_baryo.json'))['hh']
print("n=3 consistency: T_R from Gamma_tot = Gamma_aa/B_max vs repo T_R")
for r in D:
    G = r['m']**3/(48*np.pi*Mp**2)/r['Bmax']
    gR = (90/np.pi**2)*(G*Mp)**2/r["TR"]**4   # g_R implied
    print("  V=%.1e m=%.2e TR_repo=%.1f GeV  implied g_R=%.1f" % (r['V'], r['m'], r['TR'], gR))
print("\nRequired Gamma_X/Gamma_aa at B_a=B_max, N_f=2 (R_min = eps_req (1-B)/(N_f eps_CP B)):")
print("  V          eps_req   R_min(eCP=1)  R_min(eCP=1e-3)  eps_CP needed at R=1e-5 (LVS-natural)")
for r in D:
    B = r['Bmax']; f = r['eps_req']*(1-B)/(2*B)
    print("  %.1e  %.2e  %.2e     %.2e         %.2e" % (r['V'], r['eps_req'], f, f/1e-3, f/1e-5))
