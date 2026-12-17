"""Metric-independent bound: a visible fermion pair of mass M_X decays with Gamma_X/Gamma_aa = 12 kappa^2 (M_X/m)^2,
kappa = d ln M_X / d(phi/Mpl).  Baryogenesis needs Gamma_X/Gamma_aa >= R_min (Sec. budget), hence
   M_X/m >= sqrt(R_min/(12 kappa^2)),   kappa >= sqrt(R_min/(12 (M_X/m)^2)).
The channel is open only for M_X < m/2."""
import json, numpy as np
D = json.load(open('dr_baryo.json'))['hh']
Nf = 2
print("V        m[GeV]    R_min(1)   R_min(1e-3) | M_X,min[GeV] kappa=sqrt6 (eCP=1, 1e-3) | kappa_min for M_X=1TeV, 100TeV (eCP=1)")
rows = []
for r in D:
    B = r['Bmax']; m = r['m']; f = r['eps_req']*(1-B)/(Nf*B)
    Rm = {1.0: f/1.0, 1e-3: f/1e-3}
    Mx = {e: m*np.sqrt(Rm[e]/(12*6)) for e in Rm}
    kap = {M: np.sqrt(Rm[1.0]/(12*(M/m)**2)) for M in (1e3, 1e5)}
    rows.append((r['V'], m, Rm, Mx, kap))
    print("%.1e %.2e  %.2e   %.2e   | %.2e %.2e (m/2=%.1e) | %.0f  %.1f" % (r['V'], m, Rm[1.0], Rm[1e-3], Mx[1.0], Mx[1e-3], m/2, kap[1e3], kap[1e5]))

print("\nGaugino (gluino) pair, N_f=4/3; Gamma_ll/Gamma_aa = 72 c^2/(c_m^2 V) for M = c Mpl/V^2 (Table 7: 2.6e-6, 7.8e-7, 2.3e-7 at c=1)")
G1 = [2.6e-6, 7.8e-7, 2.3e-7]; Mp = 2.435e18
print("V        R_min(1)   c_min(eCP=1) M_min[GeV](1)  c_min(1e-3)  M_min[GeV](1e-3) | p_min for M=1TeV (eCP=1)  [M ~ V^-p, kappa=sqrt(3/2) p]")
for r, g1 in zip(D, G1):
    B = r['Bmax']; m = r['m']; V = r['V']; R1 = r['eps_req']*(1-B)/((4/3)*B)
    c1 = np.sqrt(R1/g1); c3 = np.sqrt(R1/1e-3/g1)
    kap = np.sqrt(R1/(12*(1e3/m)**2)); p = kap/np.sqrt(1.5)
    print("%.1e  %.2e   %.0f         %.1e       %.0f        %.1e          | %.0f" % (V, R1, c1, c1*Mp/V**2, c3, c3*Mp/V**2, p))

print("\nM_X,min [GeV] at kappa=sqrt6 for eps_CP = 1, 1e-2 (hidden-sector estimate of Kane-Winkler), 1e-3, and 3e-4 (their MSSM value):")
for r in D:
    B=r['Bmax']; m=r['m']; f=r['eps_req']*(1-B)/(2*B)
    print("  V=%.1e  " % r['V'] + "  ".join("%.1e" % (m*np.sqrt(f/e/72)) for e in (1,1e-2,1e-3,3e-4)))

# cross-check quoted in the paper: Gamma_hh/Gamma_aa = 12 kappa^2 (mu/m)^2 with kappa_mu = 2.5 against the exact F-term values
try:
    R = json.load(open('higgs_sector_values.json'))['rows']
    print("\nGamma_hh/Gamma_aa (z0=1): 12 kappa^2 (mu/m)^2 [kappa=2.5] vs exact F-terms")
    for r in R:
        if min(abs(np.log(r['V']/x)) for x in (1.2e7, 4.5e7, 1.7e8)) < 0.15:
            print("  V=%.2e  formula %.2e   exact %.2e" % (r['V'], 12*2.5**2*(r['mu_over_m32']/r['mPhi_over_m32'])**2, r['Ghh_over_Gaa']))
except FileNotFoundError:
    pass
