"""Power-law structure of the modulus couplings in (sequestered) LVS and the resulting widths relative to Gamma_aa.
No-scale structure: fermion masses (gauginos M_1/2 = F^S/2s, higgsino mu) scale as V^-2, scalar mass^2 (m_0^2, B mu) as V^-3.
With phi canonical, d ln V/d phi = sqrt(3/2)/M:  d_phi m_f = kappa_f m_f/M, kappa_f = 2 sqrt(3/2) = sqrt(6);  d_phi m^2 = kappa_s m^2/M, kappa_s = 3 sqrt(3/2).
KW widths:  Gamma_ff = m_Phi |d_phi m_f|^2/(4 pi),  Gamma_ss = |d_phi m^2|^2/(4 pi m_Phi),  Gamma_aa = m_Phi^3/(48 pi M^2)
 =>  Gamma_ff/Gamma_aa = 12 kappa_f^2 (m_f/m_Phi)^2 = 72 (m_f/m_Phi)^2 ;   Gamma_ss/Gamma_aa = 12 kappa_s^2 (m_s/m_Phi)^4 = 162 (m_s/m_Phi)^4 .
The first check compares these with the exact numbers of higgs_sector.py (higgs_sector_values.json)."""
import json, numpy as np
R = json.load(open('higgs_sector_values.json'))['rows']
kf, ks = np.sqrt(6.), 3*np.sqrt(1.5)
print("check against the exact F-term computation (higgs_sector.py):")
print("  V        kappa_mu(exact)  [power law %.3f]   kappa_H(exact, 2 terms) [power law %.3f]" % (kf, ks))
out = {'rows': []}
for r in R:
    mPhi = r['mPhi_over_m32']; mu = r['mu_over_m32']; mH = r['mH_sqrtV_over_m32']/np.sqrt(r['V'])
    kmu = np.sqrt(r['Ghh_over_Gaa']/(12*(mu/mPhi)**2))
    kH = np.sqrt(r['GHH_over_Gaa']/(2*12*(mH/mPhi)**4))
    out['rows'].append(dict(V=r['V'], kmu=kmu, kH=kH, mH_over_mPhi=mH/mPhi))
    print("  %.2e   %.3f             %.3f   (m_H/m_Phi = %.2f)" % (r['V'], kmu, kH, mH/mPhi))
# gauginos: M_1/2 = c M_P/V^2 ; c_m = m_Phi V^{3/2}/M_P
print("\nGamma(Phi->gaugino pair)/Gamma_aa = 72 c^2/(c_m^2 V),  M_1/2 = c M_P/V^2")
print("  V        c_m    c=1        c=10       c=100     (c=100 means M_1/2 = 1.6e6, 1.2e5, 8.8e3 GeV...)")
M = 2.435e18
for r in R[2:]:
    V = r['V']; cm = r['mPhi_over_m32']*np.sqrt(V)
    vals = [72*c**2/(cm**2*V) for c in (1, 10, 100)]
    print("  %.2e  %.2f  %.1e   %.1e   %.1e   | M_1/2(c=1)=%.2e GeV, m_Phi=%.2e GeV" % (V, cm, *vals, M/V**2, cm*M/V**1.5))
    out['rows'][R.index(r)].update(cm=cm, gaugino=vals)
# sfermions (local limit): m_0^2 = [15 (c_s-1/3)/(16 (a eps)^{3/2})] m_32^2/V  with (a eps)^{3/2} = (4 tau_s)^{-3/2}
ts = 13.9; coef = 15/(16*(4*ts)**-1.5)
print("\nsfermions, local limit (Aparicio et al. 3.15): m_0^2/m_Phi^2 = %.0f (c_s-1/3)/c_m^2 ; channel closed (m_0 > m_Phi/2) for c_s-1/3 > %.1e (c_m=1.45)" % (coef, 0.25*1.45**2/coef))
for d in (0.01, 0.1):
    ratio = 162*(coef*d/1.45**2)**2
    print("  c_s-1/3 = %.2f : m_0/m_Phi = %.1f ; if the light Higgs couples like m_0^2:  Gamma_hh/Gamma_aa ~ 162 (m_0/m_Phi)^4 = %.1e  (c_Gamma ~ %.0f)" % (d, np.sqrt(coef*d/1.45**2), ratio, ratio/12))
json.dump(out, open('sequestered_channels.json', 'w'), indent=1, default=float)

# ---- LaTeX table for the paper
import os
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper')
def sci(x):
    e = int(np.floor(np.log10(x))); m = x/10**e
    if round(m, 1) >= 10: m /= 10; e += 1
    return "$%.1f\\times10^{%d}$" % (m, e)
rows = out['rows'][2:]
L = []
L.append("gaugino pair, $M_{1/2}=\\Mpl/\\vol^2$ ($c=1$) & %s \\\\" % " & ".join(sci(r['gaugino'][0]) for r in rows))
L.append("gaugino pair, $M_{1/2}=10\\,\\Mpl/\\vol^2$ ($c=10$) & %s \\\\" % " & ".join(sci(r['gaugino'][1]) for r in rows))
L.append("higgsino pair, $z_0=1$ (exact $F$-terms) & %s \\\\" % " & ".join(sci(R[2+i]['Ghh_over_Gaa']) for i in range(3)))
L.append("sfermion pairs, local split case, $c_s-\\tfrac13=0.01$ & %s \\\\" % " & ".join("closed ($m_0=%.1f\\,m_\\Phi$)" % (np.sqrt(coef*0.01)/r['cm']) for r in rows))
L.append("light Higgs pair, same $\\partial_\\phi m^2$ scaling (estimate) & %s \\\\" % " & ".join(sci(162*(np.sqrt(coef*0.01)/r['cm'])**4) for r in rows))
open(os.path.join(P, 'tab_seqch.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n")
print("\n".join(L))
