"""Is the volume-modulus axion light enough to count as dark radiation?
In the Swiss-cheese model theta_b does not appear in W = W0 + A exp(-a T_s); perturbative and alpha' corrections preserve its shift symmetry.
It acquires a mass only from nonperturbative terms in T_b, e.g. an instanton B exp(-a_b T_b) (a_b >= 2 pi), giving m_a ~ m32 exp(-a_b tau_b / 2),
or from a hidden gauge group with f = T_b (Lambda ~ Mpl exp(-2 pi tau_b / b0)).
Requirement: relativistic at recombination, p_rec >> m_a, with p_rec = (m/2) (g_s(T_rec)/g_s(T_R))^(1/3) T_rec/T_R."""
import json, numpy as np
Mp = 2.435e18; eV = 1e-9   # GeV per eV ... masses below in GeV
Trec = 0.26e-9             # GeV (0.26 eV)
gs_rec = 3.91
H = json.load(open('higgs_sector_values.json'))['rows']
gf = 1/(9*np.sqrt(2))
D = json.load(open('dr_baryo.json'))['hh']
print("  V        tau_b     m32[GeV]   m[GeV]   T_R[GeV] g_R   p_rec[eV]  m_a,max (relativistic, p_rec/10) [eV]   log10(m_a/eV) from a_b=2pi instanton (m32 e^{-pi tau_b})")
for d in D:
    h = min(H, key=lambda x: abs(np.log(x['V']/d['V'])))
    m = d['m']; TR = d['TR']; m32 = m/h['mPhi_over_m32']; tb = (d['V']/gf + 13.9**1.5)**(2/3)
    gR = 90/np.pi**2*(d['m']**3/(48*np.pi*Mp**2)/d['Bmax']*Mp)**2/TR**4     # g_R implied by the stored T_R
    p = (m/2)*(gs_rec/gR)**(1/3)*Trec/TR/eV
    log_ma = np.log10(m32/eV) - np.pi*tb/np.log(10)
    print("%.2e  %.2e  %.2e  %.2e  %.2e  %5.1f  %.2e   %.2e                       %.3g" % (d['V'], tb, m32, m, TR, gR, p, p/10, log_ma))
print("\nThe axion must be lighter than about 5e3-3e4 eV (relativistic at recombination); an a_b = 2 pi instanton gives 10^(-4e5) to 10^(-2e6) eV.")
print("A hidden gauge group with f=T_b and b0 = 3N_c gives Lambda ~ Mpl exp(-2 pi tau_b / (3 N_c)): negligible unless N_c >~ tau_b/20 ~ 1e4.")
