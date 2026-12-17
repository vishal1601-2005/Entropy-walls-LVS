"""Tables of the revised paper that depend on the two-bath history (Sec. 2, Sec. 5):
 (A) dilution, efficiencies and required epsilon in the ten explicit Swiss-cheese vacua,
 (B) blow-up-cycle axion evaluated on the full history,
 (C) cross-model entropy-wall table (Kane-Winkler UV constructions + sequestered LVS),
 writes twobath_results.json and prints the numbers quoted in the paper."""
import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from twobath import *
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3]       # ten LVS vacua (V = 2.5e3 ... 1e16)
HRD = np.sqrt(np.pi**2*g(131.7)/90)*131.7**2/M
res = {'vacua': [], 'cross': [], 'seq': []}
print("(A)/(B) explicit vacua: V, m_tau_b, T_R, T_cross, D_num, D_ss, D_tr, kappa_Y, eta_B, eta_L, T_fo, H_fo/H_RD, D(T_fo), Gam_rho/H_fo, Y_max_axion, eps_req")
for x in vac:
    V, m = x['V'], x['m_light']; G = Gamma_of_m(m); TR = TR_of_Gamma(G)
    h = history(m, G); D = D_at(h, 131.7); kY = h['kY']
    fo = freezeout(h)
    Nsm = 1/(aW*x['ts']); Fs = M*np.sqrt(2*x['Kss'])/(2*np.pi*Nsm)            # N_SM = alpha_W^-1/tau_s
    Gr = 3/8*aW**2*x['m_rho']**3/(32*np.pi**3*Fs**2)
    Tfo, Hfo, Dfo = fo
    xi = (12/79)/(2*np.pi**2*g(Tfo)/45)
    Ymax = xi*np.sqrt(6)*Hfo*M/(Fs*Tfo)*Dfo
    eta = EQ if TR > 200 else h['etaB']
    eps = Yobs/(h['etaB']*kY*TR/m)
    r = dict(V=V, m=m, TR=TR, Tcross=T_cross(m, G), D=D, Dss=D_ss(131.7, G, kY) if True else None, Dtr=D_tr(m, G, kY), kY=kY,
             etaB=h['etaB'], etaL=h['etaL'], Tfo=Tfo, Hfo_over_HRD=Hfo/HRD, Dfo=Dfo, Fs=Fs, Gr_over_Hfo=Gr/Hfo, Ymax_axion=Ymax, eps_req=eps)
    res['vacua'].append(r)
    print("V=%.2e m=%.2e TR=%.2e Tx=%.2e D=%s Dss=%.2e Dtr=%.2e kY=%.3f etaB=%.4f etaL=%.2e Tfo=%.1f H/HRD=%.2e Dfo=%.2e Fs=%.2e G/H=%.2e Ymax=%.2e eps=%.2e" %
          (V, m, TR, r['Tcross'], ("%.3e" % D) if D else "n/a", r['Dss'], r['Dtr'], kY, r['etaB'], r['etaL'], Tfo, r['Hfo_over_HRD'], Dfo, Fs, r['Gr_over_Hfo'], Ymax, eps))
# (C) cross-model: Gamma = c m^3/M^2 (Kane-Winkler convention)
cases = {"IIB/KKLT": [(1e6, .13), (8e6, .13)], "heterotic": [(2e6, .21), (6e6, .21)], "G2": [(6e4, .1), (1.6e5, .1), (6e4, 36), (1.6e5, 36)]}
print("\n(C) cross-model: model, T_R, T_cross, D_num, D_ss(attractor, old), eta_L, eta_B, eps_req")
for name, cs in cases.items():
    rows = []
    for m, c in cs:
        G = c*m**3/M**2; TR = TR_of_Gamma(G); h = history(m, G); D = D_at(h, 131.7)
        rows.append(dict(m=m, c=c, TR=TR, Tx=T_cross(m, G*1.0), D=D, Dss=D_ss(131.7, G, 0.75), etaL=h['etaL'], etaB=h['etaB'], eps=Yobs/(0.75*TR/m)))
    res['cross'].append((name, rows))
    rg = lambda k: (min(r[k] for r in rows), max(r[k] for r in rows))
    print("%-10s TR %.2g-%.2g  Tx %.2g-%.2g  D %.0e-%.0e  Dss_old %.0e-%.0e  etaL %.0e-%.0e  eps %.1e-%.1e" % ((name,)+rg('TR')+rg('Tx')+rg('D')+rg('Dss')+rg('etaL')+rg('eps')))
# sequestered LVS: explicit vacua at the window volumes (seq_vacua.py, repo solver)
print("\nsequestered LVS (explicit vacua)")
for x in json.load(open('seq_vacua.json')):
    v, m = x['V'], x['m_light']; G = Gamma_of_m(m); TR = TR_of_Gamma(G); h = history(m, G); D = D_at(h, 131.7)
    r = dict(V=v, m=m, TR=TR, D=D, Dss=D_ss(131.7, G, h['kY']), Dtr=D_tr(m, G, h['kY']), etaL=h['etaL'], etaB=h['etaB'], kY=h['kY'],
             eps=Yobs/(h['etaB']*h['kY']*TR/m), eps75=Yobs/(0.75*TR/m), msoft=M/v**2, m32=x['m32'])
    res['seq'].append(r)
    print("V=%.3e m=%.2e TR=%.3g D=%.2e (Dss %.1e, Dtr %.1e) etaL=%.2e etaB=%.4f kY=%.3f eps=%.2e (kY=3/4: %.2e) m_soft=M/V^2=%.3g GeV" % (v, m, TR, D, r['Dss'], r['Dtr'], r['etaL'], r['etaB'], r['kY'], r['eps'], r['eps75'], r['msoft']))
Vv = np.array([x['V'] for x in vac])[::-1]
# BBN edge (T_R = 5 MeV) and eps range
TRv = np.array([x['TR'] for x in res['vacua']])[::-1]
lV = lambda T: float(np.exp(np.interp(np.log(T), np.log(TRv[::-1]), np.log(Vv[::-1]))))
print("\nBBN: V(T_R=5 MeV) = %.2e ; V(T_R=4 MeV) = %.2e" % (lV(5e-3), lV(4e-3)))
json.dump(res, open('twobath_results.json', 'w'), default=float, indent=1)
