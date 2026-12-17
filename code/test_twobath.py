"""Regression tests tying the paper's closed forms to the numerical solutions. Run: python3 test_twobath.py"""
import json, numpy as np, warnings
warnings.filterwarnings("ignore")
from twobath import *
ok = lambda name, cond, info="": print(("PASS " if cond else "FAIL ") + name + "  " + info) or cond
res = []
def case(V, cm=1.4):
    m = cm*M*V**-1.5; G = Gamma_of_m(m); h = history(m, G); return m, G, h
# decay bath (V = 4e7): D = D_ss to 2%
m, G, h = case(4e7); D = D_at(h, 131.7); r = D/D_ss(131.7, G, h['kY'])
res.append(ok("decay-bath law D_ss at V=4e7", abs(r-1) < 0.02, "D_num/D_ss=%.3f" % r))
# plateau (V = 1e9): D = D_tr to 3%
m, G, h = case(1e9); D = D_at(h, 131.7); r = D/D_tr(m, G, h['kY'])
res.append(ok("plateau D_tr at V=1e9", abs(r-1) < 0.03, "D_num/D_tr=%.3f" % r))
# crossover (V = 1e8): D = D_ss + D_tr to 25%
m, G, h = case(1e8); D = D_at(h, 131.7); r = D/(D_ss(131.7, G, h['kY'])+D_tr(m, G, h['kY']))
res.append(ok("sum law at the crossover V=1e8", abs(r-1) < 0.25, "D_num/(D_ss+D_tr)=%.3f" % r))
# continuity at T_cross
for V in (1e8, 1e9):      # T_cross formula assumes g_* changes little between T_i and T_cross (T_cross >~ 1 GeV)
    m, G, h = case(V); Tx = T_cross(m, G); r = D_ss(Tx, G, h['kY'])/D_tr(m, G, h['kY'])
    res.append(ok("D_ss(T_cross)=D_tr at V=%.0e" % V, 0.6 < r < 1.7, "ratio=%.2f" % r))
# closed-form eta_L (decay bath) vs numerics for T_R = 10 GeV
from scipy.optimize import brentq
m = brentq(lambda lm: np.log(TR_of_Gamma(Gamma_of_m(np.exp(lm)))/10.), np.log(1e3), np.log(1e13)); m = float(np.exp(m)); G = Gamma_of_m(m); h = history(m, G)
TR = 10.; kap = lambda T: (np.pi**2*g(T)/36)/np.sqrt(np.pi**2*g(TR)/90)
Tfo = brentq(lambda T: np.log(lam_sph(T)/(kap(T)*T**4/(TR**2*M))), 100, 158.9)
cl = EQ*4/15*g(TR)/g(Tfo)*(TR/Tfo)**4
res.append(ok("closed-form eta_L at T_R=10 GeV", abs(cl/h['etaL']-1) < 0.15, "closed/num=%.3f" % (cl/h['etaL'])))
m, G, h = case(1e10); res.append(ok("plateau D_tr at V=1e10", abs(D_at(h, 131.7)/D_tr(m, G, h['kY'])-1) < 0.03))
m10 = brentq(lambda lm: np.log(TR_of_Gamma(Gamma_of_m(np.exp(lm)))/30.), np.log(1e3), np.log(1e13)); h30 = history(float(np.exp(m10)), Gamma_of_m(float(np.exp(m10))))
res.append(ok("eta_B = 1 to 1e-3 for T_R=30 GeV", abs(h30['etaB']-1) < 1e-3, "eta_B=%.5f" % h30['etaB']))
# explicit vacua: m_32 = M/V, c_m in [0.8,2.3]
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3]
res.append(ok("explicit vacua m_3/2 = M/V (1%)", all(abs(x['m32']*x['V']/M-1) < 0.01 for x in vac)))
cms = [x['m_light']*x['V']**1.5/M for x in vac]
res.append(ok("explicit vacua c_m in [0.8,2.3]", min(cms) > 0.8 and max(cms) < 2.3, "range %.2f-%.2f" % (min(cms), max(cms))))
# AD (r_i = 0.025): with M_* = M_s the benchmark reaches Y_obs at V ~ 6.7e3; scaling Y_B/Y_obs ~ 0.4 (V/1e4)^(-9/4)
from ad_scan_Mstar import YB, zs
y = YB(6.7e3, zs(6.7e3), 0.51, 'swiss')/Yobs
res.append(ok("AD yield at M_*=M_s, V=6.7e3", 0.7 < y < 1.4, "Y_B/Y_obs=%.2f" % y))
y2 = YB(1e4, zs(1e4), 0.51, 'swiss')/Yobs
res.append(ok("AD scaling 0.4 (V/1e4)^(-9/4) at V=1e4", 0.3 < y2 < 0.5, "Y_B/Y_obs=%.3f" % y2))
# barrier: rho_i,max = 0.075 m^2 M^2 for every vacuum (barrier.py)
B = json.load(open('barrier.json'))
res.append(ok("LVS barrier = 0.075 m^2 M^2 (all vacua)", all(abs(b['barrier']-0.075) < 0.003 for b in B), "r_i,max=%.4f" % B[0]['ri_max']))
res.append(ok("Planckian shift to larger volume below barrier; to smaller volume above", all(b['rho_plus'] < b['barrier'] and b['rho_minus'] > 50*b['barrier'] for b in B)))
# dark radiation (darkrad.py): closed form for Delta N_eff and the sqrt(B_a) scaling of the required epsilon
from darkrad import history_dr, dN_closed, eps_req
V = 4.3e7; m = 1.4*M*V**-1.5; Ba = 1/12.; G = Gamma_of_m(m, 1.0); hd = history_dr(m, G, Ba)
res.append(ok("Delta N_eff closed form (V=4.3e7, B_a=1/12)", abs(hd['dNeff']/dN_closed(Ba, TR_of_Gamma(G))-1) < 0.10, "num/closed=%.3f" % (hd['dNeff']/dN_closed(Ba, TR_of_Gamma(G)))))
e1 = eps_req(V, 0.02)[0]; e2 = eps_req(V, 0.2)[0]; pred = (np.sqrt(0.2)/0.8**0.25)/(np.sqrt(0.02)/0.98**0.25)
res.append(ok("eps_req scales as sqrt(B_a)/(1-B_a)^(1/4)", abs(e2/e1/pred-1) < 0.10, "ratio num/pred=%.3f" % (e2/e1/pred)))
D = json.load(open('dr_baryo.json'))['hh']
res.append(ok("higgsino chain: eps_max(z0=1, eps_CP=1e-3) <= 1e-4 eps_req", all(2*1e-3*r['r1']*r['Bmax']/(1-r['Bmax']) < 1e-4*r['eps_req'] for r in D)))
# no-scale power laws: exact higgsino / Higgs-scalar widths vs kappa_f = sqrt(6), kappa_s = 3 sqrt(3/2)  (sequestered_channels.py)
import subprocess, sys
J = json.load(open('sequestered_channels.json'))['rows']
res.append(ok("kappa_mu = sqrt(6) within 3% (5 volumes)", all(abs(r['kmu']/np.sqrt(6)-1) < 0.03 for r in J), "range %.3f-%.3f" % (min(r['kmu'] for r in J), max(r['kmu'] for r in J))))
res.append(ok("kappa_H = 3 sqrt(3/2) within 3% (5 volumes)", all(abs(r['kH']/(3*np.sqrt(1.5))-1) < 0.03 for r in J), "range %.3f-%.3f" % (min(r['kH'] for r in J), max(r['kH'] for r in J))))
print("ALL PASS" if all(res) else "SOME FAILED"); raise SystemExit(0 if all(res) else 1)
