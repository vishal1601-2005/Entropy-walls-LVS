"""Modulus decay into a visible bath and hidden (dark) radiation: Boltzmann history with a third fluid.
   Gamma_tot = Gamma_vis + Gamma_hid,  B_a = Gamma_hid/Gamma_tot.  Hidden radiation rho_a ~ a^-4 (decoupled).
   Delta N_eff = rho_a/rho_nu1 evaluated at T_vis = 5 MeV (neutrinos still coupled; ratio constant afterwards).
   Closed forms (instantaneous decay):  Delta N_eff = (43/7) (10.75/g_*(T_R))^{1/3} B_a/(1-B_a).
   Baryon asymmetry from visible decays:  Y_B = eps_vis (1-B_a) eta_B kappa_Y T_R/m, with T_R defined by Gamma_tot.
"""
import numpy as np
from scipy.integrate import solve_ivp
from twobath import *
def history_dr(m, G, Ba, r=RI, ngrid=200000, tmax_N=800):
    rtot = 3*m**2*M**2; u0, v0 = np.log(r*rtot), np.log((1-r)*rtot)
    # clean implementation: track xa = rho_a a^4 / rtot ; source: Ba*Gamma*rho_phi/H * a^4 / rtot
    def rhs3(N, y):
        u, v, xa = y; rp, rr = np.exp(u), np.exp(v); ra = xa*rtot*np.exp(-4*N)
        H = np.sqrt((rp+rr+ra)/3)/M
        return [-3-G/H, -4+(1-Ba)*(G/H)*np.exp(u-v), Ba*(G/H)*np.exp(u+4*N)/rtot]
    ev = lambda N, y: (y[0]-y[1])-np.log(1e-8); ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs3, [0, tmax_N], [u0, v0, 0.0], method='LSODA', rtol=1e-10, atol=[1e-12, 1e-12, 1e-60], events=ev, dense_output=True)
    N = sol.t[-1]; u, v, xa = sol.y[:, -1]
    rr = np.exp(v); T = float(T_of_rho(rr)); Sfin = 4/3*rr*np.exp(3*N)/T
    Ra = xa*rtot                                       # rho_a a^4
    Tf = 5e-3; sf = 2*np.pi**2/45*g(Tf)*Tf**3; af = (Sfin/sf)**(1/3)
    dN = (Ra/af**4)/(7/4*np.pi**2/30*Tf**4)
    kY = np.exp(u0)/(Sfin*TR_of_Gamma(G))
    yvis = (1-Ba)*np.exp(u0)/(m*Sfin)          # baryon number yield per unit epsilon_vis: Y_B = eps_vis * eta_B * yvis
    return dict(dNeff=float(dN), Sfin=Sfin, kY=float(kY), T_end=T, yvis=float(yvis))
def dN_closed(Ba, TR): return 43/7*(10.75/g(TR))**(1/3)*Ba/(1-Ba)
if __name__ == "__main__":
    print("V, c_Gamma_tot, B_a, T_R, dNeff_num, dNeff_closed, ratio")
    for V, cm in [(4.3e7, 1.4), (1.6e8, 1.4)]:
        m = cm*M*V**-1.5
        for cG in (1/12/0.5, 1.0, 3.0, 10.0):          # total width in units m^3/4piM^2; hidden part fixed at 1/12
            Ba = (1/12)/cG; G = Gamma_of_m(m, cG); TR = TR_of_Gamma(G)
            if TR < 0.01: continue
            h = history_dr(m, G, Ba)
            print("%.1e  %.2f  %.4f  %.3g  %.4f  %.4f  %.3f" % (V, cG, Ba, TR, h['dNeff'], dN_closed(Ba, TR), h['dNeff']/dN_closed(Ba, TR)))

# ---- helpers shared by dr_baryo.py / make_dr_outputs.py
import json
_vac = sorted([x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3] + json.load(open('seq_vacua.json')), key=lambda x: x['V'])
_lV = np.log([x['V'] for x in _vac]); _lc = np.log([x['m_light']*x['V']**1.5/M for x in _vac])
def m_of_V(V): return float(np.exp(np.interp(np.log(V), _lV, _lc)))*M*V**-1.5
_E = json.load(open('effic_eps.json'))['eff']          # full-history eta_B(T_R) for c_Gamma = 1 (gen_effic_eps.py)
_hi = [(x['TR'], x['etaB']) for x in _E if x['TR'] >= 30]
def etaB_of_TR(TR):
    if TR < 30: return 1.0
    xs = np.log([30.]+[p[0] for p in _hi if p[0] > 30]+[3000.]); ys = [0.9997]+[p[1] for p in _hi if p[0] > 30]+[EQ]
    return float(np.interp(np.log(TR), xs, ys))
def eps_req(V, Ba):
    """required baryon number per visible decay and Delta N_eff for hidden branching Ba (Gamma_hid = Gamma_aa = m^3/48 pi M^2)"""
    m = m_of_V(V); G = Gamma_of_m(m, (1/12)/Ba); h = history_dr(m, G, Ba); TR = TR_of_Gamma(G)
    return Yobs/(etaB_of_TR(TR)*h['yvis']), h['dNeff'], TR
