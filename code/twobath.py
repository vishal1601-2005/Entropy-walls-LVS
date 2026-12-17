"""Two-bath moduli-dominated cosmology: Boltzmann system started at H = m with a pre-existing radiation bath.

Replaces the attractor-start solvers (emde.py, washout.py) wherever the modulus is light enough that the
electroweak epoch lies in the pre-existing bath (see Result 1 / Sec. 2 of the paper).

Conventions: M = reduced Planck mass; Gamma = c_Gamma m^3/(4 pi M^2); T_R from Gamma = H_RD(T_R);
kappa_Y = rho_phi,i a_i^3 /(S_fin T_R); sphaleron rate: lattice fit (D'Onofrio-Rummukainen-Tranberg 2014),
relaxation rate lambda = Gamma_sph/(c T^3), c = 0.118 (calibrated to T_* = 131.7 GeV in radiation domination).
"""
import numpy as np
from scipy.integrate import solve_ivp
M = 2.435e18
Yobs = 8.6e-11
Tc, aW, c_cal, EQ = 159.0, 0.0338, 0.118, 28/79
RI = 0.025   # largest modulus energy fraction at H = m allowed by the LVS barrier: rho_i <= 0.075 m^2 M^2 (barrier.py); r_i = rho_i/(3 m^2 M^2)
# same approximate g_*(T) as emde.py / washout.py (log-T interpolation)
Tt = np.array([1e-4, 0.05, 0.2, 0.5, 1, 3, 10, 100, 170, 1e4])
gt = np.array([10.75, 10.75, 50, 65, 75, 80, 86, 96, 106.75, 106.75])
def g(T): return np.interp(np.log(T), np.log(Tt), gt, left=10.75, right=106.75)
_Tg = np.logspace(-24, 16, 80001)
_rho = np.pi**2/30*g(_Tg)*_Tg**4
def T_of_rho(r): return np.exp(np.interp(np.log(r), np.log(_rho), np.log(_Tg)))
def Gam_sph_T4(T):
    T = np.asarray(T, float)
    return np.where(T < Tc, np.exp(np.minimum(0.83*T-147.7, 50)), 18*aW**5)
def lam_sph(T): return Gam_sph_T4(T)*T/c_cal           # relaxation rate [GeV]

def Gamma_of_m(m, cG=1.0): return cG*m**3/(4*np.pi*M**2)
def TR_of_Gamma(G):
    T = 1e-3
    for _ in range(80): T = np.sqrt(G*M/np.sqrt(np.pi**2*g(T)/90))
    return float(T)

# ---- analytic results of the paper -------------------------------------------------
def Ti(m, r=RI, gi=106.75): return (90*(1-r)/(np.pi**2*gi))**0.25*np.sqrt(m*M)
def D_tr(m, G, kY=0.75, r=RI, gi=106.75):
    return 4/3*kY*(1-r)/r*TR_of_Gamma(G)/Ti(m, r, gi)
def D_ss(T, G, kY=0.75):
    TR = TR_of_Gamma(G); return 16/75*kY*g(TR)/g(T)*(TR/T)**5
def T_cross(m, G, r=RI, gi=106.75):
    return Ti(m, r, gi)*(0.4*np.sqrt(r)/(1-r)*G/m)**0.4

# ---- full numerical history -----------------------------------------------------------
def history(m, G, r=RI, Tstop=60., ngrid=300000, tmax_N=800):
    """Integrate from H=m (rho_phi = r*3m^2M^2, rho_R=(1-r)*3m^2M^2) until the modulus has decayed and T<Tstop.
    Returns dict of arrays on a uniform N grid plus washout efficiencies."""
    rtot = 3*m**2*M**2; u0, v0 = np.log(r*rtot), np.log((1-r)*rtot)
    def rhs(N, y):
        u, v, B1, BL1, B2, BL2 = y
        rp, rr = np.exp(u), np.exp(v); H = np.sqrt((rp+rr)/3)/M
        T = float(T_of_rho(rr)); s = (G/H)*np.exp(u+3*N-u0)
        w = float(lam_sph(T))/H
        return [-3-G/H, -4+(G/H)*np.exp(u-v), s-w*(B1-EQ*BL1), s, -w*(B2-EQ*BL2), -s]
    def ev(N, y):
        g1 = (y[0]-y[1])-np.log(1e-8); g2 = np.log(float(T_of_rho(np.exp(y[1]))))-np.log(Tstop)
        return max(g1, g2)
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, [0, tmax_N], [u0, v0, 0, 0, 0, 0], method='LSODA', rtol=1e-10,
                    atol=[1e-12, 1e-12, 1e-45, 1e-45, 1e-45, 1e-45], events=ev, dense_output=True)
    Nend = sol.t[-1]; Ng = np.linspace(0, Nend, ngrid); Y = sol.sol(Ng)
    u, v = Y[0], Y[1]; rr = np.exp(v)
    T = T_of_rho(rr); H = np.sqrt((np.exp(u)+rr)/3)/M
    S = 4/3*rr*np.exp(3*Ng)/T
    return dict(N=Ng, T=T, H=H, S=S, w=lam_sph(T)/H, Sfin=S[-1], etaB=float(Y[2, -1]), etaL=-float(Y[4, -1]),
                BL1=float(Y[3, -1]), kY=float(np.exp(u0)/(S[-1]*TR_of_Gamma(G))), Tend=float(T[-1]))

def D_at(h, Tgen):
    i = np.where(h['T'] <= Tgen)[0]
    if len(i) == 0 or i[0] == 0: return None
    i = i[0]; f = (np.log(Tgen)-np.log(h['T'][i-1]))/(np.log(h['T'][i])-np.log(h['T'][i-1]))
    return float(np.exp(np.log(h['S'][i-1])+f*(np.log(h['S'][i])-np.log(h['S'][i-1])))/h['Sfin'])

def freezeout(h):
    """last time lambda_sph >= H. Returns (T_fo, H_fo, D(T_fo)); None if sphalerons never in equilibrium;
    if still in equilibrium when the modulus has decayed, freeze-out occurs in RD afterwards (D=1)."""
    idx = np.where(h['w'] >= 1)[0]
    if len(idx) == 0: return None
    i = idx[-1]
    if i >= len(h['w'])-5:
        Hrd = np.sqrt(np.pi**2*g(131.7)/90)*131.7**2/M
        return 131.7, Hrd, 1.0
    return float(h['T'][i]), float(h['H'][i]), float(h['S'][i]/h['Sfin'])

if __name__ == "__main__":      # self-test against the closed forms of the paper
    for V in (4e7, 1e9):
        m = 1.4*M*V**-1.5; G = Gamma_of_m(m); h = history(m, G)
        print("V=%.0e m=%.2e T_R=%.3g kY=%.3f  D_num=%.3e  D_ss=%.3e D_tr=%.3e  T_cross=%.3g  etaB=%.4f"
              % (V, m, TR_of_Gamma(G), h['kY'], D_at(h, 131.7), D_ss(131.7, G, h['kY']), D_tr(m, G, h['kY']), T_cross(m, G), h['etaB']))
