"""Axion width for product no-scale Kahler potentials K = -sum_i n_i ln(T_i + Tbar_i).
Light canonical mode phihat with u_i = d ln tau_i / d phihat, normalised sum_i (n_i/2) u_i^2 = 1.
Closed form: Gamma_aa = (m^3 / 32 pi M^2) * sum_{i massless} u_i^2   (reduces to m^3/(16 pi n) for one field).
r = Gamma_aa / (m^3/48 pi M^2) = 1.5 * sum_{massless} u_i^2.
Numerical cross-check of the closed form against the general h-formula (finite differences) for random n_i, u_i."""
import numpy as np
rng = np.random.default_rng(1)
def r_closed(n, u, mask): 
    u = u/np.sqrt(np.sum(n/2*u**2)); return 1.5*np.sum(u[mask]**2)
def r_numeric(n, u, mask):
    u = u/np.sqrt(np.sum(n/2*u**2)); idx = np.where(mask)[0]; eps = 1e-5
    def K(x): return np.array([n[i]/4*np.exp(-2*u[i]*x) for i in idx])   # K_aa(tau(phi)), tau_i0 = 1
    N = 1/np.sqrt(2*K(0)); h = N**2*2*(K(eps)-K(-eps))/(2*eps)          # canonical axions, h_aa
    return np.sum(h**2)*48/128                                           # Gamma/(m^3/48 pi) = Tr h^2 * 48/128
worst = 0
for _ in range(200):
    k = rng.integers(2, 6); n = rng.uniform(0.5, 3, k); u = rng.normal(size=k); mask = rng.random(k) < 0.7
    if not mask.any(): continue
    worst = max(worst, abs(r_closed(n,u,mask)/r_numeric(n,u,mask)-1))
print("max |closed/numeric - 1| over 200 random cases: %.1e" % worst)
print("\nfamily / mode                                   massless axions  r = Gamma_aa/(m^3/48 pi M^2)")
rows = [("LVS Swiss-cheese volume mode (n=3, 1 axion)",           3.0*0+1.0, "1 (exact, paper)"),
        ("K3-fibred volume eigenstate (dilation, 2 axions)",      2.0,       "2.000 (exact numerics)"),
        ("K3-fibred fibre mode (flat direction, 2 axions)",       2.5,       "2.500 (exact numerics)"),
        ("heterotic dilaton S, K=-ln(S+Sbar), n=1",               3.0,       "3 (closed form)"),
        ("heterotic overall T, n=3",                              1.0,       "1 (closed form)"),
        ("STU-type single modulus, n=1",                          3.0,       "3 (closed form)"),
        ("M-theory G2 single modulus, n=7 (axion not light in known schemes)", 3/7, "3/7 (closed form, not applicable)")]
for a,b,c in rows: print("%-70s r=%.3f   %s" % (a,b,c))
# how the minimal visible mass scales: R_min ~ r^-1/2, Gamma_X/Gamma_aa ~ 1/r  => M_min ~ r^(1/4)
print("\nM_min scales as r^(1/4):", {r: round(r**0.25,2) for r in (3/7,1,2,2.5,3)})
