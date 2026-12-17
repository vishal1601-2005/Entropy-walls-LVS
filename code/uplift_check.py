"""Does the budget survive an uplift to Minkowski space?  The explicit vacua are AdS (no uplift).  Add the standard anti-D3 uplift
V_up = D / Vol^(4/3) (Vol = gamma(tau_b^{3/2}-tau_s^{3/2}) + xi_hat/2, the argument of the logarithm in K), tune D so that V_min = 0, re-solve
and compare, at fixed N (nearly fixed V), the light-modulus mass and its axion width with the AdS values.
Budget scalings used: Gamma_aa ~ r m^3 ; eps_req ~ m/T_R ~ m^(-1/2) r^(-1/2) ; M_min ~ m R_min^(1/2) ~ m^(3/4) r^(1/4)  (r = Gamma_aa/(m^3/48 pi M^2))."""
import mpmath as mp, swiss3 as s3, swiss4 as s4
mp.mp.dps = 110
V0 = s3.V
def solve(gs, N, D=0):
    Vup = lambda tb, ts, ph, P: V0(tb, ts, ph, P) + D/(s3.gf*(tb**1.5 - ts**1.5) + P[3]/2)**(mp.mpf(4)/3)
    s4.V = Vup
    P, t, v, fv, tmin = s4.reduced(gs, N)      # AdS starting point (reduced() uses its own analytic reduced potential)
    r = s4.refine(P, t, v)
    return r
def lightmode_h(r):
    """h = d_phi ln K_bb along the light canonical mode (massless axion theta_b); Gamma_aa/(m^3/48 pi) = (48/128) h^2."""
    tb, ts, P, H, ok, Vmin = r
    xh = P[3]; Km = mp.matrix(s3.fKij(tb, ts, xh)); G = 2*Km
    Hm = mp.matrix([[H[0,0], H[0,1]], [H[1,0], H[1,1]]]); ev, vec = mp.eig(G**-1*Hm)
    i = min(range(2), key=lambda k: mp.re(ev[k])); u = mp.matrix([mp.re(vec[0,i]), mp.re(vec[1,i])]); u = u/mp.sqrt((u.T*G*u)[0])
    Kbb = lambda x, y: mp.matrix(s3.fKij(x, y, xh))[0,0]
    dK = u[0]*mp.diff(lambda x: Kbb(x, ts), tb) + u[1]*mp.diff(lambda y: Kbb(tb, y), ts)
    h = dK/Kbb(tb, ts)
    return float(mp.sqrt(mp.re(ev[i]))), float(0.375*h**2)
print("  N      V(AdS)    m(AdS)[GeV]  r(AdS)  | D_up     V(Mink)    m(Mink)[GeV]  r(Mink) | m ratio  c_m ratio  M_min ratio (at fixed V)")
for gs, N in [(0.3, 4.85), (0.3, 4.5), (0.3, 4.2)]:
    ra = solve(gs, N, 0); ma, rA = lightmode_h(ra); Va = float(s3.gf*(ra[0]**1.5-ra[1]**1.5)); Vmin_ads = ra[5]
    Vol = s3.gf*(ra[0]**1.5-ra[1]**1.5) + ra[2][3]/2
    f = lambda D: solve(gs, N, D)[5]
    # Vmin(D) is linear in D at leading order: V_up at the minimum ~ D/Vol^(4/3); secant solve for Vmin = 0
    D0 = -Vmin_ads*Vol**(mp.mpf(4)/3); sc = abs(Vmin_ads)
    D = mp.findroot(lambda d: f(d)/sc, (D0*0.9, D0*1.1), solver='secant', tol=1e-20, maxsteps=40)
    rd = solve(gs, N, D); assert rd[4], "uplifted vacuum not a minimum"
    print('   check: V_min(uplifted)/|V_min(AdS)| = %.1e ; Hessian positive definite: %s' % (float(rd[5]/abs(Vmin_ads)), rd[4]))
    md, rD = lightmode_h(rd); Vd = float(s3.gf*(rd[0]**1.5-rd[1]**1.5))
    M = 2.435e18; cA = ma/M*Va**1.5; cD = md/M*Vd**1.5
    print("%.2f  %.2e  %.3e  %.3f | %.2e  %.2e  %.3e  %.3f | %.3f   %.3f    %.3f" % (N, Va, ma*0+ma, rA*1.0, float(D), Vd, md, rD, md/ma, cD/cA, (cD/cA)**0.75*(rD/rA)**0.25))
