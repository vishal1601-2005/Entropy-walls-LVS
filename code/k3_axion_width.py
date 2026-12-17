"""Gamma(phi -> a a) to the massless axions for the light eigenstates of the explicit K3-fibred vacua.
L_axion = K_ab(tau) d theta_a d theta_b (a,b in {1,2}; theta_3 is heavy).  Gamma = m^3/(128 pi M^2) Tr h^2,
h_ab = N^T (2 dK_ab/d phihat) N, phihat the canonical light mode, N^T (2 K0_ab) N = 1."""
import sympy as sp, mpmath as mp, numpy as np
import k3explicit as K
mp.mp.dps = 40
x = K.x; Kx = K.Kij                      # 3x3 Kahler metric in (t1,t2,t3)
dKx = [Kx.diff(v) for v in x]
fKx = sp.lambdify(x + K.pars, Kx, 'mpmath'); fdK = [sp.lambdify(x + K.pars, d, 'mpmath') for d in dKx]
fJ = sp.lambdify((K.t1, K.Vv, K.t3) + K.pars, K.J, 'mpmath')
def run(name):
    S = K.SETS[name]; P = tuple(mp.mpf(S[k]) for k in ('al','ga','xi','gs','W0','a3','A3','A','B','C'))
    t10 = (4*P[7]*S['V0']/P[8])**(mp.mpf(2)/3)
    def F(l1,lV,l3,d):
        a,b,c = mp.e**l1, mp.e**lV, mp.e**l3
        sc = mp.mpf(1)/(abs(K.fV(a,b,c,0,*P))+mp.mpf(10)**-300)
        return [K.grads[0](a,b,c,d,*P)*a*sc, K.grads[1](a,b,c,d,*P)*b*sc, K.grads[2](a,b,c,d,*P)*c*sc, K.fV(a,b,c,d,*P)*sc]
    a,b,c = t10, mp.mpf(S['V0']), mp.mpf(S['t30']); d0 = -(K.fV(a,b,c,0,*P))*b**(mp.mpf(4)/3)
    sol = mp.findroot(F,(mp.log(a),mp.log(b),mp.log(c),d0),tol=1e-30,maxsteps=100)
    a,b,c,d = mp.e**sol[0],mp.e**sol[1],mp.e**sol[2],sol[3]
    H = mp.matrix([[K.hess[i][j](a,b,c,d,*P) for j in range(3)] for i in range(3)])
    Gy = 2*mp.matrix(K.fK(a,b,c,*P)); ev, vec = mp.eig(Gy**-1*H)
    order = sorted(range(3), key=lambda i: mp.re(ev[i]))
    t2 = (b/P[0] + P[1]*c**mp.mpf(1.5))/mp.sqrt(a)
    J = mp.matrix(fJ(a,b,c,*P)) if False else None
    Jx = K.sp.Matrix(K.J).subs({K.t1:a,K.Vv:b,K.t3:c,K.al:P[0],K.ga:P[1]}); Jx = mp.matrix([[mp.mpf(str(sp.N(Jx[i,j],40))) for j in range(3)] for i in range(3)])
    args = (a, t2, c) + P
    K0 = mp.matrix(fKx(*args)); Gx = 2*K0
    out = {}
    for lab, idx in (('fibre', order[0]), ('volume', order[1])):
        uy = mp.matrix([mp.re(vec[i, idx]) for i in range(3)]); ux = Jx*uy
        ux = ux/mp.sqrt((ux.T*Gx*ux)[0])            # canonical normalisation
        dK = sum((ux[i]*mp.matrix(fdK[i](*args)) for i in range(3)), mp.zeros(3, 3))
        Kab = K0[:2,:2]; dKab = dK[:2,:2]
        L = mp.cholesky(2*Kab); N = L.T**-1     # N^T (2 K0) N = 1
        h = N.T*(2*dKab)*N
        trh2 = sum(h[i,j]**2 for i in range(2) for j in range(2))
        out[lab] = float(trh2/ (128*mp.pi) * 48*mp.pi)    # Gamma / [m^3/(48 pi M^2)]
    return name, float(a), float(b), out
for n in ('LV','SV1','SV2'):
    try: print(run(n))
    except Exception as e: print(n, 'fail', repr(e))
