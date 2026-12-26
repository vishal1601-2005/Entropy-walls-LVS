"""
CP asymmetry of a heavy Majorana fermion X decaying through HEAVY scalars (m_S >> M_X)
into three (anti)quarks, with the absorptive part supplied by an on-shell lighter
Majorana fermion Y.  Contact (EFT) limit of the standard bino/gluino-type mechanism.

Toy model (all fields left-handed Weyl; d = antiquark-type chiral superfield component,
S = its scalar partner, baryon number B(d)=B(S)=-1/3):
    L = -S^* (y X d + z Y d)  -  lam S d_b d_c  + h.c.
Integrating out S gives, with J=(yX+zY)d_a and K=lam d_b d_c:
    L_eff = (1/m_S^2) (J + K^dag)(J^dag + K)

  tree      : X -> dbar_a dbar_b dbar_c         amplitude  c0 = y lam / m_S^2
  cut state : X -> Y d_a dbar_a                 via  z y^*/m_S^2 (X d)(Y^dag d^dag)   [term 1, no CPV]
                                                 and  z^* ... : (z y^*)(Y d)(X^dag d^dag) [term 2, needs M_X M_Y]
  rescatter : Y d_a -> dbar_b dbar_c            via  z lam / m_S^2 (Y d_a)(d_b d_c)

Only term 2 carries the rephasing-invariant phase  theta = 2 arg(z y^*)  (masses real).
Result:   eps_V = - |z|^2 sin(theta) (M_X^2/m_S^2) * F(M_Y/M_X)
with F computed here from the unitarity (Cutkosky) formula
    eps_V = -|c1/c0| sin(theta) * Int dPhi3 Sum a0 Int dPhi2 [ T(n->f) T(X->n) ] / Int dPhi3 Sum a0^2.
Only |eps| matters for the ceiling (overall sign conventions drop out).
"""
import numpy as np
from numpy.linalg import eigh

# ---------------- Dirac algebra (chiral basis, Peskin conventions) ----------------
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
sig = [s1, s2, s3]
Z2 = np.zeros((2, 2), complex)
g0 = np.block([[Z2, s0], [s0, Z2]])
gi = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
gam = [g0] + gi
Cmat = 1j * gam[2] @ gam[0]


def psig(p):      # p.sigma = E - p.sigma_vec
    return p[0] * s0 - sum(p[i + 1] * sig[i] for i in range(3))


def psigbar(p):   # p.sigmabar = E + p.sigma_vec
    return p[0] * s0 + sum(p[i + 1] * sig[i] for i in range(3))


def sqrtm_h(M):
    w, v = eigh(M)
    w = np.clip(w, 0, None)
    return (v * np.sqrt(w)) @ v.conj().T


def u_sp(p, s):
    xi = np.array([1, 0], complex) if s == 0 else np.array([0, 1], complex)
    return np.concatenate([sqrtm_h(psig(p)) @ xi, sqrtm_h(psigbar(p)) @ xi])


def v_sp(p, s):   # Majorana: v = C ubar^T  (same physical spin state)
    u = u_sp(p, s)
    return Cmat @ (g0.T @ u.conj())


# two-component blocks (Dreiner-Haber-Martin):  u=(x_a ; y^dag^{ad}),  v=(y_a ; x^dag^{ad})
def blocks(p, s):
    u = u_sp(p, s)
    v = v_sp(p, s)
    return dict(x=u[:2], yd=u[2:], y=v[:2], xd=v[2:])


def uc(a, b):   # a^alpha b_alpha, both with lowered components
    return a[1] * b[0] - a[0] * b[1]


def dc(a, b):   # a^dag_{ad} b^dag^{ad}, both with RAISED components
    return -a[1] * b[0] + a[0] * b[1]


# ---------------- kinematics ----------------
def boost(q, P):
    M = np.sqrt(P[0] ** 2 - P[1:] @ P[1:])
    g = P[0] / M
    b = P[1:] / P[0]
    b2 = b @ b
    if b2 < 1e-30:
        return q.copy()
    bq = b @ q[1:]
    q0 = g * (q[0] + bq)
    qv = q[1:] + ((g - 1) * bq / b2 + g * q[0]) * b
    return np.concatenate([[q0], qv])


def dalitz_momenta(MX, s23, s12):
    s13 = MX ** 2 - s23 - s12
    E1 = (MX ** 2 - s23) / (2 * MX)
    E2 = (MX ** 2 - s13) / (2 * MX)
    E3 = (MX ** 2 - s12) / (2 * MX)
    c12 = 1 - s12 / (2 * E1 * E2)
    c12 = np.clip(c12, -1, 1)
    sn = np.sqrt(1 - c12 ** 2)
    k1 = np.array([E1, 0, 0, E1])
    k2 = np.array([E2, E2 * sn, 0, E2 * c12])
    p = np.array([MX, 0, 0, 0.0])
    k3 = p - k1 - k2
    return p, k1, k2, k3


# ---------------- self-tests of the spinor machinery ----------------
def run_tests():
    rng = np.random.default_rng(1)
    # (1) hermiticity: (a^alpha b_alpha)^* = a^dag_{ad} b^dag^{ad}
    a = rng.normal(size=2) + 1j * rng.normal(size=2)
    b = rng.normal(size=2) + 1j * rng.normal(size=2)
    up = lambda w: np.array([np.conj(w[1]), -np.conj(w[0])])   # psi^dag^{ad} from psi_alpha
    # c-number components: conj of a bilinear = -(dotted bilinear) because of Grassmann order reversal;
    # this only fixes the overall SIGN of eps (irrelevant for the ceiling |eps|)
    assert abs(np.conj(uc(a, b)) + dc(up(a), up(b))) < 1e-12
    # (2) Majorana relation x^dag^{ad} = +-eps (x_beta)^*, Dirac eq, spin sums
    m = 1.7
    p = np.array([np.sqrt(m ** 2 + 0.3 + 0.2 + 0.5), np.sqrt(0.3), np.sqrt(0.2), np.sqrt(0.5)])
    Sxy = np.zeros((2, 2), complex)
    Sxx = np.zeros((2, 2), complex)
    for s in (0, 1):
        B = blocks(p, s)
        pslash = p[0] * gam[0] - sum(p[i + 1] * gam[i + 1] for i in range(3))
        assert np.linalg.norm((pslash + m * np.eye(4)) @ v_sp(p, s)) < 1e-10
        assert np.linalg.norm((pslash - m * np.eye(4)) @ u_sp(p, s)) < 1e-10
        ratio = B['xd'] / up(B['x'])
        assert np.allclose(ratio, ratio[0], atol=1e-9) and abs(abs(ratio[0]) - 1) < 1e-9
        yup = np.array([B['y'][1], -B['y'][0]])                  # y^beta
        Sxy += np.outer(B['x'], yup)
        Sxx += np.outer(B['x'], np.conj(B['x']))
    assert np.allclose(Sxx, psig(p), atol=1e-10)                # sum x x^dag = p.sigma
    assert np.allclose(np.abs(Sxy), m * np.eye(2), atol=1e-10)  # sum x y = +-m delta
    # (3) tree-level spin sum  = (MX^2 - s23) s23
    MX = 1.0
    pp, k1, k2, k3 = dalitz_momenta(MX, 0.37, 0.21)
    tot = 0
    for sX in (0, 1):
        for s1 in (0, 1):
            for s2 in (0, 1):
                for s3 in (0, 1):
                    A = uc(blocks(pp, sX)['x'] if False else u_sp(pp, sX)[:2], v_sp(k1, s1)[:2]) * \
                        uc(v_sp(k2, s2)[:2], v_sp(k3, s3)[:2])
                    tot += abs(A) ** 2
    assert abs(tot - (MX ** 2 - 0.37) * 0.37) < 1e-9, tot
    print("all spinor self-tests passed")


# ---------------- main loop function ----------------
def F_of_ratio(rY, nD=14, nth=10, nph=10, verbose=False):
    """returns (N/D) with M_X=1, M_Y=rY:  eps = -|z|^2 sin(theta) (M_X^2/m_S^2) * (N/D)"""
    MX, MY = 1.0, rY
    xg, wg = np.polynomial.legendre.leggauss(nD)
    xt, wt = np.polynomial.legendre.leggauss(nth)
    phis = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    Nsum = 0j
    Dsum = 0.0
    for i in range(nD):
        s23 = 0.5 * (xg[i] + 1)
        w23 = 0.5 * wg[i]
        smax = MX ** 2 - s23
        for j in range(nD):
            s12 = smax * 0.5 * (xg[j] + 1)
            w12 = smax * 0.5 * wg[j]
            wdal = w23 * w12
            pp, k1, k2, k3 = dalitz_momenta(MX, s23, s12)
            Dsum += wdal * (MX ** 2 - s23) * s23
            s = s23
            if s <= MY ** 2:
                continue
            P = k2 + k3
            sq = np.sqrt(s)
            Ed = (s - MY ** 2) / (2 * sq)
            EY = (s + MY ** 2) / (2 * sq)
            cutfac = (s - MY ** 2) / (8 * np.pi * s)       # Int dPhi2 = cutfac * <angular avg>
            # spinors that do not depend on the cut angles
            sp_p = [blocks(pp, sX) for sX in (0, 1)]
            sp_k1 = [blocks(k1, a) for a in (0, 1)]
            sp_k2 = [blocks(k2, a) for a in (0, 1)]
            sp_k3 = [blocks(k3, a) for a in (0, 1)]
            # a0 for each (sX,s1,s2,s3)
            a0 = np.zeros((2, 2, 2, 2), complex)
            for sX in (0, 1):
                for s1_ in (0, 1):
                    for s2_ in (0, 1):
                        for s3_ in (0, 1):
                            a0[sX, s1_, s2_, s3_] = uc(sp_p[sX]['x'], sp_k1[s1_]['y']) * \
                                                    uc(sp_k2[s2_]['y'], sp_k3[s3_]['y'])
            ang = 0j
            for it in range(nth):
                ct = xt[it]
                st = np.sqrt(1 - ct ** 2)
                for ph in phis:
                    n = np.array([st * np.cos(ph), st * np.sin(ph), ct])
                    qd = boost(np.concatenate([[Ed], Ed * n]), P)
                    qY = boost(np.concatenate([[EY], -Ed * n]), P)
                    sp_d = [blocks(qd, a) for a in (0, 1)]
                    sp_Y = [blocks(qY, a) for a in (0, 1)]
                    # loop[sX,s1,s2,s3] = sum_{sY,sd} T(n->f) T(X->n)_2
                    loop = np.zeros((2, 2, 2, 2), complex)
                    for sY in (0, 1):
                        for sd in (0, 1):
                            xY = sp_Y[sY]['x']
                            yY = sp_Y[sY]['y']
                            xd_in = sp_d[sd]['x']
                            xd_out = sp_d[sd]['xd']
                            r1 = uc(xY, xd_in)                         # (Y d) incoming
                            for sX in (0, 1):
                                dX = dc(sp_p[sX]['yd'], xd_out)         # (X^dag d^dag)
                                for s1_ in (0, 1):
                                    t1 = uc(yY, sp_k1[s1_]['y']) * dX   # (Y d_a)(X^dag d^dag), d_a -> dbar(k1)
                                    for s2_ in (0, 1):
                                        for s3_ in (0, 1):
                                            t2 = r1 * uc(sp_k2[s2_]['y'], sp_k3[s3_]['y'])
                                            loop[sX, s1_, s2_, s3_] += t1 * t2
                    ang += wt[it] * 0.5 * (1.0 / nph) * np.sum(np.conj(a0) * loop)
            Nsum += wdal * cutfac * ang
    return Nsum / Dsum


if __name__ == "__main__":
    run_tests()
    import sys
    for r in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]:
        val = F_of_ratio(r, nD=12, nth=8, nph=8)
        print(f"M_Y/M_X={r:4.2f}   N/D = {val.real:+.5e}   (imag {val.imag:+.1e})", flush=True)
