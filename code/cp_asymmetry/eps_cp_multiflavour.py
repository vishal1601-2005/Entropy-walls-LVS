"""
Three-flavour generalisation of eps_cp_heavy_scalar.py.

Final state f = dbar_1 dbar_2 dbar_3.  Three tree diagrams (S_a exchange, a=1,2,3, cyclic):
    s0[a] = (x_p y_a)(y_b y_c),   c0[a] = y_a lam_a / m_S^2
Three vertex-type loop diagrams (spectator a, cut state Y d_a dbar_a, rescattering Y d_a -> dbar_b dbar_c):
    L[a]  ,  c1[a] = conj(y_a) z_a^2 lam_a / m_S^4        (Majorana-mass-insertion term)
Unitarity formula with cross terms:
    eps = - sum_{a',a} Im(conj(c0[a']) c1[a]) N[a',a] / sum_{a',a} Re(conj(c0[a']) c0[a] D[a',a])
with  N[a',a] = Int dPhi3 Int dPhi2 sum_spins conj(s0[a']) L[a],  D[a',a] = Int dPhi3 sum_spins conj(s0[a']) s0[a].
In units M_X = 1:   eps = |z|^2 (M_X/m_S)^2 * E ,   single-flavour limit  E -> F(M_Y/M_X).
"""
import numpy as np
from itertools import product
from eps_cp_heavy_scalar import blocks, uc, dc, boost, dalitz_momenta

CYC = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]


def ND_matrices(rY, nD=10, nth=6, nph=6):
    MX, MY = 1.0, rY
    xg, wg = np.polynomial.legendre.leggauss(nD)
    xt, wt = np.polynomial.legendre.leggauss(nth)
    phis = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    N = np.zeros((3, 3), complex)
    D = np.zeros((3, 3), complex)
    spins = list(product((0, 1), repeat=4))        # (sX, s1, s2, s3)
    for i in range(nD):
        s23 = 0.5 * (xg[i] + 1)
        w23 = 0.5 * wg[i]
        smax = MX ** 2 - s23
        for j in range(nD):
            s12 = smax * 0.5 * (xg[j] + 1)
            wdal = w23 * smax * 0.5 * wg[j]
            pp, k1, k2, k3 = dalitz_momenta(MX, s23, s12)
            ks = [k1, k2, k3]
            spk = [[blocks(k, a) for a in (0, 1)] for k in ks]
            spp = [blocks(pp, a) for a in (0, 1)]
            s0 = np.zeros((3, 16), complex)
            for ap, (ia, ib, ic) in enumerate(CYC):
                for n, sp in enumerate(spins):
                    sX, sk = sp[0], sp[1:]
                    s0[ap, n] = uc(spp[sX]['x'], spk[ia][sk[ia]]['y']) * uc(spk[ib][sk[ib]]['y'], spk[ic][sk[ic]]['y'])
            D += wdal * np.conj(s0) @ s0.T
            for a, (ia, ib, ic) in enumerate(CYC):
                P = pp - ks[ia]
                s = P[0] ** 2 - P[1:] @ P[1:]
                if s <= MY ** 2:
                    continue
                sq = np.sqrt(s)
                Ed, EY = (s - MY ** 2) / (2 * sq), (s + MY ** 2) / (2 * sq)
                cutfac = (s - MY ** 2) / (8 * np.pi * s)
                acc = np.zeros(3, complex)
                for it in range(nth):
                    ct = xt[it]
                    st = np.sqrt(1 - ct ** 2)
                    for ph in phis:
                        nvec = np.array([st * np.cos(ph), st * np.sin(ph), ct])
                        qd = boost(np.concatenate([[Ed], Ed * nvec]), P)
                        qY = boost(np.concatenate([[EY], -Ed * nvec]), P)
                        spd = [blocks(qd, t) for t in (0, 1)]
                        spY = [blocks(qY, t) for t in (0, 1)]
                        loop = np.zeros(16, complex)
                        for sY, sd in product((0, 1), repeat=2):
                            r1 = uc(spY[sY]['x'], spd[sd]['x'])
                            for n, sp in enumerate(spins):
                                sX, sk = sp[0], sp[1:]
                                dX = dc(spp[sX]['yd'], spd[sd]['xd'])
                                t1 = uc(spY[sY]['y'], spk[ia][sk[ia]]['y']) * dX
                                t2 = r1 * uc(spk[ib][sk[ib]]['y'], spk[ic][sk[ic]]['y'])
                                loop[n] += t1 * t2
                        acc += wt[it] * 0.5 / nph * (np.conj(s0) @ loop)
                N[:, a] += wdal * cutfac * acc
    return N, D


def eps_coeff(N, D, y, z, lam):
    """E such that eps = |z|^2 r^2 E  (|z| = reference magnitude 1 inside z array)."""
    c0 = y * lam
    c1 = np.conj(y) * z ** 2 * lam
    num = -np.sum(np.imag(np.conj(c0)[:, None] * c1[None, :]) * np.real(N))
    den = np.real(np.sum(np.conj(c0)[:, None] * c0[None, :] * D))
    return num / den


if __name__ == "__main__":
    # Flavour-sum test.  Result: N = F(rho) * D  (a Fierz identity), and D has an exact zero mode (1,1,1)
    # (the Schouten identity).  Note: eps_V is only meaningful where the tree amplitude is not cancelled,
    # because eps_V = Delta Gamma / Gamma_V diverges formally when the tree vanishes; the net baryon number
    # per decay Delta Gamma / Gamma_tot stays finite.  We therefore bound eps_V only over couplings whose
    # tree rate is at least 20% of its generic value.
    import eps_cp_heavy_scalar as e
    rng = np.random.default_rng(3)
    for rY in (0.265, 0.15, 0.4):
        N, D = ND_matrices(rY)
        F = e.F_of_ratio(rY, nD=10, nth=6, nph=6).real
        print(f"\nM_Y/M_X = {rY}:  N/D entrywise: diag {N[0,0].real/D[0,0].real:.5e}, "
              f"offdiag {N[0,1].real/D[0,1].real:.5e},  F = {F:.5e}")
        print("  eigenvalues of D (zero mode = Schouten identity):", np.round(np.linalg.eigvalsh(D.real), 6))
        print("  max |Im N| / max |Re N| :", np.abs(N.imag).max() / np.abs(N.real).max())
        Dr, Nr = D.real, N.real
        M = 200000
        y = np.exp(rng.normal(0, 1, (M, 3)) + 1j * rng.uniform(0, 2 * np.pi, (M, 3)))
        l = np.exp(rng.normal(0, 1, (M, 3)) + 1j * rng.uniform(0, 2 * np.pi, (M, 3)))
        z = np.exp(rng.normal(0, 0.7, (M, 3)) + 1j * rng.uniform(0, 2 * np.pi, (M, 3)))
        c0, c1 = y * l, np.conj(y) * z ** 2 * l
        den = np.einsum('ma,ab,mb->m', np.conj(c0), Dr, c0).real
        ok = den > 0.2 * (np.abs(c0) ** 2).sum(1) / 12
        A = np.imag(np.conj(c0)[:, :, None] * c1[:, None, :])
        E = -(A * Nr[None]).sum((1, 2)) / den
        bound = F * (np.abs(z) ** 2).max(1)
        print(f"  random couplings, tree not cancelled: max |eps| / (F max|z_a|^2) = "
              f"{np.abs(E[ok] / bound[ok]).max():.3f}   (about 2 only with partially cancelled trees; exactly <= 1 when c1 is proportional to c0)")
