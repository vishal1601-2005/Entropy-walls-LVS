"""
Normalisation test of the unitarity-cut machinery (eps_cp_heavy_scalar.py) against the textbook
leptogenesis asymmetries (Covi-Roulet-Vissani 1996; Pilaftsis-Underwood 2004).

Toy:  L = - h_i N_i l phi + h.c.   (N_i Majorana, l Weyl, phi complex scalar, both massless)
   tree      N_1 -> lbar phibar          a0 = (x_p y_l)                    coupling  h_1
   cut state (l phi)                      T(N_1->n) = (y^dag_p x^dag_l)     coupling  h_1^*
   rescatter l phi -> lbar phibar via N_2 (Majorana mass insertion)
             T = M_2 (x_q y_k) [ 1/(s-M_2^2) + 1/(t'-M_2^2) ]              coupling  h_2^2
Expected (unitarity, same normalisation as eps_cp_heavy_scalar.py):
   eps = - Im[(h_1^* h_2)^2]/|h_1|^2 * (N/D),    N/D = (1/8pi) [ g_S(x) + g_V(x) ],  x = M_2^2/M_1^2
   g_S = sqrt(x)/(1-x)    (s-channel = self-energy; fixed by Gamma_2 = |h_2|^2 M_2/8pi, normalisation-robust)
   g_V = sqrt(x)[1-(1+x)ln(1+1/x)]  (t-channel = vertex; textbook value for the SM with SU(2) doublets)
"""
import numpy as np
from eps_cp_heavy_scalar import blocks, uc, dc, boost


def ND(x, channel="both", nth=24, nph=12):
    M1, M2 = 1.0, np.sqrt(x)
    p = np.array([1.0, 0, 0, 0])
    kl = 0.5 * np.array([1, 0, 0, 1.0])
    kphi = 0.5 * np.array([1, 0, 0, -1.0])
    xt, wt = np.polynomial.legendre.leggauss(nth)
    phis = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    spp = [blocks(p, a) for a in (0, 1)]
    spk = [blocks(kl, a) for a in (0, 1)]
    Dsum = 0.0
    Nsum = 0j
    for sX in (0, 1):
        for sk in (0, 1):
            Dsum += abs(uc(spp[sX]['x'], spk[sk]['y'])) ** 2
    s = 1.0
    for it in range(nth):
        ct = xt[it]
        st = np.sqrt(1 - ct ** 2)
        for ph in phis:
            n = np.array([st * np.cos(ph), st * np.sin(ph), ct])
            ql = 0.5 * np.concatenate([[1.0], n])
            qphi = 0.5 * np.concatenate([[1.0], -n])
            tp = (ql - kphi) @ np.diag([1, -1, -1, -1]) @ (ql - kphi)
            prop = 0.0
            if channel in ("both", "s"):
                prop += 1.0 / (s - M2 ** 2)
            if channel in ("both", "t"):
                prop += 1.0 / (tp - M2 ** 2)
            spq = [blocks(ql, a) for a in (0, 1)]
            acc = 0j
            for sX in (0, 1):
                for sk in (0, 1):
                    a0 = uc(spp[sX]['x'], spk[sk]['y'])
                    loop = 0j
                    for sq in (0, 1):
                        t1 = dc(spp[sX]['yd'], spq[sq]['xd'])
                        t2 = M2 * uc(spq[sq]['x'], spk[sk]['y']) * prop
                        loop += t1 * t2
                    acc += np.conj(a0) * loop
            Nsum += wt[it] * 0.5 / nph * acc
    cutfac = 1.0 / (8 * np.pi)
    return (Nsum * cutfac / Dsum)


def gS(x):
    return np.sqrt(x) / (1 - x)


def gV(x):
    return np.sqrt(x) * (1 - (1 + x) * np.log(1 + 1 / x))


if __name__ == "__main__":
    print(" x      N_s/D*8pi   gS(x)     ratio |  N_t/D*8pi   gV(x)     ratio |  N_both*8pi  gS+gV")
    for x in [0.3, 0.5, 2.0, 4.0, 10.0, 50.0, 200.0]:
        Ns = ND(x, "s")
        Nt = ND(x, "t")
        Nb = ND(x, "both")
        print(f"{x:6.1f}  {Ns.real*8*np.pi:+.5f}  {gS(x):+.5f}  {Ns.real*8*np.pi/gS(x):+.4f} |"
              f"  {Nt.real*8*np.pi:+.5f}  {gV(x):+.5f}  {Nt.real*8*np.pi/gV(x):+.4f} |"
              f"  {Nb.real*8*np.pi:+.5f}  {gS(x)+gV(x):+.5f}   (imag {abs(Nb.imag):.0e})")
