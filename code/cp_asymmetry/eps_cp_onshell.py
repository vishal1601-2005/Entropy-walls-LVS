"""
CP asymmetry of X -> dbar S  vs  X -> d Sbar when the scalar S (squark) is LIGHTER than X
(on-shell regime, m_S < M_X).  Same Lagrangian as eps_cp_heavy_scalar.py:
      L = -S^* (y X + z Y) d  - lam S d_b d_c + h.c.
Tree:       X -> dbar S                     a0 = (x_p y_d)                coupling y
Cut state:  (d Sbar)  from X via h.c.        T(X->n) = (y^dag_p x^dag_d)   coupling y^*
Rescatter:  d Sbar -> dbar S through Y       T = M_Y (x_q y_k)[1/(s-M_Y^2) + 1/(t'-M_Y^2)],  coupling z^2
(Y is exchanged, not on shell, so M_Y may exceed M_X.)   Baryon number then arises from S -> dbar dbar (lam).
Result:  eps = |z|^2 sin(theta) * E(rho, m),   rho = M_Y/M_X,  m = m_S/M_X,   theta = 2 arg(z y^*).
For m = 0 this is the leptogenesis toy of check_leptogenesis_normalisation.py:
      8 pi E(rho,0) = f_V(x) + g_S(x)/2 ,  x = rho^2 .
"""
import numpy as np
from eps_cp_heavy_scalar import blocks, uc, dc


def E_on(rho, m, nth=24, nph=12):
    MX, MY = 1.0, rho
    Ed = (1 - m ** 2) / 2.0
    ES = (1 + m ** 2) / 2.0
    p = np.array([1.0, 0, 0, 0])
    kd = np.array([Ed, 0, 0, Ed])
    kS = np.array([ES, 0, 0, -Ed])
    xt, wt = np.polynomial.legendre.leggauss(nth)
    phis = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    spp = [blocks(p, a) for a in (0, 1)]
    spk = [blocks(kd, a) for a in (0, 1)]
    Dsum = 0.0
    for sX in (0, 1):
        for sk in (0, 1):
            Dsum += abs(uc(spp[sX]['x'], spk[sk]['y'])) ** 2
    s = 1.0
    N = 0j
    for it in range(nth):
        ct = xt[it]
        st = np.sqrt(1 - ct ** 2)
        for ph in phis:
            n = np.array([st * np.cos(ph), st * np.sin(ph), ct])
            qd = np.concatenate([[Ed], Ed * n])
            dq = qd - kS
            tp = dq[0] ** 2 - dq[1:] @ dq[1:]
            prop = 1.0 / (s - MY ** 2) + 1.0 / (tp - MY ** 2)
            spq = [blocks(qd, a) for a in (0, 1)]
            acc = 0j
            for sX in (0, 1):
                for sk in (0, 1):
                    a0 = uc(spp[sX]['x'], spk[sk]['y'])
                    loop = 0j
                    for sq in (0, 1):
                        t1 = dc(spp[sX]['yd'], spq[sq]['xd'])
                        t2 = MY * uc(spq[sq]['x'], spk[sk]['y']) * prop
                        loop += t1 * t2
                    acc += np.conj(a0) * loop
            N += wt[it] * 0.5 / nph * acc
    cutfac = Ed / (4 * np.pi * MX)          # |q| / (4 pi sqrt(s))
    return (N * cutfac / Dsum).real


if __name__ == "__main__":
    from check_leptogenesis_normalisation import gS, gV
    print("test m=0 against leptogenesis functions:  8 pi E  vs  fV + gS/2")
    for rho in (0.5, 0.8, 1.5, 3.0):
        x = rho ** 2
        print(f"  rho={rho:3.1f}  8piE={8*np.pi*E_on(rho,0.0):+.5f}   fV+gS/2={gV(x)+gS(x)/2:+.5f}")
    print("\n max over rho of |8 pi E(rho,m)|   (1 <-> unsuppressed |z|^2/8pi)")
    print(" clean regime only: rho > m (S cannot decay to Y, so Br_V(S)=1 and no on-shell t-channel pole),")
    print(" and 0.8 < rho < 1.25 excluded (s-channel pole = resonant self-energy topology)")
    for m in (0.0, 0.3, 0.5, 0.7, 0.85, 0.95):
        grid = np.concatenate([np.linspace(0.05, 0.8, 31), np.linspace(1.25, 6, 40)])
        rhos = grid[grid > m + 0.02]
        vals = np.array([8 * np.pi * E_on(r, m, nth=16, nph=8) for r in rhos])
        i = np.abs(vals).argmax()
        print(f"  m_S/M_X={m:4.2f}:  max |8piE| = {abs(vals[i]):.3f}  at rho = {rhos[i]:.2f}   (n={len(rhos)})")
