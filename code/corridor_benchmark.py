"""Near-threshold correction to the visible-pair bound.  Gamma_X/Gamma_aa = 12 kappa^2 x^2 f(x) with x = M_X/m and the phase-space factor
f = (1-4x^2)^(3/2) for a scalar-like coupling (CP-even component of d_phi M) or (1-4x^2)^(1/2) for a pseudoscalar-like one; the channel is closed for x >= 1/2.
Its maximum over x is R_max = 12 kappa^2 max_x[x^2 f] = 0.558 kappa^2 (scalar, x=0.316) or 1.155 kappa^2 (pseudoscalar, x=0.408).
Hence a pair with the natural sensitivity kappa = sqrt(6) can supply the asymmetry only if eps_CP >= R_min(eps_CP=1)/R_max."""
import json, numpy as np
D = json.load(open('dr_baryo.json'))['hh']; k2 = 6.0
xs = np.linspace(0.01, 0.499, 20000)
Rs = 12*k2*xs**2*(1-4*xs**2)**1.5; Rp = 12*k2*xs**2*(1-4*xs**2)**0.5
print("R_max(kappa^2=6): scalar-like %.2f at x=%.3f ; pseudoscalar-like %.2f at x=%.3f" % (Rs.max(), xs[Rs.argmax()], Rp.max(), xs[Rp.argmax()]))
print("\n  V         m[GeV]    species   R_min(eCP=1)   eCP_min (scalar)  eCP_min (pseudo)   M at R_max (scalar) [GeV]")
for d in D:
    B = d['Bmax']; m = d['m']
    for sp, Nf in (('higgsino', 2.0), ('gluino', 4/3)):
        R1 = d['eps_req']*(1-B)/(Nf*B)
        print("  %.1e  %.2e  %-8s  %.2e      %.2e          %.2e           %.2e" % (d['V'], m, sp, R1, R1/Rs.max(), R1/Rp.max(), 0.316*m))
