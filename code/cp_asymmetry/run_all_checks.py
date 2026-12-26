"""Regression tests: every numerical claim of section 7 / appendix E of the paper.  Runtime ~2-3 minutes."""
import sys
import numpy as np
import eps_cp_heavy_scalar as e
from closed_forms import F_closed, gS, gV, F_MAX

ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")


# 1. spinor machinery (Dirac eq., Majorana relation, spin sums, tree-level spin sum)
e.run_tests()
check("spinor self-tests", True)

# 2. maximum and small-rho limit of the closed form
rr = np.linspace(0.01, 0.99, 9801)
Fv = F_closed(rr)
check("closed form: F_max = 3.15e-3 at rho = 0.265", abs(Fv.max() - 3.15e-3) < 1e-5 and abs(rr[Fv.argmax()] - 0.265) < 0.01,
      f"(F_max={Fv.max():.4e} at rho={rr[Fv.argmax()]:.3f})")
check("closed form: F -> rho/(16 pi) for small rho", abs(F_closed(0.01) / 0.01 * 16 * np.pi - 1) < 0.02)

# 3. closed form vs spinor-level numerical integration
for r in (0.1, 0.3, 0.5):
    num = e.F_of_ratio(r, nD=14, nth=8, nph=8).real
    an = float(F_closed(r))
    check(f"closed form vs numerics, rho={r}", abs(num / an - 1) < 5e-3, f"(ratio {num/an:.5f})")

# 4. normalisation test against textbook leptogenesis functions
from check_leptogenesis_normalisation import ND
for x in (0.5, 2.0, 10.0):
    Ns = ND(x, "s").real * 8 * np.pi
    Nt = ND(x, "t").real * 8 * np.pi
    check(f"leptogenesis vertex function f_V, x={x}", abs(Nt / gV(x) - 1) < 1e-3, f"(ratio {Nt/gV(x):.5f})")
    check(f"leptogenesis self-energy g_S x 1/2 (SU(2) multiplicity), x={x}", abs(Ns / gS(x) - 0.5) < 1e-3, f"(ratio {Ns/gS(x):.5f})")

# 5. on-shell regime at m=0 equals fV + gS/2
from eps_cp_onshell import E_on
for rho in (0.5, 1.5, 3.0):
    x = rho ** 2
    v = 8 * np.pi * E_on(rho, 0.0)
    check(f"on-shell, m=0, rho={rho}: 8 pi E = fV + gS/2", abs(v / (gV(x) + gS(x) / 2) - 1) < 1e-4, f"({v:+.5f})")

# 6. flavour sum: N = F D, zero mode of D (Schouten identity)
from eps_cp_multiflavour import ND_matrices
N, D = ND_matrices(0.265, nD=10, nth=6, nph=6)
F = e.F_of_ratio(0.265, nD=10, nth=6, nph=6).real
check("flavour sum: N = F D", np.abs(N.real - F * D.real).max() / np.abs(N.real).max() < 2e-3)
check("flavour sum: D has an exact zero mode (Schouten identity)", np.linalg.eigvalsh(D.real).min() > -1e-9 and abs(np.linalg.eigvalsh(D.real)[0]) < 1e-9)
check("time reversal: Im N = 0", np.abs(N.imag).max() / np.abs(N.real).max() < 1e-12)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
sys.exit(0 if ok else 1)
