"""Regenerates the four new figures of the paper (fig_F, fig_feas, fig_res, fig_map) into ./figures.  ~2 minutes."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import eps_cp_heavy_scalar as e
from eps_cp_onshell import E_on
from closed_forms import F_closed

os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})
rr = np.linspace(0.005, 0.995, 2000)
Fm = F_closed(rr).max()
rm = rr[F_closed(rr).argmax()]

# --- fig_F: loop function, closed form vs numerics
nr = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
nF = [e.F_of_ratio(r, nD=14, nth=8, nph=8).real for r in nr]
fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.5))
ax[0].plot(rr, F_closed(rr), "k-", label="closed form")
ax[0].plot(nr, nF, "o", mfc="none", color="C3", label="spinor-level numerics")
ax[0].axvline(rm, ls=":", color="C0")
ax[0].set_xlabel(r"$\rho=M_Y/M_X$"); ax[0].set_ylabel(r"$F(\rho)$"); ax[0].legend(fontsize=8)
ax[1].semilogy(rr, F_closed(rr) * 8 * np.pi, "k-")
ax[1].set_xlabel(r"$\rho=M_Y/M_X$"); ax[1].set_ylabel(r"$8\pi F(\rho)$"); ax[1].set_ylim(1e-6, 0.2)
plt.tight_layout(); plt.savefig("figures/fig_F.png", dpi=220); plt.close()

# --- fig_feas: couplings required in the contact regime
w = np.linspace(0.1, 0.8, 300)
req = [(r"$\mathcal{V}=1.2\times10^{7}$", 2.2e-4), (r"$\mathcal{V}=4.5\times10^{7}$", 5.6e-4), (r"$\mathcal{V}=1.7\times10^{8}$", 1.3e-3)]
fig, ax = plt.subplots(figsize=(5.8, 4.3))
for (k, v), c in zip(req, ["C0", "C1", "C3"]):
    ax.loglog(w, v / (w ** 2 * Fm), color=c, label=k)
ax.axvspan(0.23, 0.31, color="0.85")
for val, lab in [(0.116, "bino, $u^c$"), (0.6, "top Yukawa$^2$"), (2.2, "gluino loop"), (4 * np.pi, r"$4\pi$")]:
    ax.axhline(val, ls="--", color="0.4", lw=0.8); ax.text(0.102, val * 1.08, lab, fontsize=8)
ax.set_xlabel(r"$w=M_X/m_{\tilde f}$"); ax.set_ylabel(r"$|z|^2$ needed"); ax.set_ylim(0.03, 60); ax.set_xlim(0.1, 0.8); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/fig_feas.png", dpi=220); plt.close()

# --- fig_res: resonance window
y = np.logspace(-3, 6, 600)
fig, ax = plt.subplots(figsize=(5.8, 4.0))
for p, c in zip([0.25, 0.025, 0.0025], ["C0", "C1", "C2"]):
    ax.loglog(y / 2, p * 2 * y / (1 + y ** 2), color=c, label=r"$R\eta{\rm Br}_V/4=%g$" % p)
ax.axhspan(1.1e-4, 1.3e-3, color="0.85")
ax.set_xlabel(r"$\Delta M/\Gamma_2$"); ax.set_ylabel(r"net $\epsilon$"); ax.set_ylim(1e-6, 0.5); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/fig_res.png", dpi=220); plt.close()

# --- fig_map: both regimes
ms = np.array([0.0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
r125 = np.array([abs(E_on(1.25, m, nth=16, nph=8)) for m in ms])
r2 = np.array([abs(E_on(2.0, m, nth=16, nph=8)) for m in ms])
mm = np.concatenate([[0.01], ms[1:]])
fig, ax = plt.subplots(figsize=(6.6, 4.4))
ax.loglog(mm, np.concatenate([[r125[0]], r125[1:]]), "C3-o", ms=3, label=r"on-shell, $\rho=1.25$ (ceiling off resonance)")
ax.loglog(mm, np.concatenate([[r2[0]], r2[1:]]), "C1-o", ms=3, label=r"on-shell, $\rho=2$")
mc = np.linspace(1.0, 10, 200)
ax.loglog(mc[mc >= 1.5], 3.15e-3 / mc[mc >= 1.5] ** 2, "C0-", label="contact, $3.15\\times10^{-3}/m^2$")
ax.loglog(mc[mc <= 1.5], 3.15e-3 / mc[mc <= 1.5] ** 2, "C0--")
ax.axvspan(0.9, 1.5, color="0.9")
for lo, hi, c in [(2.2e-4 / 0.12, 1.3e-3 / 0.12, "C2"), (2.2e-4 / 2.2, 1.3e-3 / 2.2, "C4")]:
    ax.axhspan(lo, hi, color=c, alpha=0.18)
ax.set_xlim(0.01, 10); ax.set_ylim(1e-5, 0.3)
ax.set_xlabel(r"$m_{\tilde f}/M_X$"); ax.set_ylabel(r"$\epsilon_V^{\max}/|z|^2$"); ax.legend(fontsize=7.5, loc="lower left")
plt.tight_layout(); plt.savefig("figures/fig_map.png", dpi=220); plt.close()
print("figures written to ./figures")
