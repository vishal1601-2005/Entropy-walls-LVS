"""All figures of the paper that depend on the cosmological history, generated from code (no typed-in numbers):
 fig_dilution.png  D(131.7 GeV) vs V for the explicit vacua: full two-bath solution vs D_ss, D_tr   [needs twobath_results.json]
 fig_eff.png       eta_B, eta_L vs T_R: decay-bath closed forms and full-history points             [needs effic_eps.json]
 fig_eps.png       required epsilon vs V in the sequestered-LVS window                              [needs effic_eps.json]
 fig_admap.png     Affleck-Dine plane                                                                [needs ad_scan_Mstar.py]
Run gen_twobath_tables.py, gen_effic_eps.py first."""
import json, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from twobath import *
plt.rcParams.update({'font.size': 10, 'mathtext.fontset': 'cm', 'font.family': 'serif'})
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper', 'figures'); os.makedirs(out, exist_ok=True)
R = json.load(open('twobath_results.json')); E = json.load(open('effic_eps.json'))
vac = [x for x in json.load(open('lvs_explicit.json')) if x['V'] > 2e3] + json.load(open('seq_vacua.json')); vac.sort(key=lambda x: x['V'])
lV = np.log([x['V'] for x in vac]); cm = np.log([x['m_light']*x['V']**1.5/M for x in vac]); c_m = lambda V: float(np.exp(np.interp(np.log(V), lV, cm)))
# ---- fig_dilution
Vg = np.logspace(5.5, 11, 120)
Dss = []; Dtr = []; Tx = []; TRg = []
for V in Vg:
    m = c_m(V)*M*V**-1.5; G = Gamma_of_m(m); Dss.append(D_ss(131.7, G, 0.73)); Dtr.append(D_tr(m, G, 0.73)); Tx.append(T_cross(m, G)); TRg.append(TR_of_Gamma(G))
Dss, Dtr, Tx, TRg = map(np.array, (Dss, Dtr, Tx, TRg)); Dss = np.minimum(Dss, 1.0)   # D<=1 (T_R > T_gen: no dilution)
fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.5))
ax[0].plot(Vg, Dss, 'C3--', lw=1.4, label=r'decay bath only, $\mathcal{D}_{\rm ss}$'); ax[0].plot(Vg, Dtr, 'C2:', lw=1.6, label=r'pre-existing bath, $\mathcal{D}_{\rm tr}$')
ax[0].plot(Vg, Dss+Dtr, 'C0', lw=1.4, label=r'$\mathcal{D}_{\rm ss}+\mathcal{D}_{\rm tr}$')
pts = []
for V in np.logspace(np.log10(5e6), 10, 12):          # full numerical history on a grid in V (c_m(V) from the explicit vacua)
    m = c_m(V)*M*V**-1.5; G = Gamma_of_m(m); h = history(m, G); d = D_at(h, 131.7)
    if d: pts.append((V, d))
ax[0].plot(*zip(*pts), 'ko', ms=4, mfc='none', label='full numerical solution')
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_ylim(1e-30, 3); ax[0].set_xlim(3e6, 1e11); ax[0].set_xlabel(r'$\mathcal{V}$'); ax[0].set_ylabel(r'$\mathcal{D}(131.7\ \mathrm{GeV})$'); ax[0].grid(alpha=.3); ax[0].legend(fontsize=7.5, loc='lower left')
ax[1].plot(Vg, Tx, 'C0', lw=1.5, label=r'$T_{\rm cross}$'); ax[1].plot(Vg, TRg, 'C1', lw=1.5, label=r'$T_R$'); ax[1].axhline(131.7, color='gray', ls='--', lw=1)
ax[1].text(4e5, 160, r'$T_{\rm gen}=131.7$ GeV', fontsize=8, color='gray')
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlim(3e5, 1e11); ax[1].set_ylim(1e-8, 1e8); ax[1].set_xlabel(r'$\mathcal{V}$'); ax[1].set_ylabel('T [GeV]'); ax[1].grid(alpha=.3); ax[1].legend(fontsize=8)
plt.tight_layout(pad=0.4); plt.savefig(os.path.join(out, 'fig_dilution.png'), dpi=220); plt.close()
# ---- fig_eff
TRs = np.logspace(np.log10(3e-3), np.log10(30), 200)
Tg = np.array([1e-4, 0.05, 0.2, 0.5, 1, 3, 10, 100, 170]); gg = np.array([10.75, 10.75, 50, 65, 75, 80, 86, 96, 106.75])
def fw(TR):
    kap = lambda T: (np.pi**2*g(T)/36)/np.sqrt(np.pi**2*g(TR)/90); HE = lambda T: kap(T)*T**4/(TR**2*M)
    from scipy.optimize import brentq
    try: Tfo = brentq(lambda T: np.log(lam_sph(T)/HE(T)), 100, 158.9)
    except Exception: return np.nan
    return (2/3)*(2*g(TR)/(5*g(Tfo)))*(TR/Tfo)**4
f_ = np.array([fw(T) for T in TRs]); etaL = EQ*f_; etaB = 1-51/79*f_
fig, ax = plt.subplots(figsize=(5.6, 3.9))
ax.plot(TRs, etaB, 'C0', lw=1.8, label=r'$B$-violating decays ($\eta_B$), decay bath'); ax.plot(TRs, etaL, 'C1', lw=1.8, label=r'$L$-violating decays ($|\eta_L|$), decay bath')
e = E['eff']; TRp = [x['TR'] for x in e]
ax.plot(TRp, [x['etaL'] for x in e], 's', color='C1', ms=6, mfc='none', label='full history, $c_\\Gamma=1$')
ax.plot([x['TR'] for x in e if x['TR'] >= 100], [x['etaB'] for x in e if x['TR'] >= 100], 'o', color='C0', ms=6, mfc='none')
ax.axhline(EQ, color='gray', ls='--', lw=0.9); ax.text(4e-3, 0.45, r'$28/79$', color='gray', fontsize=9)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(1e-23, 5); ax.set_xlim(2.5e-3, 500); ax.set_xlabel(r'$T_R$ [GeV]'); ax.set_ylabel('conversion efficiency'); ax.grid(alpha=0.3); ax.legend(fontsize=7.5, loc='lower right', frameon=True)
plt.tight_layout(pad=0.4); plt.savefig(os.path.join(out, 'fig_eff.png'), dpi=220); plt.close()
# ---- fig_eps
ep = E['eps']; V_ = np.array([x['V'] for x in ep]); e75 = np.array([x['eps75'] for x in ep]); eB = np.array([x['etaB'] for x in ep])
fig, ax = plt.subplots(figsize=(5.4, 3.6))
ax.axvspan(1.5e7, 1.5e8, color='C1', alpha=0.18, label=r'$m_{\rm soft}=M_{\rm Pl}/\mathcal{V}^2$: 10 TeV to 0.1 TeV')
ax.fill_between(V_, e75*0.75/0.9, e75*0.75/0.7, color='C0', alpha=0.3)
ax.plot(V_, e75, 'C0', lw=1.8, label=r'required $\epsilon$ ($\kappa_Y=0.75$; band $0.7$--$0.9$)')
ax.plot([x['V'] for x in ep], [x['eps'] for x in ep], 'k.', ms=4, label=r'numerical $\kappa_Y$ from the history')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(6e6, 3e8); ax.set_ylim(5e-5, 1.5e-3); ax.set_xlabel(r'$\mathcal{V}$'); ax.set_ylabel(r'$\epsilon$'); ax.grid(alpha=0.3, which='both'); ax.legend(fontsize=7.5, loc='upper left')
plt.tight_layout(pad=0.4); plt.savefig(os.path.join(out, 'fig_eps.png'), dpi=220); plt.close()
# ---- fig_admap (unchanged physics)
from ad_scan_Mstar import YB, zc, zs
Vv = np.logspace(2.7, 6.3, 300); need = lambda e, g_: (Yobs/np.array([YB(v, 1.0, e, g_) for v in Vv]))**(2/3)
fig, ax = plt.subplots(figsize=(5.6, 4.0))
ax.fill_between(Vv, need(1.2, 'swiss'), need(0.16, 'swiss'), color='C0', alpha=0.2)
ax.plot(Vv, need(0.51, 'swiss'), 'C0', lw=1.6, label=r'$Y_B=Y_B^{\rm obs}$, Swiss-cheese ($\epsilon=0.51$)'); ax.plot(Vv, need(0.51, 'k3'), 'C1', lw=1.6, label='K3-fibred')
ax.plot(Vv, [zc(v) for v in Vv], 'C3', lw=1.6, label=r'$|\phi_0|=M_s$'); ax.plot(Vv, [zs(v) for v in Vv], 'k--', lw=1.2, label=r'$M_*=M_s$')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(5e2, 2e6); ax.set_ylim(1e-3, 1.5); ax.set_xlabel(r'$\mathcal{V}$'); ax.set_ylabel(r'$\zeta=M_*/M_{\rm Pl}$'); ax.grid(alpha=0.3); ax.legend(fontsize=7.5, loc='lower left')
plt.tight_layout(pad=0.4); plt.savefig(os.path.join(out, 'fig_admap.png'), dpi=220); plt.close()
print("figures written to", os.path.abspath(out))
