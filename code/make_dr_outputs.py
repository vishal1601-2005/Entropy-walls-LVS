"""paper/tab_dr.tex (higgsino-chain bound) and paper/figures/fig_drbaryo.png from dr_baryo.json + darkrad history."""
import json, os, numpy as np, warnings, matplotlib
warnings.filterwarnings("ignore"); matplotlib.use('Agg'); import matplotlib.pyplot as plt
from darkrad import *
plt.rcParams.update({'font.size': 10, 'mathtext.fontset': 'cm', 'font.family': 'serif'})
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper'); D = json.load(open('dr_baryo.json'))
def sci(x, d=1):
    e = int(np.floor(np.log10(x))); m = x/10**e
    if round(m, d) >= 10: m /= 10; e += 1
    return "$%.*f\\times10^{%d}$" % (d, m, e)
ECP = 1e-3            # generous benchmark CP asymmetry (upper end of the 1e-4-1e-3 range); eps_CP = 1 is the absolute maximum
L = []
for r in D['hh']:
    edge = lambda ecp, z: 2*ecp*r['r1']*z**2*r['Bmax']/(1-r['Bmax'])
    z_kw = np.sqrt(r['eps_req']/edge(ECP, 1.0)); z_1 = np.sqrt(r['eps_req']/edge(1.0, 1.0))
    L.append("%s & %s & %.3g & %.3f & %s & %s & %s & %s & %.0f & %.0f \\\\" % (sci(r['V']), sci(r['m']), r['TR'], r['Bmax'], sci(r['eps_req']), sci(edge(ECP, 1.0)), sci(edge(1.0, 1.0)), sci(r['r1']), z_kw, z_1))
open(os.path.join(P, 'tab_dr.tex'), 'w').write("\n".join(L)+"\n\\bottomrule\n"); print(open(os.path.join(P, 'tab_dr.tex')).read())
# ---- figure
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.6))
for V, c in ((1.24e7, 'C0'), (4.52e7, 'C1'), (1.66e8, 'C2'), (1e9, 'C3')):
    Bs = np.array([0.004, 0.01, 0.02, 0.04, 0.08, 0.16, 0.3]); pts = [eps_req(V, B) for B in Bs]
    ax[0].plot([p[1] for p in pts], [p[0] for p in pts], '-o', ms=3, color=c, label=r'$\mathcal{V}=%s$' % (sci(V, 1).strip('$')))
ax[0].axvline(0.17, color='gray', ls='--', lw=1); ax[0].text(0.182, 2.2e-5, r'$\Delta N_{\rm eff}=0.3$', fontsize=8, color='gray', rotation=90)
ax[0].axhline(2*ECP, color='k', ls=':', lw=1.2); ax[0].text(0.011, 2.9e-3, r'$2\epsilon_{\rm CP}^{\max}$ ($\mathrm{Br}=1$)', fontsize=8)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlim(0.01, 5); ax[0].set_ylim(2e-5, 1e-2); ax[0].set_xlabel(r'$\Delta N_{\rm eff}$'); ax[0].set_ylabel(r'required $\epsilon$ per visible decay'); ax[0].grid(alpha=.3, which='both'); ax[0].legend(fontsize=7.5, loc='lower right')
Vs = [r['V'] for r in D['hh']]; er = [r['eps_req'] for r in D['hh']]
ax[1].plot(Vs, er, 'ks-', label=r'required $\epsilon$ at $\Delta N_{\rm eff}=0.3$')
for z, ls in ((1, '-'), (10, '--')):
    ax[1].plot(Vs, [2*ECP*r['r1']*z**2*r['Bmax']/(1-r['Bmax']) for r in D['hh']], 'C0'+ls, marker='o', ms=4, label=r'higgsino chain, $z_0=%d$, $\epsilon_{\rm CP}=10^{-3}$' % z)
ax[1].plot(Vs, [2*1.0*r['r1']*r['Bmax']/(1-r['Bmax']) for r in D['hh']], 'C3-', marker='^', ms=4, label=r'higgsino chain, $z_0=1$, $\epsilon_{\rm CP}=1$')
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xticks([1e7, 3e7, 1e8, 3e8]); ax[1].set_xticklabels([r'$10^7$', r'$3\times10^7$', r'$10^8$', r'$3\times10^8$']); ax[1].minorticks_off(); ax[1].set_xlabel(r'$\mathcal{V}$'); ax[1].set_ylabel(r'$\epsilon$ per visible decay'); ax[1].grid(alpha=.3, which='both'); ax[1].legend(fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.17))
plt.tight_layout(pad=0.4); plt.savefig(os.path.join(P, 'figures', 'fig_drbaryo.png'), dpi=220); print("fig ok")
