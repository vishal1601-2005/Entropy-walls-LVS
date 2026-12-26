"""Map of the ceilings: for each class of mechanism, the largest Y_B / Y_obs it can reach as a function of the volume V (Swiss-cheese vacua,
c_Gamma = 1, r_i = 0.025).  Everything is built from numbers already produced by the pipeline (twobath_results.json, effic_eps.json, dr_baryo.json,
tab_fs.tex) and the closed forms quoted in the paper.  Output: paper/figures/fig_ceilings.png and ceilings_map.json."""
import json, re, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Yobs = 8.6e-11; xi = 3.24e-3
T = json.load(open('twobath_results.json')); E = json.load(open('effic_eps.json')); D = json.load(open('dr_baryo.json'))['hh']
V = np.logspace(3.4, 16, 400); lv = np.log10(V)
def interp(x, xs, ys, log=True):                       # log-log interpolation, linear extrapolation in logs
    xs = np.log10(xs); ys = np.log10(ys); o = np.argsort(xs)
    f = np.interp(np.log10(x), xs[o], ys[o]); return 10**f
# (1) anything made before the modulus oscillates: D_tr Y_init, Y_init <= 1e-2
c1 = 18.1*V**-1.5*1e-2/Yobs   # prefactor matching the full two-bath solution (robustness.py)
# (2) made in the thermal bath at the electroweak epoch with (mu/T)_max = 1: xi * (D_ss + D_tr)(131.7 GeV)
#     D_ss = 0.16 (g_R/g_*) (T_R/131.7)^5 (decay bath, Eq. 4), D_tr = 15 V^(-3/2) (plateau, Eq. 6); T_R(V) from the full-history rows
epsV_ = np.array([r['V'] for r in E['eps']]); epsT_ = np.array([r['TR'] for r in E['eps']])
def TR_of_V(v): return np.where(v <= epsV_[-1], interp(v, epsV_, epsT_), epsT_[-1]*(v/epsV_[-1])**(-2.25))
def gR_of_T(t): return interp(t, [0.05, 0.3, 4, 73, 300], [17, 56, 81.5, 94.6, 106])
Dss = 0.16*(gR_of_T(TR_of_V(V))/106.75)*(TR_of_V(V)/131.7)**5; Dss = np.where(TR_of_V(V) < 131.7, Dss, 1.0)
c2 = xi*(Dss + 15*V**-1.5)/Yobs
# (3) axion velocity, blow-up axion, full history (Table 4)
rows = re.findall(r"\$(\d\.\d)\\times10\^\{(\d+)\}\$ & .*? & \$(\d\.\d)\\times10\^\{-(\d+)\}\$ \\\\", open('../paper/tab_fs.tex').read())
fs = [(float(a)*10**int(b), float(c)*10**-int(d)) for a, b, c, d in rows]
fsV = np.array([x[0] for x in fs]); fsY = np.array([x[1] for x in fs])
# (4) decay leptogenesis with eps_L = 1: eta_L(T_R) * kappa_Y * T_R/m
ev = np.array([r['V'] for r in E['eps']]); eTR = np.array([r['TR'] for r in E['eps']]); em = np.array([r['m'] for r in E['eps']]); ek = np.array([r['kY'] for r in E['eps']])
effT = np.array([r['TR'] for r in E['eff']]); effL = np.array([r['etaL'] for r in E['eff']])
etaL = np.array([interp(t, effT, effL) if t < 300 else effL[-1] for t in eTR])
c4V = ev; c4 = etaL*ek*eTR/em/Yobs
# (5) baryon-violating decay: ceiling = eps_max / eps_req(V); eps_req from the full history for V<=3e8, scaling V^(3/4) beyond
epsV = np.array([r['V'] for r in E['eps']]); epsR = np.array([r['eps'] for r in E['eps']])
def eps_req(v): return np.where(v <= epsV[-1], interp(v, epsV, epsR), epsR[-1]*(v/epsV[-1])**0.75)
c5a = 1.0/eps_req(V); c5b = 1e-3/eps_req(V)
# (6) dark-radiation budget points at the three benchmark volumes (Delta N_eff <= 0.3), TeV-scale visible sector
pts = {'higgsino, z0=1, eps_CP=1e-3': [], 'higgsino, z0=1, eps_CP=1': [], 'gaugino, c=10, eps_CP=1e-3': []}
g1 = [2.6e-4, 7.8e-5, 2.3e-5]
for d, g in zip(D, g1):
    B = d['Bmax']; fac = B/(1-B)
    pts['higgsino, z0=1, eps_CP=1e-3'].append((d['V'], 2*1e-3*d['r1']*fac/d['eps_req']))
    pts['higgsino, z0=1, eps_CP=1'].append((d['V'], 2*1.0*d['r1']*fac/d['eps_req']))
    pts['gaugino, c=10, eps_CP=1e-3'].append((d['V'], (4/3)*1e-3*g*fac/d['eps_req']))
# (7) Affleck-Dine: in the effective theory (M_* = M_s) and with M_* = M_Pl (field beyond the string scale)
c7a = 0.4*(V/1e4)**-2.25; c7b = (2.2e6/V)**1.5
out = dict(V=V.tolist(), pre_osc=c1.tolist(), EW_decay_bath=c2.tolist(), blowup_axion=dict(V=fsV.tolist(), ratio=(fsY/Yobs).tolist()),
           lepto=dict(V=c4V.tolist(), ratio=c4.tolist()), Bviol_eps1=c5a.tolist(), Bviol_eps1e3=c5b.tolist(), points=pts, AD_Ms=c7a.tolist(), AD_zeta1=c7b.tolist())
json.dump(out, open('ceilings_map.json', 'w'))
fig, ax = plt.subplots(figsize=(8.6, 5.6))
ax.axvspan(1.5e7, 1.5e8, color='0.88', lw=0); ax.text(2.2e7, 1e1, 'sequestered\nTeV window', fontsize=8, color='0.35')
ax.axvspan(1e14, 1e15, color='0.88', lw=0); ax.text(1.4e14, 1e1, 'TeV gravitino', fontsize=8, color='0.35')
ax.axvline(1.1e9, color='0.5', ls=':', lw=1); ax.text(1.25e9, 3e-4, 'BBN edge', fontsize=8, color='0.35', rotation=90)
ax.axhline(1, color='k', lw=1.3); ax.text(1.2e13, 2.5, 'observed asymmetry', fontsize=8)
ax.loglog(V, c1, color='C0', label='before the oscillation ($Y_{\\rm init}\\leq10^{-2}$)')
ax.loglog(V, c2, color='C1', label='thermal bath at the EW epoch, $(\\mu/T)_{\\max}=1$')
ax.loglog(fsV, fsY/Yobs, color='C2', marker='o', ms=3, label='axion velocity, blow-up axion (full history)')
ax.loglog(c4V, c4, color='C3', marker='s', ms=3, label='decay leptogenesis, $\\epsilon_L=1$')
ax.loglog(V, c5a, color='C4', lw=2, label='baryon-violating decay, $\\epsilon=1$')
ax.loglog(V, c5b, color='C4', lw=1.2, ls='--', label='baryon-violating decay, $\\epsilon=10^{-3}$')
ax.loglog(V, c7a, color='C5', label='Affleck-Dine, $M_*=M_s$ (effective theory)')
ax.loglog(V, c7b, color='C5', ls=':', label='Affleck-Dine, $M_*=M_{\\rm Pl}$ ($\\phi_0\\gg M_s$)')
mk = {'higgsino, z0=1, eps_CP=1e-3': ('v', 'C6'), 'higgsino, z0=1, eps_CP=1': ('^', 'C6'), 'gaugino, c=10, eps_CP=1e-3': ('D', 'C7')}
for k, (m_, c_) in mk.items():
    xs, ys = zip(*pts[k]); ax.loglog(xs, ys, m_, color=c_, ms=6, ls='none', label='dark-radiation budget: ' + k.replace('eps_CP', '$\\epsilon_{\\rm CP}$').replace('z0', '$z_0$'))
ax.set_xlim(2.5e3, 1e16); ax.set_ylim(1e-32, 1e9); ax.set_xlabel('volume $\\mathcal{V}$'); ax.set_ylabel('largest $Y_B/Y_B^{\\rm obs}$')
ax.legend(fontsize=6.4, loc='lower left', ncol=1, framealpha=0.92); ax.grid(alpha=0.25, which='major')
fig.tight_layout(); fig.savefig('../paper/figures/fig_ceilings.png', dpi=220)
# crossing volumes (largest V with ceiling >= 1) for the caption
def vcross(y): 
    i = np.where(y >= 1)[0]; return V[i[-1]] if len(i) else None
print("largest V with ceiling >= 1:  pre-osc %.2e | EW decay bath %.2e | B-viol eps=1 %.2e | eps=1e-3 %.2e | AD(Ms) %.2e | AD(zeta=1) %.2e" % tuple(vcross(y) for y in (c1, c2, c5a, c5b, c7a, c7b)))
i = np.where(c4 >= 1)[0]; print("lepto eps_L=1: largest V with ceiling>=1: %.2e" % c4V[i].max())
for k, v in pts.items(): print(k, ["%.1e" % y for _, y in v])
