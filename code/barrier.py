"""Initial displacement of the volume modulus vs the height of the LVS barrier.
For each explicit Swiss-cheese vacuum: reduced potential V(Vol, tau_s) = alpha/Vol - beta/Vol^2 + delta/Vol^3 (units M_Pl^4),
minimised over tau_s at each Vol; barrier height DeltaV = V_max - V_min along the valley; compare with the energy
rho_i = V(Vol_i)-V_min of a displacement of one Planck mass in the canonical field chi = sqrt(3/2) M ln(tau_b) (Vol ~ tau_b^{3/2}):
Vol_i = Vol_min * exp(+-sqrt(3/2)*sqrt(2/3)... ) -> Delta ln tau_b = sqrt(2/3) Delta/M.
Writes barrier.json.  r_i,max = min(1/6, DeltaV/(3 m^2 M^2))."""
import json, numpy as np
from scipy.optimize import minimize_scalar, brentq
M=2.435e18; gam=1/(9*np.sqrt(2)); zeta3=1.2020569
vac=[x for x in json.load(open('lvs_explicit.json')) if x['V']>2e3]
def xihat(gs, chi=-540): return -zeta3*chi/(2*(2*np.pi)**3*gs**1.5)
out=[]
print("V, m/M, DeltaV_barrier/(m^2 M^2), rho(+Delta=M)/(m^2M^2), rho(-Delta=M)/(m^2M^2), r_i,max")
for x in vac:
    a=x['a']; gs=x['N'] if False else x['gs']; xh=xihat(0.3 if x['V']>0 else 0.3)
    # note: gs stored in 'gs' field (0.3 or 0.4 for the smallest volumes)
    gs=x['gs']; xh=xihat(gs); delta=0.75*xh
    def Vtau(vol, ts):
        al=8*np.sqrt(ts)/(3*gam)*a**2*np.exp(-2*a*ts); be=4*a*ts*np.exp(-a*ts)
        return al/vol-be/vol**2+delta/vol**3
    def Vval(vol):
        r=minimize_scalar(lambda ts: Vtau(vol,ts)*vol**3, bounds=(2.0,40.0), method='bounded', options={'xatol':1e-10})
        return Vtau(vol,r.x)
    v0=x['V']; Vmin=Vval(v0)
    lv=np.log(v0)+np.linspace(-1.5,6.0,4000); vals=np.array([Vval(np.exp(l)) for l in lv])
    # locate local minimum near v0 and the maximum above it
    i0=np.argmin(abs(lv-np.log(v0))); imax=i0+np.argmax(vals[i0:i0+2500]); Vmax=vals[imax]
    # re-evaluate the vacuum minimum precisely on the valley
    r=minimize_scalar(lambda l: Vval(np.exp(l)), bounds=(np.log(v0)-0.3,np.log(v0)+0.3), method='bounded'); Vmin=r.fun; v0=np.exp(r.x)
    dV=Vmax-Vmin; m=x['m_light']/M
    f=np.exp(np.sqrt(2/3)*1.5)   # Vol ratio for a Planckian shift: Vol ~ exp(1.5 d ln tau_b), d ln tau_b = sqrt(2/3)
    rp=(Vval(v0*f)-Vmin); rm=(Vval(v0/f)-Vmin)
    n=m**2
    rimax=min(1/6, dV/(3*n))
    out.append(dict(V=x['V'],barrier=dV/n,rho_plus=rp/n,rho_minus=rm/n,ri_max=rimax,Vmax_over_Vmin=float(Vmax/Vmin) if Vmin!=0 else None,vol_barrier=float(np.exp(lv[imax]))))
    print("%.2e  %.2e  %8.3f  %10.3f  %10.3f   %.4f   (barrier at Vol=%.2e)"%(x['V'],m,dV/n,rp/n,rm/n,rimax,np.exp(lv[imax])))
json.dump(out,open('barrier.json','w'),indent=1)
