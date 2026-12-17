"""Explicit Swiss-cheese vacua at the volumes of the sequestered-LVS window (V ~ 1.5e7 ... 1.5e8)
(replaces log-log interpolation between the ten tabulated vacua). Writes seq_vacua.json."""
import json
from swiss4 import *
rows=[]
for gs,N in [(0.3,4.85),(0.3,4.5),(0.3,4.2)]:
    P,t,v,fv,tmin=reduced(gs,N); r=refine(P,t,v)
    assert r[4], "not positive definite"
    sp=spectrum(r[:4]); sp.update(gs=gs,N=N,Vmin=r[5]); rows.append(sp)
    print("gs=%.2f N=%.2f V=%.3e ts=%.2f m_light=%.3e m_heavy=%.3e m_rho=%.3e m32=%.3e"%(gs,N,sp['V'],sp['ts'],sp['m_light'],sp['m_heavy'],sp['m_rho'],sp['m32']),flush=True)
json.dump(rows,open('seq_vacua.json','w'))
