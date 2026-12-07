"""Initial ether connectivity tracking, with explicit polymer-origin atom selection."""
import numpy as np
from core import analyze

def ether_pairs(data,cutoff=.3):
    analyze(data,cutoff); s=data['symbols']; b=np.asarray(data['bond_orders'])[0]; out=[]
    for o,e in enumerate(s):
        if e!='O': continue
        ns=np.flatnonzero(b[o]>cutoff)
        if len(ns)!=2 or any(s[i]!='C' or b[o,i]>1.5 for i in ns): continue
        if any(any(s[j]=='O' and b[i,j]>1.5 for j in range(len(s))) for i in ns): continue
        out.append((int(ns[0]),o,int(ns[1])))
    return out

def track_ethers(data,cutoff=.3):
    if cutoff<float(data.get('storage_floor',0)): raise ValueError('阈值低于存储下限')
    groups=ether_pairs(data,cutoff); b=np.asarray(data['bond_orders']); rows=[]
    for t,f in zip(data['times_ps'],b):
        k=sum(f[a,o]>cutoff and f[o,c]>cutoff for a,o,c in groups)
        rows.append(dict(time_ps=float(t),initial_ether_sites=len(groups),connected_ether_sites=int(k),fraction=k/len(groups) if groups else None))
    return rows,groups
