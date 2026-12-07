"""Initial urethane motif tracking, not product identification or clinical assessment."""
import numpy as np
from pu import graph_metrics
from core import analyze

def motifs(data,cutoff=.3):
    analyze(data,cutoff); s=data['symbols']; b=np.asarray(data['bond_orders'])[0]; result=[]
    for i,x in enumerate(s):
        if x!='C': continue
        ox=[j for j,y in enumerate(s) if y=='O' and b[i,j]>1.5]
        os=[j for j,y in enumerate(s) if y=='O' and cutoff<b[i,j]<=1.5 and any(z=='C' and k!=i and b[j,k]>cutoff for k,z in enumerate(s))]
        ns=[j for j,y in enumerate(s) if y=='N' and cutoff<b[i,j]<=1.5]
        if len(ox)==len(os)==len(ns)==1: result.append(dict(carbon=i,carbonyl_O=ox[0],alkoxy_O=os[0],nitrogen=ns[0]))
    return result

def track(data,cutoff=.3,confirm=2):
    if cutoff<float(data.get('storage_floor',0)): raise ValueError('阈值低于原始输出下限')
    rows,events=graph_metrics(data,cutoff,confirm); ms=motifs(data,cutoff); b=np.asarray(data['bond_orders']); out=[]
    labels={tuple(sorted((m['carbon'],m[k]))):k for m in ms for k in ('carbonyl_O','alkoxy_O','nitrogen')}
    for e in events: e['urethane_role']=labels.get(tuple(sorted((e['atom_i'],e['atom_j']))),'其他')
    for t,frame in zip(data['times_ps'],b):
        intact=sum(all(frame[m['carbon'],m[k]]>cutoff for k in ('carbonyl_O','alkoxy_O','nitrogen')) for m in ms)
        out.append(dict(time_ps=t,initial_motifs=len(ms),connected_motifs=intact,connected_fraction=intact/len(ms) if ms else None))
    return out,events,ms
