"""Independent graph-based trajectory analysis; research use only."""
import numpy as np
from collections import Counter

def analyze(data, cutoff=0.3):
    symbols=list(data['symbols']); n=len(symbols)
    times=np.asarray(data['times_ps'],float); bo=np.asarray(data['bond_orders'],float)
    if n<2 or times.ndim!=1 or not len(times) or bo.shape!=(len(times),n,n): raise ValueError('轨迹维度不匹配')
    if not np.isfinite(bo).all() or not np.isfinite(times).all() or (bo<0).any() or not np.allclose(bo,bo.transpose(0,2,1)) or np.any(np.diff(times)<=0): raise ValueError('键级或时间无效')
    if not 0<cutoff<2: raise ValueError('阈值无效')
    def edges(b): return set(zip(*np.where(np.triu(b>cutoff,1))))
    def components(es):
        adj=[[] for _ in symbols]
        for a,b in es: adj[a].append(b); adj[b].append(a)
        seen=set(); groups=[]
        for i in range(n):
            if i in seen: continue
            stack=[i]; seen.add(i); g=[]
            while stack:
                a=stack.pop(); g.append(a)
                for b in adj[a]:
                    if b not in seen: seen.add(b); stack.append(b)
            groups.append(g)
        return groups
    def formula(g):
        c=Counter(symbols[i] for i in g); return ''.join(k+(str(c[k]) if c[k]>1 else '') for k in sorted(c,key=lambda k:(k!='C',k!='H',k)))
    initial=edges(bo[0]); prev=initial; rows=[]; events=[]; species=[]
    backbone=set(tuple(sorted(x)) for x in data.get('backbone_bonds',[]))
    if not backbone<=initial: raise ValueError('主链标注必须对应初始键')
    for t,b in zip(times,bo):
        es=edges(b); groups=components(es)
        for kind, changed in [('断裂',prev-es),('形成',es-prev)]:
            for a,j in sorted(changed): events.append(dict(time_ps=float(t),event=kind,atom_i=int(a),atom_j=int(j),bond='-'.join(sorted([symbols[a],symbols[j]]))))
        rows.append(dict(time_ps=float(t),initial_bond_retention=len(initial&es)/len(initial) if initial else None,backbone_retention=len(backbone&es)/len(backbone) if backbone else None,components=len(groups),largest_component_atoms=max(map(len,groups)),initial_bonds_missing=len(initial-es),new_bonds=len(es-initial)))
        species.extend(dict(time_ps=float(t),formula=f,count=c) for f,c in sorted(Counter(map(formula,groups)).items())); prev=es
    return rows,events,species

def demo():
    # Toy connectivity only, not a chemically complete PU molecule or MD trajectory.
    s=['C','O','C','N','C','C','O','C']; b=np.zeros((4,8,8))
    for k in range(7): b[:,k,k+1]=b[:,k+1,k]=1
    b[1:,2,3]=b[1:,3,2]=0; b[2:,5,6]=b[2:,6,5]=0; b[3,2,3]=b[3,3,2]=1
    return dict(symbols=s,times_ps=[0,1,2,3],bond_orders=b.tolist(),backbone_bonds=[[i,i+1] for i in range(7)],material='PU toy graph',synthetic=True)
