"""PU model topology and trajectory analysis. No force field or MD simulation."""
from collections import Counter
import numpy as np
from core import analyze

MASS={'H':1.008,'C':12.011,'N':14.007,'O':15.999,'F':18.998,'Cl':35.45,'S':32.06,'P':30.974,'Si':28.085}

def pu_model(repeats=3):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    if not 1<=repeats<=10: raise ValueError('重复单元须为1–10')
    # Illustrative linear HDI/ethylene glycol urethane oligomer, not a commercial catheter formulation.
    smiles='O'+ 'CCOC(=O)NCCCCCCNC(=O)O'*repeats+'CCO'
    m=Chem.AddHs(Chem.MolFromSmiles(smiles))
    p=AllChem.ETKDGv3(); p.randomSeed=42
    if AllChem.EmbedMolecule(m,p)!=0: raise ValueError('构象生成失败')
    AllChem.UFFOptimizeMolecule(m,maxIters=500)
    s=[a.GetSymbol() for a in m.GetAtoms()]; n=len(s); b=np.zeros((n,n)); backbone=[]
    for x in m.GetBonds():
        i,j=x.GetBeginAtomIdx(),x.GetEndAtomIdx(); b[i,j]=b[j,i]=x.GetBondTypeAsDouble()
        if s[i]!='H' and s[j]!='H' and x.GetBondTypeAsDouble()==1: backbone.append([i,j])
    return m, dict(symbols=s,times_ps=[0.],bond_orders=[b.tolist()],backbone_bonds=backbone,material='HDI/EG illustrative PU oligomer',synthetic=True,source='RDKit topology, not ReaxFF',coords_angstrom=[m.GetConformer().GetPositions().tolist()])

def graph_metrics(data,cutoff=.3,confirm=2):
    rows,_,_=analyze(data,cutoff); s=data['symbols']; b=np.asarray(data['bond_orders']); times=data['times_ps']; n=len(s)
    if not isinstance(confirm,int) or confirm<1: raise ValueError('确认帧数必须为正整数')
    if any(x not in MASS for x in s): raise ValueError('存在不支持的元素')
    pairs=np.triu_indices(n,1); states=b[:,pairs[0],pairs[1]]>cutoff
    stable=states[0].copy(); run=np.zeros(len(stable),int); events=[]
    for k,cur in enumerate(states):
        run=np.where(cur!=stable,run+1,0)
        for q in np.flatnonzero(run>=confirm):
            i,j=int(pairs[0][q]),int(pairs[1][q]); stable[q]=cur[q]; run[q]=0
            events.append(dict(first_time_ps=float(times[k-confirm+1]),confirmed_time_ps=float(times[k]),event='形成' if cur[q] else '断裂',atom_i=i,atom_j=j,bond='-'.join(sorted([s[i],s[j]]))))
        parent=list(range(n))
        def root(i):
            while parent[i]!=i: i=parent[i]
            return i
        for i,j in zip(pairs[0][cur],pairs[1][cur]): parent[root(int(i))]=root(int(j))
        groups={}
        for i in range(n): groups.setdefault(root(i),[]).append(i)
        masses=np.array([sum(MASS[s[i]] for i in g) for g in groups.values()]); carbon_masses=np.array([sum(MASS[s[i]] for i in g) for g in groups.values() if any(s[i]=='C' for i in g)])
        rows[k].update(total_mass_u=float(masses.sum()),carbon_component_count=len(carbon_masses),carbon_component_Mn_u=float(carbon_masses.mean()) if len(carbon_masses) else None,carbon_component_Mw_u=float((carbon_masses**2).sum()/carbon_masses.sum()) if len(carbon_masses) else None)
    return rows,events

def rdf(data, pair=('C','O'), rmax=5.,dr=.1):
    s=np.asarray(data['symbols']); coords=np.asarray(data['coords_angstrom'],float); box=np.asarray(data['cell_angstrom'],float)
    if box.shape!=(3,) or not np.isfinite(box).all() or np.any(box<=0): raise ValueError('RDF仅支持正交固定周期晶胞，输入三个边长')
    if coords.shape!=(len(data['times_ps']),len(s),3) or not np.isfinite(coords).all(): raise ValueError('坐标不合法')
    if not 0<dr<=rmax<=min(box)/2: raise ValueError('RDF半径不能超过最短晶胞边长一半')
    edges=np.linspace(0,rmax,int(np.ceil(rmax/dr))+1); i,j=np.triu_indices(len(s),1); a,c=pair
    mask=((s[i]==a)&(s[j]==c))|((s[i]==c)&(s[j]==a)); i,j=i[mask],j[mask]
    if not len(i): raise ValueError('没有对应元素对')
    d=coords[:,i]-coords[:,j]; d-=box*np.round(d/box); h=np.histogram(np.linalg.norm(d,axis=-1),edges)[0]; shell=4*np.pi/3*np.diff(edges**3)
    return dict(r_angstrom=((edges[1:]+edges[:-1])/2).tolist(),g_r=(h*np.prod(box)/(len(coords)*len(i)*shell)).tolist())
