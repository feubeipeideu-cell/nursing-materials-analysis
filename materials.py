"""Finite PVC and PDMS reference models and initial connection tracking (not MD)."""
import numpy as np

MATERIALS = {
    'pvc': ('聚氯乙烯（PVC）', '输液器材', 'CC(Cl)CC(Cl)CC(Cl)CC(Cl)C', ('C','Cl')),
    'pdms': ('聚二甲基硅氧烷（PDMS）', '硅橡胶导尿及引流器材', 'C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C', ('O','Si')),
}

def build_reference(key):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors
    label, use, smiles, _ = MATERIALS[key]
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3(); params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError('参考构象生成失败')
    if not AllChem.UFFHasAllMoleculeParams(mol):
        raise RuntimeError('UFF 参数不完整')
    status = AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    matrix = np.zeros((len(symbols), len(symbols)))
    backbone = []
    for b in mol.GetBonds():
        i,j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        matrix[i,j] = matrix[j,i] = b.GetBondTypeAsDouble()
        pair = {symbols[i], symbols[j]}
        if (key == 'pvc' and pair == {'C'}) or (key == 'pdms' and pair == {'Si','O'}):
            backbone.append([i,j])
    return mol, dict(symbols=symbols, times_ps=[0.0], bond_orders=[matrix.tolist()],
        backbone_bonds=backbone, coords_angstrom=[mol.GetConformer().GetPositions().tolist()],
        material=label, condition='单帧封端低聚物参考构象', synthetic=True,
        source='RDKit ETKDGv3/UFF; not ReaxFF or commercial formulation',
        formula=rdMolDescriptors.CalcMolFormula(mol), uff_status=status,
        application_context=use)

def track_initial_pairs(data, cutoff, pair):
    symbols = data['symbols']; b = np.asarray(data['bond_orders'],float)
    i,j = np.triu_indices(len(symbols),1)
    target = tuple(sorted(pair))
    sites = [(int(a),int(c)) for a,c in zip(i,j)
             if tuple(sorted((symbols[a],symbols[c]))) == target and b[0,a,c] > cutoff]
    rows=[]
    for t,frame in zip(data['times_ps'],b):
        kept=sum(bool(frame[a,c]>cutoff) for a,c in sites)
        rows.append(dict(time_ps=float(t),initial_target_bonds=len(sites),
                         retained_target_bonds=kept,fraction=kept/len(sites) if sites else None))
    return rows, sites

if __name__ == '__main__':
    import json
    from pathlib import Path
    from rdkit import Chem
    root=Path(__file__).parent
    for key in MATERIALS:
        m,d=build_reference(key)
        (root/f'{key}_reference.json').write_text(json.dumps(d,ensure_ascii=False),encoding='utf-8')
        Chem.MolToMolFile(m,str(root/f'{key}_reference.mol'))
        Chem.MolToXYZFile(m,str(root/f'{key}_reference.xyz'))
        print(key,d['formula'],len(d['symbols']),d['uff_status'])
