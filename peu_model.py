"""Finite capped MDI–PTMEG–BDO reference oligomer, not commercial catheter formulation."""
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
import json
from pathlib import Path

def build(n=4,seed=42):
    if n<2: raise ValueError('PTMEG repeat count must be >=2')
    hard='C(=O)Nc1ccc(Cc2ccc(NC(=O)O)cc2)cc1'
    # methanol caps, two MDI units, one PTMEG and one BDO segment
    smi='CO'+hard+('CCCCO'*n)+hard+'CCCCOC'
    # last BDO terminus is methyl ether; first cap is methyl urethane.
    mol=Chem.AddHs(Chem.MolFromSmiles(smi))
    p=AllChem.ETKDGv3(); p.randomSeed=seed
    if AllChem.EmbedMolecule(mol,p)!=0: raise RuntimeError('embedding failed')
    status=AllChem.MMFFOptimizeMolecule(mol,maxIters=2000)
    xyz=mol.GetConformer().GetPositions()
    edges=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),b.GetBondTypeAsDouble()] for b in mol.GetBonds()]
    # All heavy-atom connectivity is explicitly distinguished from a linear backbone.
    meta=dict(smiles=smi,formula=rdMolDescriptors.CalcMolFormula(mol),atoms=mol.GetNumAtoms(),ptmeg_repeats=n,seed=seed,mmff_status=status,symbols=[a.GetSymbol() for a in mol.GetAtoms()],bonds=edges,coordinates_angstrom=xyz.tolist(),provenance='RDKit isolated reference conformer; not MD; not commercial PU')
    return mol,meta

if __name__=='__main__':
    mol,m=build(); out=Path('peu_reference'); out.mkdir(exist_ok=True)
    Chem.MolToMolFile(mol,str(out/'peu.mol')); Chem.MolToXYZFile(mol,str(out/'peu.xyz'))
    (out/'topology.json').write_text(json.dumps(m,ensure_ascii=False,indent=2))
    print(m['formula'],m['atoms'],m['mmff_status'])
