import json
from rdkit import Chem
from pu import pu_model
m,d=pu_model(); Chem.MolToMolFile(m,'pu_reference.mol')
with open('pu_reference.json','w') as f: json.dump(d,f)
print('Reference topology:',len(d['symbols']),'atoms; not an MD trajectory')
