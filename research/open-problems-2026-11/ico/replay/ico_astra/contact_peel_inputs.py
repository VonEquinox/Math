from original19_contact_models import *
from math import sqrt
if __name__=='__main__':
 d=h/'contact_peel';d.mkdir(exist_ok=True)
 for f in sorted((h/'original19_contact_witnesses').glob('[0-9]*.json')):
  
  if not f.stem.isdigit():continue
  U=num(json.loads(f.read_text())['H']);name=f.stem;V=[[float(a)+float(b)*(1+sqrt(5))/2 for a,b in r]for r in U];(d/f'{name}.dat').write_text(f'{len(V)} {len(V[0])}\n'+'\n'.join(' '.join(map(str,r))for r in V)+'\n')
