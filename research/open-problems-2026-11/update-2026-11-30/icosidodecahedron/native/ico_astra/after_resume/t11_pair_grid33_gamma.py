import json, subprocess,tempfile
from pathlib import Path
P=Path(__file__).resolve().parent
Q=json.loads((P/'t11_triangle_gamma_data.json').read_text())
with tempfile.TemporaryDirectory(prefix='ico3gam_')as t:
 exe=Path(t)/'go'
 subprocess.run(['g++','-O3','-march=native',P/'t11_pair_grid33_gamma.cpp','-o',exe],check=True)
 ss=[len(Q)]
 for d,(orb,a,b)in Q.items():
  d=int(d);ss.extend((d,9 if d.bit_count()==2 else 8,len(a),*a,len(b),*b))
 with (P/'t11_pair_grid33_gamma_candidates.dat').open('w')as f:
  subprocess.run([exe],input=(P/'t11_grid_inputs.dat').read_text()+' '.join(map(str,ss))+'\n',text=True,stdout=f,check=True)
