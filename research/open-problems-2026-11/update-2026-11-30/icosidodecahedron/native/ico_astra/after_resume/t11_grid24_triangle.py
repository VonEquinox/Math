from pathlib import Path
import json,subprocess,tempfile
P=Path(__file__).resolve().parent
x=list(map(int,(P/'t11_grid_inputs.dat').read_text().split()))
n,k=x[:2];E=x[2:62];R=[x[62+7*i+1]for i in range(n)]
Q=json.loads((P/'t11_triangle_gamma_data.json').read_text());Q={int(i):v for i,v in Q.items()if int(i).bit_count()==3}
A=(P/'t11_pair_grid24_sat8_all_candidates.dat').read_text().splitlines()
I=[n,len(Q),*R,*E]
for d,(_,a,b)in sorted(Q.items()):I.extend((d,len(a),*a,len(b),*b))
I.append(len(A))
with tempfile.TemporaryDirectory(prefix='ico24trig_')as t:
 exe=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_grid24_triangle.cpp','-o',exe],check=True)
 with (P/'t11_grid24_triangle_candidates.dat').open('w')as f:
  subprocess.run([exe],input=' '.join(map(str,I))+'\n'+'\n'.join(A)+'\n',text=True,stdout=f,check=True)
