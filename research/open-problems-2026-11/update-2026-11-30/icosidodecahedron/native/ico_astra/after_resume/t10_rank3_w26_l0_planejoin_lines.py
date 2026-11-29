from real_rays import *
from original_eleven_cone_game import A
import subprocess,tempfile,json,sys
from collections import Counter
E=tuple(tuple(e)for e in json.loads((H/'ten_nine/k6Native.json').read_text())['edge'])
X=json.loads((P/'t10_rank3_w26_m9_l0_coplanar_survivors.json').read_text())
charts=json.loads((P/'t10_w26_five_plane_charts.json').read_text())
Z=json.loads((P/'t10_rank3_w26_m9_base_graphs.json').read_text())
ALL=(1<<30)-1;V=[]
for _,u,b,ex,R,D,g in X:
 G,sel,Y,F=Z[u];fail=Y|ex;d=ALL^fail
 g0=[sum(1<<j for j in q)for q in g if len(q)>1];assert len(g0)==2
 a,b=[[(r,D0,1,-1)for r,D0 in zip(R,D)if D0==(d|g)]for g in g0]
 e=[j for j in range(30)if ex>>j&1]
 c=[(r,D0,0,j)for r,D0,j in zip(R[-len(e):],D[-len(e):],e)]
 assert len(a)+len(b)+len(c)==9
 V.append((fail,*g0,ex,len(a),len(b),len(c),*(x for r in a+b+c for x in r)))
I=[*(v for q in A for v in q),*(v for q in E for v in q),len(charts)]
for a,b in charts:I.extend((len(a),len(b),*a,*b))
I.extend((len(V),*(x for t in V for x in t)))
with tempfile.TemporaryDirectory(prefix='ico26_l0_planejoin_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_rank3_w26_l0_planejoin_lines.cpp','-o',exe],check=True)
 with (P/'t10_rank3_w26_l0_planejoin_lines_candidates.dat').open('w')as f:
  subprocess.run([exe,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)
