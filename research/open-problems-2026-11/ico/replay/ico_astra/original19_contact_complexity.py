from pathlib import Path
from fractions import Fraction
import subprocess,json,sys,inspect
from original17_facets import facets,h
from original19_contact_models import num
d=h/'original19_contact_witnesses'
def get(q):
 o=d/f'{q:04d}_facets.json'
 if not o.exists():
  c=inspect.getsource(facets).replace("h/'original_seventeen_facets.json'","outf").replace('all 17 are extreme','all 19 are extreme');ns={};exec(c,dict(facets.__globals__,outf=o),ns);V=num(json.loads((d/f'{q:04d}.json').read_text())['vertices']);ns['facets']([r+[(Fraction(1),Fraction(0))]for r in V])
 return num(json.loads(o.read_text())['S'])
def solve(q,secs=1200,replay=False):
 B=get(q);Z=(0,0);P=[(i,j)for i,r in enumerate(B)for j,s in enumerate(r)if s!=Z];ne=[' '.join(map(str,[i,len(u),*u]))for i,(a,b)in enumerate(P)for u in [[z for z,(x,y)in enumerate(P[:i])if B[a][y]==Z or B[x][b]==Z]]];r=subprocess.run(['/tmp/ico_gfool2','12','100000000'],input=str(len(ne))+'\n'+'\n'.join(ne),text=True,capture_output=True,check=True);v=[P[int(j)]for j in r.stdout.split()[3:]];assert all(B[i][y]==Z or B[x][j]==Z for k,(i,j)in enumerate(v)for x,y in v[:k]);(d/f'{q:04d}_fooling.json').write_text(json.dumps(v)+'\n');print('genuine 4D physical facets',len(B),'fooling bound',len(v),v,flush=True)
 if len(v)>=12:return
 import polar_b17_last_joint as hp
 hp.get=lambda _:B;hp.run(1,secs,replay,0,0,f'original19_contact_{q:04d}_intrinsic')
if __name__=='__main__':solve(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 1200,'--replay'in sys.argv)
