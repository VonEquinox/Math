"""Complete F211 alternative: emit only original real independent-equation IDs as leaf constraints, and take their exact Q(phi) kernel. Nothing about other equations inferred from equality of modular projections. This is a conservatively larger real locus than all equations of the leaf, and is exact for exclusion once that larger locus has no physical height."""
from original18_five_joint_cover import *
from native_five_defect_orbits import h
from fractions import Fraction as F
import subprocess,tempfile,sys,random
def make(d,dim,fn,ex,out):
 L=json.loads(fn.read_text());items=sorted([(mask,tuple(tuple(integer([tuple(map(F,z))for z in r]))for r in H))for mask,H in L],key=lambda z:(-z[0].bit_count(),z[0]))
 rows=sorted({v for m,H in items for v in H});rid={v:i for i,v in enumerate(rows)};ph=next(i for i in range(211)if(i*i-i-1)%211==0);encode=lambda xy:int((xy[0]+ph*xy[1])%211)
 ls=[f'{dim} {len(items)} {len(rows)}',*(' '.join(str(encode(v))for v in row)for row in rows),*(f'{m} {len(H)} '+' '.join(str(rid[v])for v in H)for m,H in items)]
 raw=subprocess.run([ex],input='\n'.join(ls)+'\n',text=True,capture_output=True,check=True);T=set()
 for l in raw.stdout.splitlines():
  v=[rows[int(i)]for i in l.split()];p,rr=ref(v);assert len(p)==len(v);T.add(tuple(tuple(u)for u in rr[:len(p)]))
 z=sorted(T);nm='_'.join(map(str,d));path=out/(nm+'_flats.json');tmp=out/(nm+'_working');tmp.write_text(json.dumps([[[[str(a),str(b)]for a,b in r]for r in H]for H in z],separators=(',',':'))+'\n');tmp.replace(path);print('PIVOT',d,'physical size',dim,'second modular exact literal pivot only',raw.stderr.strip(),'different real coverings',Counter(dim-len(v)for v in T),flush=True)
def main(k,step):
 out=h/'original18_five_independent_pivot';out.mkdir(exist_ok=True);items=json.loads((h/'original18_five_defect_supports.json').read_text());ind=h/'original18_five_unconditional'
 with tempfile.TemporaryDirectory()as tmp:
  e=Path(tmp)/'v';subprocess.run(['g++','-O3','-std=c++17',h/'native_height_shared_pivot_search.cpp','-o',e],check=True)
  for d,sz,k0 in items[k::step]:
   m='_'.join(map(str,d));p=out/(m+'_flats.json')
   if not p.exists():make(d,3+k0,ind/(m+'_masks.json'),e,out)
if __name__=='__main__':main(*map(int,sys.argv[1:3]))
