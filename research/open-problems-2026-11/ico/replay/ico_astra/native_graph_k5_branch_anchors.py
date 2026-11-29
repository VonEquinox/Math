"""Find witnessed fooling sets in the STRICT per-row cap support. C++ cutoff is harmless: only the displayed mutual incompatibilities, never the declared maximality or a timeout, are used."""
from native_graph_k5_two_exclusive import data
from pathlib import Path
from itertools import combinations
import subprocess,sys,json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';u=json.load((t/'K5capOrbits.json').open());V,ri=data();A=u['rows'];jobs=sorted(i for i,ss in u['orbits']);sh,nd,cap=map(int,sys.argv[1:]);out={}
for pos,i in enumerate(jobs):
 if pos%nd!=sh:continue
 s=[V[k][(i>>A.index(k))&1]if k in A else V[k][0]for k in range(len(V))];E=[(j,l)for j,z in enumerate(s)for l,v in enumerate(z)if v!=(0,0)];P=set(E);B=[[a for a,(r,y)in enumerate(E[:b])if (j,y)not in P or(r,l)not in P]for b,(j,l)in enumerate(E)];st='\n'.join([str(len(E)),*[' '.join(map(str,[b,len(w),*w]))for b,w in enumerate(B)]]);x=subprocess.run(['/tmp/ico9sixpure/nativeGF','10',str(cap)],input=st,text=True,capture_output=True,check=True).stdout.split();w=[E[int(k)]for k in x[3:]];assert all((a,y)not in P or(b,x)not in P for(a,x),(b,y)in combinations(w,2));out[i]=w
 if len(out)%10==0:(t/f'K5branches{sh}.json').write_text(json.dumps(out,separators=(',',':')))
(t/f'K5branches{sh}.json').write_text(json.dumps(out,separators=(',',':')));print('PASS true per-status mutually disjoint cells',len(out),__import__('collections').Counter(map(len,out.values())),flush=True)
