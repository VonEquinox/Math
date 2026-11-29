"""No graph representatives or masks: one unknown simple graph per native system search.
p fixed is the count, not the identities, of the true cuts.
"""
from pathlib import Path
import sys,itertools,subprocess,concurrent.futures,argparse
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'chain'));from symmetry_geometry import rawrows
V=[v for v in range(1,128)if v.bit_count()<=3];raw=rawrows()
for i,j in itertools.combinations(range(7),2):
 a=[int(k in (i,j))for k in range(7)];h=sum(1<<l for l,v in enumerate(V)if ((v>>i)^(v>>j))&1);raw.append([len(raw),60,*a,h])
body=''.join(' '.join(map(str,r))+'\n'for r in raw);C=( (6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(4,1,6),(4,0,8),(4,1,4),(3,4,7),(3,3,9),(2,10,20))
def plans(e):
 ret=[]
 for spec in(-1,6,7,8,9,10):
  n=25-e-int(spec>=0)
  for sep in itertools.combinations(range(n+5),5):
   d=(-1,)+sep+(n+5,);q=[d[i+1]-d[i]-1 for i in range(6)]+[int(spec==j)for j in range(6,11)]+[e]
   s,b,t=[sum(c[i]*m for c,m in zip(C,q))for i in range(3)]
   if 70<=s<=70+(spec<0) and b>=210 and t>=355:ret.append(q)
 return ret
ap=argparse.ArgumentParser();ap.add_argument('p',type=int);ap.add_argument('--nodes',type=int,default=50000);ap.add_argument('--begin',type=int,default=0);ap.add_argument('--end',type=int,default=9999);ap.add_argument('--jobs',type=int,default=2);ap.add_argument('--solver',type=Path,default=P/'global');a=ap.parse_args();ps=plans(a.p);head='0 '+str(a.p)+' 25 1967 0 1 2 3 4 5 6\n'+' '.join(['10']*63)+'\n'
def run(it):
 i,q=it;z=subprocess.run([a.solver,'/dev/stdin','6',str(a.nodes),'-',','.join(map(str,q))],input=head+body,text=True,capture_output=True);assert z.returncode==0,(i,z.stderr)
 ls=z.stdout.splitlines();line=next(l for l in ls if l.startswith('base '));print(a.p,i,','.join(map(str,q)),('WITNESS'if 'WITNESS'in z.stdout else 'EMPTY'if 'cap-open 0 buckets 0' in line else 'OPEN'),line,flush=True)
with concurrent.futures.ThreadPoolExecutor(a.jobs)as e:list(e.map(run,list(enumerate(ps))[a.begin:a.end]))
