"""Search for alternative, independent witnesses at the published parameters of Theorem 5.
ONLY positive solutions are used. Every dumped witness is checked in original six real coordinates.
The summary verifier does not use this script or any MILP solver.
"""
from collections import Counter
from pathlib import Path
import sys,itertools,json,os,warnings
from argparse import ArgumentParser
P=Path(__file__).resolve().parent;Q=P.parent;M=Q.parent/'astra_max_plane'
sys.path.insert(0,str(M))
from search_other_residues import B,S,A,weights,groupgens,orbit
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
ap=ArgumentParser();ap.add_argument('--limit',type=float,default=.65);ap.add_argument('--maxcol',type=int,default=200)
ap.add_argument('--mincol',type=int,default=1);ap.add_argument('--first',type=int,default=16);ap.add_argument('--last',type=int,default=51)
ap.add_argument('--reverse',action='store_true');args=ap.parse_args()
warnings.filterwarnings('ignore',message='Unrecognized options detected')
small=[0,6,7,9,12,14,16,18,21,23,26,28,30,33,35,38]
harm=lambda k:(49*k+19)//20
def opt(k): return small[k] if k<=15 else harm(k)+int(k in (22,31))
def verify(k,d):
 assert sum(d.values())==opt(k) and all(len(b)==7 and sum(map(int,b))==5 and type(m)==int and m>0 for b,m in d.items())
 cov=[sum(m for b,m in d.items()if sum(1-int(b[j])for j in range(6)if v>>j&1)==1)for v in range(64)]
 assert cov[0]==0 and min(cov[1:])==k
def write(k,d,method):
 verify(k,d);p=P/f'k{k:02}.json';tmp=P/f'.k{k:02}-{os.getpid()}.json';tmp.write_text(json.dumps(d,sort_keys=True)+'\n');tmp.replace(p)
 print('PASS',k,opt(k),len(d),method,flush=True)
def data():
 d={}
 for k in range(4,16):d[k]=json.loads((Q/'small'/f'upper-{k}-{small[k]}-weight1.json').read_text())
 for k,path in [(20,Q/'cover-20-49-cyclic.json'),(22,M/'upper-22-plus1.json'),(31,Q/'cover-31-77-cyclic.json'),(42,M/'cover-42.json'),(51,Q/'cert-51-0.json')]:d[k]=json.loads(path.read_text())
 for n in P.glob('k*.json'):
  if n.stem[1:].isdigit():d[int(n.stem[1:])]=json.loads(n.read_text())
 return d
def extend():
 while True:
  d=data();new=False
  for k in range(args.first,args.last+1):
   if (P/f'k{k:02}.json').exists():continue
   if k in d:write(k,d[k],'existing');new=True;break
   for j in sorted(d):
    if j<k and k-j in d and opt(j)+opt(k-j)==opt(k):
     write(k,dict(Counter(d[j])+Counter(d[k-j])),f'sum {j}+{k-j}');new=True;break
   if new:break
  if not new:return set(range(args.first,args.last+1))-set(data())
pending=extend()
seen=set();systems=[]
for gr,gs in groupgens():
 ro=orbit(S,gs,lambda s,g:tuple(sorted(g[i] for i in s)))
 co=orbit(B,gs,lambda v,g:tuple(v[i] for i in g));fo=tuple(tuple(sorted(q))for q in co)
 if fo in seen or not args.mincol<=len(co)<=args.maxcol:continue
 seen.add(fo);r=[q[0]for q in ro];num=np.array(list(map(len,co)));assert sum(num)==462
 n=np.vstack([np.stack([A[r][:,q].sum(1)for q in co],1),num]);w=np.array([len(q)*weights[q[0]]for q in ro])
 systems.append((len(co),gr,csc_matrix(n),co,num,w))
for _,gr,mat,co,num,w in sorted(systems,key=lambda e:e[0],reverse=args.reverse):
 pending=extend();print('group',gr,len(co),sorted(pending),flush=True)
 if not pending:break
 for k in sorted(pending):
  if (P/f'k{k:02}.json').exists():continue
  m=opt(k);budget=60*m-147*k
  if budget and not any(w<=budget):continue
  lo=[k]*len(w)+[m];hi=[k+budget//ww for ww in w]+[m]
  rr=milp(np.zeros(len(co)),bounds=Bounds(np.zeros(len(num)),m//num),integrality=np.ones(len(num)),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':args.limit,'mip_rel_gap':0.,'threads':1})
  if rr.x is not None:
   d={''.join(map(str,B[j])):int(round(x)) for q,x in zip(co,rr.x)if round(x)>0 for j in q};write(k,d,str(gr))
print('remaining',sorted(extend()),flush=True)
