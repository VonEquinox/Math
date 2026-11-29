"""Try to realize harmonic-ceiling multisets with a prescribed amount of negative mass.
Only explicit, independently checked positive construction output is mathematically used.
"""
from collections import Counter
from pathlib import Path
import sys,itertools,json,warnings,os,argparse
P=Path(__file__).resolve().parent;M=P.parent.parent/'astra_max_plane';sys.path.insert(0,str(M))
from search_other_residues import B,S,A,weights,groupgens,orbit
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
warnings.filterwarnings('ignore',message='Unrecognized options detected')
ap=argparse.ArgumentParser();ap.add_argument('ks',type=int,nargs='+');ap.add_argument('--extra',type=int,default=0);ap.add_argument('--limit',type=float,default=.8);ap.add_argument('--mincol',type=int,default=1);ap.add_argument('--maxcol',type=int,default=160);ap.add_argument('--start',type=int,default=0);ap.add_argument('--reverse',action='store_true');o=ap.parse_args()
delta={1:3,2:2,4:2,**{k:1 for k in (3,5,6,8,10,11,13,15,22,31)}}
harm=lambda k:(49*k+19)//20
def verify(k,d):
 m=sum(d.values());assert m==harm(k)
 z=sum(-m for m in d.values()if m<0);assert delta[k]<=z<=delta[k]+o.extra
 cv=[sum(v for b,v in d.items()if sum(1-int(b[i])for i in range(6)if x>>i&1)==1)for x in range(64)]
 assert cv[0]==0 and min(cv[1:])>=k,cv
 return z,dict(sorted(Counter(cv[1:]).items()))
seen=set();systems=[]
for gr,gs in groupgens():
 ro=orbit(S,gs,lambda s,g:tuple(sorted(g[i] for i in s)))
 co=orbit(B,gs,lambda v,g:tuple(v[i] for i in g));fo=tuple(tuple(sorted(q))for q in co)
 if fo in seen or not o.mincol<=len(co)<=o.maxcol:continue
 seen.add(fo);r=[q[0]for q in ro];num=np.array(list(map(len,co)))
 n=np.stack([A[r][:,q].sum(1)for q in co],1);w=np.array([len(q)*weights[q[0]]for q in ro])
 systems.append((len(co),gr,n,co,num,w))
for it,(_,gr,mat,co,num,w) in enumerate(sorted(systems,key=lambda e:e[0],reverse=o.reverse)):
 if it<o.start:continue
 active=[k for k in o.ks if not any((P/f'k{k}_neg{t}.json').exists()for t in range(delta[k],delta[k]+o.extra+1))]
 if not active:break
 print('group',it,gr,len(co),'active',active,flush=True)
 for k in active:
  L=delta[k]+o.extra;h=harm(k);budget=60*h-147*k
  J=np.flatnonzero(num<=L)
  if not len(J) or (budget and not any(w<=budget)):continue
  # exact negative count L is sufficient as search; any cancellation in resulting signed vector is detected.
  M=np.block([[mat,-mat[:,J]],[num[None,:],-num[J][None,:]],[np.zeros((1,len(co)),dtype=int),num[J][None,:]]])
  lo=[k]*len(w)+[h,L];hi=[k+budget//ww for ww in w]+[h,L]
  upp=np.r_[(h+L)//num,L//num[J]];ob=np.zeros(len(upp))
  z=milp(ob,bounds=Bounds(np.zeros(len(upp)),upp),integrality=np.ones(len(upp)),constraints=LinearConstraint(csc_matrix(M),lo,hi),options={'time_limit':o.limit,'mip_rel_gap':0.,'threads':1})
  if z.x is None:continue
  v=np.rint(z.x).astype(int);q=v[:len(co)].copy();q[J]-=v[len(co):]
  d={''.join(map(str,B[j])):int(a) for inds,a in zip(co,q) if a for j in inds};neg,cv=verify(k,d)
  path=P/f'k{k}_neg{neg}.json';tmp=P/f'.k{k}-{os.getpid()}.json';tmp.write_text(json.dumps(d,sort_keys=True)+'\n');tmp.replace(path)
  print('SIGNED',k,h,neg,gr,cv,{b:a for b,a in d.items()if a<0},flush=True)
