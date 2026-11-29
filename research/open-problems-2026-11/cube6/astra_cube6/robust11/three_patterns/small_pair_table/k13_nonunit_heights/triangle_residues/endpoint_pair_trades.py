"""Exact congruence-preserving short row trades. The blocked states are not impossibility certificates; only positive full-native checks are results."""
from pathlib import Path
p=Path(__file__).resolve().parent;exec((p/'mixed_radix_endpoint.py').read_text().split('rng=np.random.default_rng(17495)')[0]);A0=np.column_stack([np.zeros(63,dtype='int64'),C]);g={}
for i in range(len(rows)+1):
 for j,v in enumerate(((A0[:,i,None]+A0[:,i:])%60).astype('uint8').T.copy(),i):g.setdefault(bytes(v),[]).append((i,j))
from itertools import permutations as perms
ed=[];av=[];weights=[]
for st in g.values():
 if not 2<=len(st)<=20:continue
 for (i,j),(k,l)in perms(st,2):
  z=A0[:,k]+A0[:,l]-A0[:,i]-A0[:,j];assert np.max(z%60)==0;ed.append(z//60);av.append((i,j,k,l));weights.append(0)
for r,ordr in enumerate(ordj,1):
 for sign in [1,-1]:
  ed.append(sign*A0[:,r]*ordr//60);av.append((0,0,r,0)if sign>0 else(r,0,0,0));weights.append(ordr)
Z=np.array(ed,np.int16);z1,z2,z3,z4=np.array(av,dtype=int).T;wg=np.array(weights,dtype=int);mx=len(rows);rng=np.random.default_rng(17645);best={};old={}
for tr in range(int(sys.argv[1])if len(sys.argv)>1 else 15000):
 target=[d for d in[4,6,8,10]if not(p/f'h5-endpoint-scale{d}-modular.json').exists()]
 if not target:break
 d=target[tr%len(target)];m=d//2;idx=int(rng.integers(6))
 if d in old and tr%3:
  n,x=old[d];n=n.copy();x=x.copy()
 else:
  n,x=solve(m,idx,rng);n=np.r_[10000,n]
 w=rng.uniform(.7,1.4,63);plateau=0
 for cs in range(90):
  bad=np.maximum(-x,0);val=int(bad.sum())
  if val<best.get(d,10**8):best[d]=val;old[d]=(n.copy(),x.copy());print('close but not evidence',d,val,tr,cs,flush=True)
  if val==0:
   certify(d,x,n[1:]);print('PASS true 128 native actual incidence scale',d,'source',tr,'moves',cs,flush=True);break
  good=(n[z1]>=np.maximum(wg,1))&(n[z2]>=1+(z1==z2));jj=np.flatnonzero(good);pen=np.maximum(Z[jj]-x[None,:],0);v=(pen*pen+pen)@w;s=v.min();vv=jj[np.flatnonzero(v<=s+1e-7)];j=int(rng.choice(vv));current=(bad*bad+bad)@w
  if s>=current-1.e-7:
   plateau+=1
   if plateau>6:break
   if cs==0 or rng.random()<.45:
    near=jj[np.flatnonzero(v<=s+min(20,6+val//3))]
    if len(near):j=int(rng.choice(near))
  else:plateau=0
  i,j0,k,l=av[j];t=wg[j]if wg[j]else 1;x=x-Z[j]
  for o,sign in [(i,-1),(j0,-1),(k,1),(l,1)]:
   if o:n[o]+=sign*t
  assert n.min()>=0 and np.all(60*x==m*u-C@n[1:])
