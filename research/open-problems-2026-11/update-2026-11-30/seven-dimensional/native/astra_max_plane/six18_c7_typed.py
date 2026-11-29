"""Can an actual six-dimensional 18-sheet 7-cover have true-cut graph exactly the 7-cycle? Each of its seven edge folds gives a 5D17/7 C6, so must supply a chord. All dimensions and native quotient expenses are recorded; integer orbit relaxations NO are sufficient, YES are never misidentified with a native cover."""
from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
import numpy as np,json,sys,os,time
from six18_cut_bands import C,H,cut
from seven19_orbit_integer import solve
P=Path(__file__).parent;E=list(combinations(range(7),2));cy={tuple(sorted((i,(i+1)%7)))for i in range(7)};N=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)],dtype=np.int16);dem=7-np.array([[(s>>i^s>>j)&1 for i,j in cy]for s in range(1,64)]).sum(axis=1)
def geometry(prof,mark=()):
 aut=[p for p in permutations(range(7))if all(p[j]==j for j in mark)and{tuple(sorted((p[i],p[j])))for i,j in cy}==cy];S=list(sorted(H));P0=json.loads(Path(prof).read_text());ps=[(e,[(S.index(tuple(h)),n)for h,n in v])for e,v in P0];inter=sorted({i for e,x in ps for i,n in x});pt=set(range(1,64));PO=[];T=[];L=[]
 while pt:
  s=min(pt);o=sorted({min(w:=sum(1<<p[i]for i in range(7)if s>>i&1),127^w)for p in aut});pt-=set(o);PO.append(o);T.append(int(sum(dem[s-1]for s in o)));L.append(min(s.bit_count(),7-s.bit_count())-1)
 X=np.array([[s in g for g in PO]for s in range(1,64)],dtype=np.int16);d2p=list(combinations(range(7),2));Fp={};b=[1]
 def rec(i):
  if i==7:
   n=len(b)-1
   if n not in(2,3,4,5):return
   g=sum(1<<j for j,(l,r)in enumerate(E)if any((h>>l&1)and(h>>r&1)for h in b));im=sum(any(h>>i&1 and h>>j&1 for h in b)for i,j in cy);allowed=18-[0,7,11,13,15,17][n]-im;M=sum(1<<(s-1)for s in range(1,64)if all((s&h)in(0,h)for h in b));c,k={2:(1,21),3:(3,50),4:(3,55),5:(3,57)}[n];F0= k-c*(18-im)-(7-im);F0+=int(n==5 and im==1 and bool(os.environ.get("SIX_C7_EIGHT_FOLD")));Fp[g]=(M,n,c,-allowed,F0);return
  for j in range(len(b)):b[j]|=1<<i;rec(i+1);b[j]^=1<<i
  b.append(1<<i);rec(i+1);b.pop()
 rec(1);Fpt=[];rem=set(Fp);trans=[[1<<E.index(tuple(sorted((p[i],p[j]))))for i,j in E]for p in aut];s0=[];dim=[];mul=[];rng=[]
 while rem:
  x=min(rem);ix=[j for j in range(21)if x>>j&1];o=sorted({sum(p[i]for i in ix)for p in trans});rem-=set(o);M,n,c,em,cc=Fp[x];s0.append(len(Fpt));Fpt.extend(Fp[x][0]for x in o);dim.extend([1<<(n-1)]*len(o));mul.append(c);T.extend([len(o)*em,len(o)*cc]);rng.append(len(o))
 Fpt=np.array(Fpt,dtype=np.uint64);mul=np.array(mul);rng=np.array(rng);dim=np.array(dim);O={};abc=[]
 for i,j in cy:
  B=[{i,j}]+[{x}for x in range(7)if x not in(i,j)];idx={x:k for k,q in enumerate(B)for x in q};fx={tuple(sorted((idx[a],idx[b])))for a,b in cy if (a,b)!=(i,j)};lost=[(u,v)for u,v in combinations(range(6),2)if(u,v)not in fx];bm=np.array([[x in q for q in B]for x in range(7)],dtype=np.int16);abc.append((bm,lost))
 T.append(7)
 for w in inter:
  opts=[]
  for i in H[S[w]]:
   d,wt,*a=C[i];zz=set(permutations(a));vv=[]
   while zz:
    v=zz.pop();zz.difference_update(tuple(v[j]for j in p)for p in aut);vv.append(v)
   V=np.array(vv,dtype=np.int16);inc=(N@V.T==d).T;tmp=np.packbits(np.c_[inc,np.zeros(len(V),dtype=np.int8)],axis=1,bitorder='little').copy().view('<u8').reshape(-1);x0=inc.astype(np.int16)@X;Z=np.bitwise_count(tmp[:,None]&Fpt);e=np.add.reduceat(Z==0,s0,axis=1,dtype=np.int16);cu=np.add.reduceat(Z==dim,s0,axis=1,dtype=np.int16);v=np.stack([-e,cu-e*mul],axis=2).reshape(len(V),-1);q=np.zeros(len(V),dtype=np.int16)
   for bm,ll in abc:
    aa=V@bm;ok=np.count_nonzero(aa,axis=1)==2;g=aa==d;v1=np.any(np.stack([g[:,k]&g[:,l]for k,l in ll]),axis=0);q+=ok&v1
   opts.append(np.c_[x0,v,q])
  f=np.unique(np.vstack(opts),axis=0);O[str(w)]=f.tolist()
 # Globally tautological rows only, then root caps against each individual native derived option (all fully labelled alternatives represented).
 d=np.array(T);all0=np.concatenate([np.array(x)for x in O.values()]);keep=np.r_[np.ones(len(PO),dtype=bool),11*all0[:,len(PO):].min(axis=0)<d[len(PO):]];M=11*all0.max(axis=0)-d;hi=all0.max(axis=0);J= {'target':d[keep].tolist(),'layers':L,'profiles':ps,'options':{k:np.asarray(v)[np.all(hi-np.asarray(v)<=M,axis=1)][:,keep].tolist()for k,v in O.items()}};return J
if __name__=='__main__':
 dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);Jf=dr/'geo.json'
 if Jf.exists():J=json.loads(Jf.read_text())
 else:J=geometry(sys.argv[1],tuple(map(int,sys.argv[4]))if len(sys.argv)>4 else());Jf.write_text(json.dumps(J,separators=(',',':')))
 print('geo',len(J['target']),sum(map(len,J['options'].values())),len(J['profiles']),flush=True);st=Counter()
 for k in list(map(int,sys.argv[5].split(',')))if len(sys.argv)>5 else range(len(J['profiles'])):
  f=dr/f'case{k:04d}.json'
  if f.exists()and json.loads(f.read_text())['st']=='NO':continue
  z=solve(J,k,time.monotonic()+float(sys.argv[3]));st[z['st']]+=1;f.write_text(json.dumps(z,separators=(',',':')))
  if k%100==0:print(k,st,flush=True)
 print('run',st,flush=True)
