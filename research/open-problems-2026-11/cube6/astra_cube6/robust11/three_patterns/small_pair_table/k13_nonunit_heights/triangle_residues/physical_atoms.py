"""Constructive search only. Release the actual row owners, all orientations, cut graph and 41 layer of a physical singleton/triple-admissible nearby multiset. UNKNOWN or NO for a chosen price is not an impossibility proof for the relevant unpinned theorem."""
from pathlib import Path
from itertools import combinations
import sys,re,subprocess,json,numpy as np,random
p=Path(__file__).resolve().parent;k=p.parent;H=k.parent/'height_spectrum';S=list(combinations(range(7),1));E=list(combinations(range(7),2));T=list(combinations(range(7),3));V=S+E+T;cor=[]
def gen(s,m):
 if len(s)==6:cor.append(s+(1-m,));return
 for a in range(m+1):gen(s+(1-a,),m-a)
gen((),5);ID={x:i for i,x in enumerate(cor)};types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,1,1,1,1)]
ty=np.array([types.index(tuple(sorted((1-a for a in row if a!=1),reverse=True)))for row in cor]);A=np.array([[sum(c[i]for i in v)==1 for v in V]for c in cor],np.int16);D=np.array([[int(ty[i]in(3,4)and all(c[j]<=0 for j in v)) for v in T]for i,c in enumerate(cor)],dtype=np.int16);FF=A[:,28:]+D;P0=A[:,7:28];RNG=random.Random(481267);J=json.loads((k/'k13m32/all.json').read_text());raw={(a,b,c,e,P,T,h):i for i,(_,a,b,c,e,P,T,h,_,sp,_,s)in enumerate(J)if h in(6,7)and not sp[0]and not s};clean= {};pre=[]
def put(deck):
 B=A[deck].sum(axis=0);sk=int(B[:7].sum());ts=B[28:];qs=B[7:28];ww=ts-13+D[deck].sum(axis=0);sh=tuple(np.bincount(ty[deck],minlength=7));return B,ww,sh
for j in [5,3,0]:
 t=[ID[tuple(map(int,l.split()[1:]))]for l in(H/f'h{j}.txt').read_text().splitlines()[1:]];pre.append(t)
big=4000
for ii in range(big):
 base=pre[ii%3];n=min(4,1+ii//900);rm=RNG.sample(range(32),n);v=base.copy()
 for i in rm[:-1]:v[i]=RNG.randrange(462)
 B,W,sh=put(v);last=rm[-1];orig=v[last];B-=A[orig];W-=FF[orig];sh=list(sh);sh[ty[orig]]-=1;vals=B+A;ww=W+FF;good=np.flatnonzero((vals[:,:7].sum(axis=1)==91)&(vals[:,28:].min(axis=1)>=13)&(ww.sum(axis=1)<=28)&(ww.min(axis=1)>=0)); 
 for r in good:
  csh=sh.copy();csh[ty[r]]+=1;a,b,c,d,e,y,z=map(int,csh)
  if y>12 or y<0 or c>3:continue
  hidx=int(vals[r,7:28].argmin());pair=vals[r,7:28];sg=int(np.abs(vals[r,:7]-13).sum());sw=tuple(map(int,ww[r]));du=int(sum(max(0,13-int(x))for j,x in enumerate(pair)if j!=hidx));Tt=int(sum(sw)-d-e)
  for h in (6,7):
   P=int(pair.sum())-20*13-h;i=raw.get((a,b,c,e,P,Tt,h)); 
   if i is None or (k/'k13m32'/f'{i}.done').exists()or (a,b,c,e)==(3,0,1,0):continue
   st=(13,h,a,b,c,d,e,y,z);key=(st,sw);dist=abs(int(pair[hidx])-h)+du*2+sg/2;old=clean.get(key)
   if old is None or old[0]>dist:clean[key]=(dist,ii)
aa=sorted([(d0[0],d0[1],st,sw)for(st,sw),d0 in clean.items()],key=lambda u:(u[0],u[1],sum(u[3]),u[2]));print('genuine nearby distinct physical price/type pairs',len(aa),flush=True)
seen=set();steps=int(sys.argv[2])if len(sys.argv)>2 else 3;fin=0
for score,ii,st,sw in aa:
 key=(st,sw)
 if key in seen:continue
 seen.add(key);fn=Path('/tmp/euler-h6-construct-row');W=Path('/tmp/euler-h6-construct-price');fn.write_text('phys'+str(ii)+' '+' '.join(map(str,st))+'\n');W.write_text('leaf '+str(sum(sw))+' orbit 1 signal '+' '.join(f'{100*a+10*b+c}:{vv}'for(a,b,c),vv in zip(T,sw)if vv)+'\nSUMMARY 7 k 1 cap '+str(sum(sw))+' pinned physical price only\n')
 try:ob=subprocess.run([sys.argv[1],fn,k/'native_layers/ternary_parity.txt',W],capture_output=True,text=True,timeout=steps)
 except subprocess.TimeoutExpired:continue
 assert ob.returncode==0,ob.stderr;fin+=1;print('local-physical',fin,'score',score,'shape',st,'price',sum(sw),ob.stdout.strip().splitlines()[-1],flush=True)
 if 'TRUE 'in ob.stdout:
  print('discovered actual',ob.stdout,flush=True);(p/'positive-nearby.rows').write_text(ob.stdout);break
 if fin==400:break
