"""A price separating actual labels, not numerical NMF. If c_k is a true
nonnegative vector of primitive coefficients then the whole observed vector
c_k v_kj lies componentwise below one common member of the actual jth fiber.
Maximizing a nonnegative linear price over those *joint* coordinates can use
one of its enumerated exact vertices. Different j may choose their own fiber
vertices here (safe relaxation). Added cardinal prices cover real native and
ray cells and the full K6 node-dispersion theorem; target automorphisms reduce
the dual dimension only, not any factorization."""
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
from functools import reduce
from operator import or_,and_
from collections import Counter
import subprocess,sys,json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from original_eleven_cone_game import h,E,A
from refined_cnf import load
from residual_screen import sign,sub,mul,add
t=h/'nativeGraph';m=int(sys.argv[1]);budget=int(sys.argv[2])if len(sys.argv)>2 else 130;mode=sys.argv[3]if len(sys.argv)>3 else'find';R0=load(False);eq=[a for j,a in enumerate(A)if not m>>j&1];N,_,_,*raw=map(int,subprocess.run(['/tmp/ico9sixpure/elevenCoords'],text=True,input=' '.join(map(str,[len(eq),*(x for r in eq for x in r)]))+'\n',capture_output=True,check=True).stdout.split());R=np.array([raw[i*33+1:(i+1)*33]for i in range(N)],dtype=np.int64);O=[raw[i*33]for i in range(N)];edge=json.load((h/'ten_nine/k6Native.json').open())['edge'];stress=(np.array(A,dtype=np.int64)@R.T);stars=[np.any(stress[[j for j,e in enumerate(edge)if v in e]]!=0,axis=0)for v in range(6)];Sgn=[] # only add the scalar signed K2 requirements in type 4+2
if m==153391743:
 v0=next(v for v in range(6)if len({u for i,e in enumerate(edge)if(m>>i&1)and v in e for u in e if u!=v})==1);j=next(i for i,e in enumerate(edge)if m>>i&1 and v0 in e);Sgn=[stress[j]>0,stress[j]<0]
old=[list(map(int,l.split()))for l in(t/f'disconnectedFiber{m}.fib').open()];lo=[r[2]for r in old];hi=[reduce(or_,r[3:])for r in old];um=[sum(1<<j for j,a in enumerate(hi)if a>>i&1)for i in range(N)];Z=[];den=1;vdata=iter((t/f'disconnectedVertices{m}.dat').read_text().splitlines())
for j in range(30):
 jj,n=map(int,next(vdata).split());assert jj==j and n==old[j][1];vs0={}
 for k in range(n):
  mask,size,*l=map(int,next(vdata).split());a=[(Fraction(0),Fraction(0))for i in range(N)]
  for i,Aa,Bb,d in zip(l[::4],l[1::4],l[2::4],l[3::4]):
   a[i]=(Fraction(Aa,d),Fraction(Bb,d));den=lcm(den,a[i][0].denominator,a[i][1].denominator)
  assert all(sign(v)>=0 for v in a)and sum(1<<i for i,x in enumerate(a)if x!=(0,0))==mask;assert all(tuple(sum(int(R[i,u])*a[i][c]for i in range(N))for c in range(2))==R0[u][j]for u in range(32));vs0[mask]=tuple(a)
 assert set(vs0)==set(old[j][3:]);Z.append(list(vs0.values()))
assert not list(vdata);V0=[np.array([[[int(a*den),int(b*den)]for a,b in v]for v in z],dtype=np.int64)for z in Z];F5=np.sqrt(5)/2+.5;V=[(v[:,:,0]+F5*v[:,:,1])/den for v in V0]
fs=list(map(frozenset,json.load((h.parent/'ico_mining/ico_exact.json').open())['facets']));G=[]
for line in(h/'eleven_native/H3target.dat').open():
 gg=list(map(int,line.split()))
 if sum(1<<gg[i]for i in range(30)if m>>i&1)!=m:continue
 op=[fs.index(frozenset(gg[j]for j in f))for f in fs];rp=[O.index(sum(1<<op[i]for i in range(32)if o>>i&1))for o in O];assert all(R[i,u]==R[rp[i],op[u]]for i in range(N)for u in range(32));assert all(R0[i][j]==R0[op[i]][gg[j]]for i in range(32)for j in range(30))
 sp=[]
 for v in range(6):
  s={gg[j]for j,e in enumerate(edge)if v in e};sp.append(next(x for x in range(6)if{j for j,e in enumerate(edge)if x in e}==s))
 flip=False
 if Sgn:
  force=np.array(Sgn[0])[np.argsort(rp)];flip=bool(np.array_equal(force,Sgn[1]));assert flip or np.array_equal(force,Sgn[0])
 G.append((gg,op,rp,sp,flip))
def mask(u,g):return sum(1<<t for i,t in enumerate(g)if u>>i&1)
@__import__('functools').lru_cache(None)
def source(m0,j0):
 a=sum(1<<i for i,x in enumerate(um)if not j0&~x);return a,reduce(or_,(O[i]for i in range(N)if a>>i&1),0),j0
I={(1<<30)-1}
for b in um:I|={z&b for z in I}
M={z for q in I if q.bit_count()>=2 and(z:=source(m,q))[1].bit_count()>=2};can={min(mask(j,g)for g,o,r,s,f in G)for a,b,j in M};Y=[source(m,j)for j in sorted(can)];assert all(v in M for v in Y)
uv=np.array([[(s>>r)&1 for r in range(N)]for s,b,j in Y],dtype=np.int64);jl=np.array([[(j>>r)&1 for r in range(30)]for s,b,j in Y],dtype=np.int64);vj=np.array([j for a,b,j in Y],dtype=np.int64);ur=np.array([a for a,b,j in Y],dtype=np.int64);ob=np.array([b for a,b,j in Y],dtype=np.int64)
coin={};widx=np.full((30,N),-1,dtype=np.int64)
for j in range(30):
 for r in range(N):
  if not(hi[j]>>r&1):continue
  c=min((gg[j],rp[r])for gg,op,rp,sp,flip in G);widx[j,r]=coin.setdefault(c,len(coin))
nw=len(coin);ic=len(Y);B0=[];lows=[];terms=[];whole=1<<62
def make(d,term,fn,orb):
 if term!=min(orb):return
 val=np.zeros(ic,dtype=np.int16)
 for a in orb:val+=fn(a).astype(np.int16)
 B0.append(val);lows.append(d*len(orb));terms.append(term)
for i,j in E:make(1,(0,i,j),lambda e:ob>>e[1]&vj>>e[2]&1,{(0,op[i],gg[j])for gg,op,rp,sp,fl in G})
for j,re in enumerate(lo):
 for i in range(N):
  if re>>i&1:make(1,(1,i,j),lambda e:ur>>e[1]&vj>>e[2]&1,{(1,rp[i],gg[j])for gg,op,rp,sp,fl in G})
for j in range(30):make(2,(2,j),lambda e:vj>>e[1]&1,{(2,gg[j])for gg,op,rp,sp,fl in G})
for i in range(32):make(2,(3,i),lambda e:ob>>e[1]&1,{(3,op[i])for gg,op,rp,sp,fl in G})
for i in range(6):make(5,(4,i),lambda e:(uv@stars[e[1]].astype(np.int64))>0,{(4,sp[i])for gg,op,rp,sp,fl in G})
for i in range(len(Sgn)):make(2,(5,i),lambda e:(uv@Sgn[e[1]].astype(np.int64))>0,{(5,i^int(fl))for gg,op,rp,sp,fl in G})
BS=np.array(B0,dtype=np.int64).T;BD=np.array(lows);nc=len(lows);jgroups=[[j for j in range(30)if min(g[j]for g,o,r,s,f in G)==h]for h in sorted({min(g[j]for g,o,r,s,f in G)for j in range(30)})];nt=len(jgroups);obj=-np.r_[np.zeros(nw),BD,[len(v)for v in jgroups]];row=[];rhs=[];S0=nw+nc;Ndim=len(obj);weights=t/f'disconnectedJointQuota{m}.json'
def agg(j,am):
 b=np.zeros(nw);inds=(widx[j]>=0);np.add.at(b,widx[j,inds],am[inds]);return b
for l,J in enumerate(jgroups):
 j=J[0]
 for v in V[j]:
  w=np.zeros(Ndim);w[:nw]=-agg(j,v);w[S0+l]=1;row.append(w);rhs.append(0.)
Robs=[set()for c in range(ic)];print('actual cut',m,'support classes',ic,'primitive price orbits',nw,'binary quotas',nc,'target orbit',nt,'integer coefficient denominator',den,flush=True)
def exacte(z):
 w0=z[:nw];ww=z[nw:];vsort=lambda x:tuple(int(g)for g in x)
 def cmp0(q,r):return sign((int(q[0]-r[0]),int(q[1]-r[1])))
 t0=[int(BD@ww*den),0];cc=np.zeros((ic,2),dtype=np.int64);cc[:,0]=BS@ww*den
 assert max(z)<2**48 and sum(z)*(den*max(np.max(np.abs(v))for v in V0)+den)<2**61
 for j in range(30):
  W=np.where(widx[j]>=0,w0[widx[j]],0);P0=V0[j];a=P0[:,:,0]@W;b=P0[:,:,1]@W;ls=list(zip(a,b));best=ls[0]
  for q in ls[1:]:
   if cmp0(q,best)<0:best=q
  t0[0]+=int(best[0]);t0[1]+=int(best[1]);A0=(uv*W)@P0[:,:,0].T;B1=(uv*W)@P0[:,:,1].T
  for c in np.flatnonzero(jl[:,j]):
   z=(A0[c][0],B1[c][0])
   for u in range(1,len(ls)):
    q=(A0[c][u],B1[c][u])
    if cmp0(q,z)>0:z=q
   cc[c]+=z
 cap=vsort(cc[0])
 for r in cc:
  if cmp0(r,cap)>0:cap=vsort(r)
 return list(t0),list(cap),float((t0[0]+F5*t0[1])/(cap[0]+F5*cap[1]))
if mode=='verify':
 q=json.load(weights.open());assert sorted(map(tuple,q['coin']))==sorted(coin)and list(map(tuple,q['terms']))==terms;tot,cap,rate=exacte(np.array(q['w'],dtype=np.int64));assert list(tot)==q['tot']and list(cap)==q['cap'];print('exact native joint coefficient-fiber price',tot,cap,rate,'strict11',sign(sub(tot,mul((11,0),cap)))>0,flush=True);sys.exit()
best=0.
for it in range(budget):
 res=linprog(obj,A_ub=csr_matrix(np.array(row)),b_ub=rhs,bounds=[(0,2.)]*(nw+nc)+[(0,200.)]*nt,method='highs-ds',options={'threads':1});assert res.success;w=res.x[:nw];o=res.x[nw:S0];price=BS@o;pick=np.zeros((ic,30),dtype=np.int16)
 for j in range(30):
  W=np.where(widx[j]>=0,w[widx[j]],0.);u=(uv*W)@V[j].T;b=np.argmax(u,axis=1);pick[:,j]=b;price+=u[np.arange(ic),b]*jl[:,j]
 score=-res.fun/max(price);zint=np.rint(res.x[:S0]*1e7).astype(np.int64)
 if score>best+0.05 or it+1==budget:
  if any(zint):
   tot,cap,exact=exacte(zint)
   if exact>best:best=exact;weights.write_text(json.dumps(dict(mask=m,coin=list(coin),terms=terms,w=zint.tolist(),tot=tot,cap=cap),separators=(',',':')));print('real val',it,round(best,7),'optimistic',-res.fun,flush=True)
   if sign(sub(tot,mul((11,0),cap)))>0:print('PASS STRICT ELEVEN',tot,cap,flush=True);break
 ix=np.flatnonzero(price>1+1e-7);added=0
 for c in sorted(ix,key=lambda c:-price[c])[:24]:
  sig=tuple(pick[c]*jl[c])
  if sig in Robs[c]:continue
  Robs[c].add(sig);r=np.zeros(Ndim);r[nw:S0]=BS[c];
  for j in np.flatnonzero(jl[c]):r[:nw]+=agg(j,uv[c]*V[j][pick[c,j]])
  row.append(r);rhs.append(1.);added+=1
 if not added:
  tot,cap,exact=exacte(zint)
  if exact>best:best=exact;weights.write_text(json.dumps(dict(mask=m,coin=list(coin),terms=terms,w=zint.tolist(),tot=tot,cap=cap),separators=(',',':')))
  print('stable LP',it,exact,'strict11',sign(sub(tot,mul((11,0),cap)))>0,flush=True);break
