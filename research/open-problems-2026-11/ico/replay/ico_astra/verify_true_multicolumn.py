"""Whole-column exact fractional cover, preserving the identical support rectangle in every participating column. The stricter side is any factor with its one common height for ALL columns. No LP, no estimated ratios, no reliance on the discovery caps matrix."""
from verify_original_joint_separation import *
import gzip
def verify(m=7166,mode=0):
 Q=D/'shared';Z=json.load((Q/f'{m}.json').open())['1'];L,R=rr(m);cols=json.load(gzip.open(Q/f'{m}_wholecols{mode}.json.gz','rt'));F0={};cv=[0]*840;de={c:i for i,c in enumerate(E)};ncol=nblend=nfill=0;Hs=[a for j,a in enumerate(A)if not m>>j&1];wtotal=0
 for fi,weight,vecs in cols:
  assert fi not in F0 and weight>0;F0[fi]=weight;r,c=R[fi];ir=[i for i in range(32)if r>>i&1];jc=[j for j in range(30)if c>>j&1];assert len(ir)>=2 and len(jc)>=2
  rays=[a for s,a in L if not s&~r];base=tuple(map(sum,zip(*rays)));assert {i for i,b in enumerate(base)if b}==set(ir);assert len(vecs)==len(dict(vecs));vmap=dict(vecs);assert set(vmap)<=set(jc);wtotal+=weight
  for j in jc:
   u=vmap.get(j)
   if u is None:u=base;nfill+=1
   else:
    assert len(u)==32 and min(u)>=0 and any(u)and all(not (z and not r>>i&1)for i,z in enumerate(u))and all(sum(x*y for x,y in zip(u,a))==0 for a in Hs)
    if any(not u[i]for i in ir):nblend+=1
    u=tuple((1<<30)*x+y for x,y in zip(u,base))
   ncol+=1;assert {i for i,z in enumerate(u)if z}==set(ir)and all(not sum(x*y for x,y in zip(u,a))for a in Hs)
   for i in ir:
    # ONE scalar α for all these same-column i. Computing each normalized contribution separately below does not permit different α: the unnormalized scalar is the common min_h S[h,j]/u[h] in each expression.
    cell=min([1<<20]+[floorcap(i,l,j,u[i],u[l])for l in ir]);cv[de[i,j]]+=weight*cell
 p=F((1<<20)*wtotal,min(cv));assert p<11
 W=[(*E[i],w)for i,w in Z['w']];tree={}
 for ln in(Q/f'{m}_d1.tree').open():
  t,f,n,*other=ln.split();key=int(f),int(n);assert key not in tree and t in('C','L')and(len(other)==4 if t=='C'else not other);tree[key]=tuple(map(int,other))
 seen=set();mx=0;leaves=0
 def go(fi,n,C,r,c):
  nonlocal mx,leaves
  key=fi,n;assert key in tree and key not in seen;seen.add(key)
  if not tree[key]:leaves+=1;mx=max(mx,sum(x*y for x,y in weights(C,r,c,W)));return
  P,M=cuts(C,*tree[key]);go(fi,2*n,P,r,c);go(fi,2*n+1,M,r,c)
 for fi,(r,c)in enumerate(R):go(fi,1,[a for s,a in L if not s&~r],r,c)
 assert len(tree)==len(seen) and leaves==Z['nf'] and mx<=Z['max'];q=F(4096*sum(w for i,j,w in W),mx);assert q>=F(Z['dual'])>11
 print('PASS FULL COLUMN-SEPARATION actual original D',m,[i for i in range(30)if m>>i&1],'failure rows,',len(L),'rays,',len(R),'faces. Every normalized whole column is physically attained with an actual Γ-height strictly positive on ALL declared rows, no optional support mismatch:',len(F0),'positive face masses,',ncol,'concrete entire columns,',nblend,'full-support perturbations,',nfill,'zero columns replaced by full supports. All',len(E),'cells covered; whole-column relaxation certified mass',p,float(p),'<11. Common single height across all columns: exact generating partition',len(tree)-leaves,'binary cuts',leaves,'leaves,',len(W),'positive weights, max',mx,'certified rank >=',q,float(q),'>11. No rank-12 claim without exhausting D.',flush=True)
if __name__=='__main__':verify(*map(int,sys.argv[1:]))
