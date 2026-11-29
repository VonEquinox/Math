"""Joint per-type rectangle weighted capacity for real four-failure/rank-two profiles. Use only true cone supersets and physical K frame. Optimize real weights for discovery, then recompute a rigorous integer demand and a maximum over EVERY allowed exact trace at each actual label. One weight may exclude many marked profiles. No relaxed infeasibility or solver tolerance is a certificate."""
from polar_r2_k4_profile_sieve import *
from collections import defaultdict
from scipy.sparse import csr_matrix,vstack,hstack
from scipy.optimize import linprog
import numpy as np

def run2(K,budget=20):
 tag='_'.join(map(str,K));X=json.loads((h/f'polar_r2_k4_sieve_{tag}.json').read_text());keep=X['keep'];R=[g for g in G if {g[j]for j in K}==set(K)];I=[tuple(K.index(g[a])for a in K)for g in R];I=list(set(I));pair=lambda v: min((bit(v[0],g),bit(v[1],g))for g in I);types=sorted({pair(t)for n,p in keep for t in p});ti={x:i for i,x in enumerate(types)};P=defaultdict(int)
 for n,ls in keep:P[tuple(sorted(ti[pair(v)]for v in ls))]+=n
 fam=list(P);no=len(types);FE=np.array([np.bincount(k,minlength=no)for k in fam],dtype=np.int32);E=[(i,j)for i,v in enumerate(S)for j,x in enumerate(v)if x!=O];ei=set(E);oid={};ort=[]
 while ei:
  i,j=min(ei);o={(g[32+i],g[j])for g in R};assert o<=ei;ei-=o
  for e in o:oid[e]=len(ort)
  ort.append(o)
 sz=np.array(list(map(len,ort)),dtype=np.int64);nc=len(ort);rr=[];cc=[];vv=[];tt=[];s0=0;off=[0];allt=sum(1<<j for j in K);C=30*32;flat=[oid.get(divmod(i,32),-1)for i in range(C)];D=np.zeros((30,nc),dtype=np.int16)
 for k,(bb,tt0)in enumerate(types):
  B=tuple(j for i,j in enumerate(K)if bb>>i&1);T=sum(1<<j for i,j in enumerate(K)if tt0>>i&1);rc=rays(B);faces={(r,c&(~allt|T))for r,c in rc if not(T&~c)and c&(~allt|T)};yy=set()
  for r,c in faces:
   a=np.zeros(nc,dtype=np.int16)
   for rs in low(r):
    i=rs.bit_length()-1;ii=[oid[i,u.bit_length()-1]for u in low(c)];np.add.at(a,ii,1)
   yy.add(a.tobytes())
  for z in yy:
   ar=np.frombuffer(z,dtype=np.int16);idx=np.nonzero(ar)[0];rr.extend([s0]*len(idx));cc.extend(idx);vv.extend(ar[idx]);tt.append(k);s0+=1
  off.append(s0)
 print('K',K,'individual cone-type orbits',no,'weighted cells',nc,'all Γ-rectangle-orbit traces',s0,'rest count vectors',len(fam),flush=True)
 M=csr_matrix((np.array(vv,dtype=np.int16),(rr,cc)),shape=(s0,nc));B=csr_matrix(([-1.]*s0,(np.arange(s0),tt)),shape=(s0,no));AA=hstack([M,B],format='csr');obj=np.r_[-sz,np.zeros(no)];pend=set(range(len(fam)));unres=set();cert=[];fn=h/f'polar_r2_k4_weights_{tag}.json'
 def probe(ids):
  A=vstack([AA,hstack([csr_matrix((len(ids),nc)),csr_matrix(FE[ids])])],format='csc');b=np.r_[np.zeros(s0),np.ones(len(ids))];op=linprog(obj,A_ub=A,b_ub=b,bounds=(0,None),method='highs');assert op.success,op.message;w=np.rint(op.x[:nc]*10**8).astype(np.int64);raw=M@w;lim=np.array([raw[a:b].max(initial=0)for a,b in zip(off,off[1:])],dtype=np.int64);dem=int(w@sz);cap=FE@lim;return w,dem,cap
 for it in range(budget):
  if not pend:break
  # Global envelope first; after this, separate a single least-complex surviving vector.
  ids=sorted(pend)if it==0 else [min(pend-unres,key=lambda i:(len(set(fam[i])),i))]if pend-unres else []
  if not ids:break
  w,d,c=probe(ids);killed={int(i)for i in np.nonzero(c<d)[0]};new=pend&killed;pend-=new;unres-=new
  if not new and len(ids)==1:unres.update(ids)
  if new:cert.append({'w':[[i,int(v)]for i,v in enumerate(w)if v],'d':d,'removed':[list(fam[i])for i in sorted(new)]})
  n=sum(P[fam[i]]for i in new);left=sum(P[fam[i]]for i in pend);print('trial',it,'selected',len(ids),'max exact target/upper',d,'/',max(c[k]for k in ids),'new',len(new),n,'remaining vectors/labelled',len(pend),left,flush=True);fn.write_text(json.dumps({'K':K,'types':types,'cells':[min(o)for o in ort],'cert':cert,'left':[[P[fam[i]],fam[i]]for i in sorted(pend)]},separators=(',',':'))+'\n')
if __name__=='__main__':run2(tuple(map(int,sys.argv[2:])),int(sys.argv[1]))
