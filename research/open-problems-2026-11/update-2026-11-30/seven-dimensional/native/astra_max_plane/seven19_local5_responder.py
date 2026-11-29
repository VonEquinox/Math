"""For each surviving physical original source choice, visit all 266 meaningful 5D Boolean sections. Any two-step contraction along known true cuts (including known 1st-step responding sheets) yields an optimal 17-row system which, because it lifts from 18, requires >=7 genuine true cuts. Discover nonnegative integral separating prices on the 31 actual points plus this intrinsic cut quota. No scipy conclusion is accepted without exact 2629-row dot-product recomputation."""
from seven19_backbone_local import parts
from seven19_double_fold import catalog
from seven19_trigger_sources import E
from pathlib import Path
from itertools import combinations
import numpy as np,sys,json
from scipy.optimize._highspy._core import _Highs,HighsModelStatus,kHighsInf
from scipy.sparse import csr_matrix
def go(root,K):
 root=Path(root);K=int(K);L=13-K
 cutm=[sum(1<<s for s in range(1,32)if(s>>i^s>>j)&1)for i,j in combinations(range(6),2)]
 H=list(catalog().tolist())+[h>>1 for h in cutm];H=sorted(set(H));assert len(H)==2629
 A=np.array([[(h>>i)&1 for i in range(31)]+[int(h.bit_count()==16)]for h in H],dtype='i4');assert A[:,-1].sum()==15
 h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.addVars(32,np.zeros(32),np.full(32,kHighsInf));X=csr_matrix(A.astype(float));h.addRows(len(A),np.full(len(A),-kHighsInf),np.ones(len(A)),X.nnz,X.indptr,X.indices,X.data);ix=np.arange(32,dtype='i4')
 sections=[]
 for Q in parts(6):
  ind=[min((t:=sum(Q[i]for i in range(5)if j>>i&1)),255^t)for j in range(1,32)]
  sections.append((Q,ind,sum(1<<j for j in ind)))
 assert len(sections)==266;order=np.arange(266)
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  ids=np.fromfile(d/'x.keep','<i4');g=int(d.name.split('-')[0]);inp=(d/'input').read_text().splitlines();n=int(inp[0].split()[2]);src=[int(q[0])+ (int(q[1])<<64)for l in inp[2:2+n]for q in[l.split()]];edges=[e for j,e in enumerate(E)if g>>j&1];cuts=[sum(1<<s for s in range(1,128)if(s>>i^s>>j)&1)for i,j in edges];known=np.fromfile(d/'x.key','<i4').reshape(-1,K);needs=np.fromfile(d/'x.need','i1').reshape(-1,127);U=(1<<128)-2;cache=[];proof=[];free=[];memo={}
  for i in ids:
   i=int(i);B=cuts+[src[z]for z in known[i]];dm=[];direct=[]
   for q in order:
    Q,ind,S=sections[q];zeros=sum(not bool(S&f)for f in B);assert zeros<=2 or q>=0
    if zeros>=3:direct.append(int(q))
    quota=0
    if zeros==2:
     for c in cuts:
      if c&S:continue
      # First fold diagonal; second vanishing physical sheet must be a true 6D cut of this section.
      if any((a&(U^c)).bit_count()==32 and not a&S for a in B if a!=c):
       quota=7;break
    cnt=sum((S&f).bit_count()==16 for f in B)
    req=list(needs[i,np.asarray(ind)-1])+[max(0,quota-cnt)];dm.append(req)
   if direct:proof.append([i,'three-dead',direct[0]]);continue
   Z=np.array(dm,dtype='i4');found=0
   for val,y,M in cache:
    fail=np.flatnonzero(Z@y>L*M)
    if len(fail):s=int(fail[0]);proof.append([i,int(order[s]),val]);found=1;break
   if found:continue
   # High-density target sections first, but all remain eligible.
   priority=np.argsort(-(Z[:,:31].sum(1)+4*Z[:,31])); 
   for s in priority:
    need=Z[s];key=tuple(need.tolist())
    if key in memo:continue
    h.changeColsCost(32,ix,-need.astype(float));h.run();assert h.getModelStatus()==HighsModelStatus.kOptimal
    if -h.getObjectiveValue()<=L+1e-8:memo[key]=1;continue
    y=np.maximum(0,np.rint(np.asarray(h.getSolution().col_value)*100800)).astype('i4');M=int(np.max(A@y));assert int(need@y)>L*M
    cache.append((len(cache),y,M));proof.append([i,int(order[s]),len(cache)-1]);found=1;break
   if not found:free.append(i)
  out={'K':K,'native_input_after_4D':len(ids),'closed':proof,'prices':[y.tolist()for _,y,_ in cache],'open':free};(d/'five.json').write_text(json.dumps(out,separators=(',',':')));print(g,'5D physical integer prices',len(cache),'close',len(proof),'of',len(ids),'remain',len(free),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
