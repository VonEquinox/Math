"""Independently generate all elementary objects of the P6/Y221 nine-row proof. Uses ONLY the 127-bit actual source incidence/proved row atlas, finite four-cube cut-graph catalogue, direct low-dimensional linear algebra. No LP, no saved energy/feature matrices or relaxed witnesses."""
from seven19_backbone_local import parts,base5
from four15_real_templates import C,E
from pathlib import Path
from itertools import permutations,combinations
import numpy as np,sys
DTP=[('mask','<u8',2),('base','<u2'),('flag','<u2')]
def prepare(ty,atlas,cat,out,cap):
 t=Path(out);t.mkdir(exist_ok=True,parents=True);A=np.memmap(atlas,dtype=DTP,mode='r');P=np.arange(1,128,dtype=np.int32);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=7-sum((P>>u^P>>v)&1 for u,v in G);e7=list(combinations(range(7),2));L=[];F0=[];I=np.flatnonzero(A['flag']&7);Z=A[I];raw=[int(a)+(int(b)<<64)for a,b in Z['mask']];coords=np.arange(1,128,dtype=np.int32);X=np.unpackbits(Z['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];bases=[];fold3=[((s&8)<<3)+sum(3<<(2*k)for k in range(3)if s>>k&1)for s in range(16)]
 for m in raw:bases.append(C.index(sum(1<<s for s,r in enumerate(fold3)if m>>r&1)))
 for n,(a,b)in enumerate(G[:3]):
  mask=sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1==0);parts6=[(i,)for i in range(8)if i not in(a,b)]+[(a,b)];loc={i:j for j,bl in enumerate(parts6)for i in bl};fixed={tuple(sorted((loc[u],loc[v])))for k,(u,v)in enumerate(G)if k!=n};C6={mask&sum(1<<s for s in range(1,128)if(s>>parts6[u][0]^s>>parts6[v][0])&1):ed for ed in e7 for u,v in [ed]};rows=[j for j,m in enumerate(raw)if m&mask in C6];ed={j:C6[raw[j]&mask]for j in rows};res=[]
  for i,j,k in combinations(rows,3):
   gr=fixed|{ed[i],ed[j],ed[k]};
   if len(gr)==7 and not any(all(d in gr for d in combinations(g,2))for g in combinations(range(7),3)):res.append((i,j,k))
  L.append(res)
 with (t/'local.dat').open('wb')as h:
  def save0(x,d):np.asarray(x,dtype=d).tofile(h)
  save0(list(map(len,L)),'<i4');save0(D,'i1');
  for R in L:
   save0(X[np.array(R)].sum(axis=1),'i1');save0([sum(1<<(4*bases[i])for i in z)for z in R],'<u8')
  old=(1<<(4*E.index((0,1))))+(1<<(4*E.index((1,2))));save0([old],'<u8');Q=set();cy=[[E.index(tuple(sorted((p[i],p[j]))))for i,j in E]for p in permutations(range(5))]
  for l in Path(cat).read_text().splitlines():
   n,g,_,ok=map(int,l.split()[:4]);
   if not ok or not 11<=n<=cap:continue
   row=[g>>(2*i)&3 for i in range(10)]
   for perm in cy:
    val=sum(x<<(4*i)for x,i in zip(row,perm));candidates={val}
    for _ in range(n-11):candidates={v-(1<<(4*j))for v in candidates for j in range(10)if (v>>(4*j))&15}
    Q|=candidates
  save0([len(Q)],'<i4');save0(sorted(Q),'<u8');sl=[[min((x:=sum(q[i]for i in range(3)if z>>i&1)),255^x)-1 for z in range(1,8)]for q in parts(4)];assert len(sl)==1701;save0(sl,'u1')
 n,p=base5(t/'small3.bin');print('COLD independent 9-row true source group options',list(map(len,L)),'allowed fourD cut multigraphs',len(Q),'genuine 3D five-sheet envelopes',n,p,flush=True)
if __name__=='__main__':prepare(*sys.argv[1:5],int(sys.argv[5]))
