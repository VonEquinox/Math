"""Complete graph-preserving envelope catalog for 5D true cuts. Only other
columns allowed are all 2614 real maximal noncuts plus the 60 literal hidden
3-flats with exactly two cut envelopes and no non-cut envelope."""
from pathlib import Path
import numpy as np,itertools,collections,os
import five_cut_envelope as f
P=Path(__file__).resolve().parent;D=P/'fiveactual';D.mkdir(exist_ok=True)
E=list(itertools.combinations(range(6),2));X=list(range(1,32));cuts=[sum(1<<(v-1)for v in X if(v>>i^v>>j)&1)for i,j in E]
nc={m>>1 for m in f.non};raw={cuts[i]&cuts[j] for i,a in enumerate(E) for j,b in enumerate(E) if i<j and set(a)&set(b)};assert len(raw)==60 and all(m.bit_count()==8 for m in raw) and not (raw&nc);cols=sorted(nc|raw);tot=cuts+cols
for i,m in enumerate(cuts):assert sum(not v&~m for v in raw)==8
A=[];rhs=[];names=[];sign=[]
def row(val,b,s,name):
 A.append(val);rhs.append(b);sign.append(s);names.append(name)
for v in range(31):row([(h>>v)&1 for h in tot],7,1,'point')
# exact global slot count is fixed; the following caps apply to full 17 rows.
for a,b in E:
 gr=[{a,b}]+[{j} for j in range(6) if j not in (a,b)];gr.sort(key=min)
 lab=[sum(1<<j for j in g) for g in gr]
 L=[1<<i for i in range(5)]+[(1<<i)|(1<<j)for i,j in itertools.combinations(range(5),2)]
 pt=[]
 for l in L:
  s=sum(z for i,z in enumerate(lab)if l>>i&1)
  if s>>5&1:s^=63
  pt.append(s-1)
 singles=sum(1<<j for j in pt[:5]);pairs=sum(1<<j for j in pt[5:]);Z=np.array([not(h&(singles|pairs))for h in tot],dtype=np.int8);N=np.array([0<(h&(singles|pairs)).bit_count()!=8 for h in tot],dtype=np.int8);B=np.array([0<3*(h&singles).bit_count()+(h&pairs).bit_count()<12 for h in tot],dtype=np.int8)
 for cc,ub in [(B+4*Z,8),(B+3*Z,7),(N+5*Z,15),(N+4*Z,14)]:row(cc,ub,-1,'4D')
 # all six subset-pair 4D corners must cover 7 (already counted pointwise above).
# Universal dimension-3/2/1 local constants, plus stronger exact cut/occupancy 3D.
def gen(pa,i):
 if i==6:
  if not 2<=len(pa)<=4:return
  m=len(pa);L0=(1<<(m-1))-1;P=[]
  for l in range(1,L0+1):
   z=sum(1<<a for j,b in enumerate(pa) if l>>j&1 for a in b)
   if z>>5&1:z^=63
   P.append(z-1)
  msk=sum(1<<x for x in P);z=np.array([not(h&msk)for h in tot],np.int8);row(z,17-{2:7,3:11,4:13}[m],-1,'flat')
  if m==4:
   N=np.array([0<(h&msk).bit_count()<4 for h in tot],np.int8)
   # m=13 actual noncuts<=2; m=14 <=7; m=15 <=11, m>=16 all<=17.
   # N<=2+5*(live-13) for all live>=13: for live>=16 rhs>=17.
   row(N+5*z,22,-1,'3D cut capacity')
  return
 for j in range(len(pa)):gen(pa[:j]+[pa[j]+[i]]+pa[j+1:],i+1)
 gen(pa+[[i]],i+1)
gen([[0]],1)
A=np.stack(A).astype(np.int8);s=np.array(sign,dtype=np.int32);r=np.array(rhs,dtype=np.int32);n=len(cols);I=A[:,15:].T.copy();I.tofile(D/'cols.bin');np.asarray(cols,np.uint64).tofile(D/'masks.bin');gs=[]
for l in open('mg-7-17.txt'):
 j,C,*xs=map(int,l.split());assert len(xs)==15;v=r-A[:,:15].astype(np.int32)@np.array(xs,np.int32);gs.append((j,C,v))
with (D/'graph.txt').open('w')as ff:
 print(len(gs),n,len(r),file=ff);print(*sign,file=ff)
 for j,C,v in gs:print(j,C,*v,file=ff)
print('all 2629 maximals +60 literal hidden-only replacement flags; 2674 allowed real noncuts; track',len(gs),'graphs;',I.shape,'exact features',collections.Counter(names),flush=True)
