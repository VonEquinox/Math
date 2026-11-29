"""Tag one selected column of a type, using ONLY the action stabilizing
all earlier tagged planes. One representative per orbit of the selected atom;
cover classes can overlap when its quota exceeds one, which is safe. Domains
must be invariant under the employed subgroup; generic post-price domains
may first be intersected with their orbit images for safety."""
from itertools import permutations
from collections import defaultdict
import numpy as np,sys
R=np.fromfile('nonedge.bin','<u8');idx={int(m):i for i,m in enumerate(R)};V=[x for x in range(1,128) if x.bit_count()<=3];vi={s:i for i,s in enumerate(V)};G=int(sys.argv[4]);E=[(i,j) for i in range(7) for j in range(i+1,7)];gdata=list(map(int,list(open('six10.graphs'))[G].split()));assert gdata[0]==G;es={E[i] for i in range(21) if (gdata[1]>>i)&1};gs=[]
for p in permutations(range(7)):
 if {tuple(sorted((p[i],p[j]))) for i,j in es}!=es:continue
 tr=tuple(vi[sum(1<<p[i] for i in range(7) if s>>i&1)] for s in V);gs.append(tr)
cm={}
def im(j):
 if j not in cm:
  m=int(R[j]);supp=[i for i in range(63) if m>>i&1];cm[j]=np.array([idx[sum(1<<p[i] for i in supp)] for p in gs],dtype=np.int32)
 return cm[j]
fout=open(sys.argv[2],'w');ledger=open(sys.argv[2]+'.ledger','w');stage=int(sys.argv[3]);cnt=0;passed=0
for l in open(sys.argv[1]):
 a=list(map(int,l.split()));g,o,n=a[:3];j=3+3*n;groups=[]
 for k in range(n):
  t,q,s=a[3+3*k:6+3*k];js=a[j:j+s];j+=s;groups.append((t,q,set(js)))
 tags=[next(iter(js)) for t,q,js in groups if t>=1000];st=np.arange(len(gs))
 for j in tags:st=st[im(j)[st]==j]
 assert len(st)>0 and g==G
 # ALL true solutions and their images remain feasible when earlier tags are
 # fixed. If j is selected, every image can occur in some same-tag solution.
 gg=[];good=True
 for t,q,js in groups:
  kept=set();orbs=[];seen=set()
  for j in sorted(js):
   if j in seen:continue
   orb=set(im(j)[st].tolist());seen|=orb
   if orb<=js:kept|=orb;orbs.append(min(orb))
  if not kept:good=False;break
  gg.append((t,q,kept,orbs))
 if not good:continue
 choose=[]
 for k,(t,q,js,os) in enumerate(gg):
  if len(js)<=1 or t>=1000:continue
  # maximise actual orbit size per resulting case; prefer consuming a full
  # unit-quota group. First round chooses one far-reaching representative.
  choose.append((len(os)/(len(js)**1.1)*(1+0.08*(q-1)),len(os),-len(js),k))
 if not choose:
  opts=[None]
 else:
  k=min(choose)[-1];opts=gg[k][3]
 passed+=1
 for rep in opts:
  groups2=[]
  for ii,(t,q,js,os) in enumerate(gg):
   if rep is None or ii!=k:groups2.append((t,q,js));continue
   if q>1:groups2.append((t,q-1,js))
   groups2.append((1000+stage,1,{rep}))
  h=[g,cnt,len(groups2)];v=[]
  for t,q,js in groups2:h.extend([t,q,len(js)]);v.extend(sorted(js))
  print(*h,*v,file=fout);print(cnt,o,len(st),(-1 if rep is None else rep),file=ledger);cnt+=1
print('parents nonempty stabilizer core',passed,'representative tagged children',cnt,'stage',stage)
