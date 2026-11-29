"""Incremental Benders-style private-path/joint-capacity separation; solver status is not a claim without exact replay."""
from check_fixed_cover import *
from axial_deleted import S0
from itertools import permutations
import subprocess,random

def empty(S,selected):
 n,m=len(S),len(S[0]); rr=[]
 for k,F in enumerate(selected):
  a=sum(1<<i for i in set(x for x,y in F));b=sum(1<<j for j in set(y for x,y in F));rr.append((a,b))
 # Derivation-only oracle: adding dummy full supports changes coverage of nonforced cells, not the necessary inequality.
 # Main audit's initial support admissibility can be bypassed only here, with exact cellwise constraints still checked.
 return rr

def regions(S,rr):
 F=[[] for _ in rr];n,m=len(S),len(S[0]);
 for i in range(n):
  for j in range(m):
   z=[k for k,(a,b) in enumerate(rr) if a>>i&1 and b>>j&1]
   if len(z)==1:F[z[0]].append((i,j))
 return F

def symbolic_prove(S,selected,rr=None):
 rr0=empty(S,selected)
 if rr is None:
  rr=rr0; n,m=len(S),len(S[0]);
  # Safe dummy singleton rectangles for every other positive, forcing no values; no original zeros introduced.
  # These have empty selected seeds and are only to satisfy the matrix support-invariant of the ordinary audit.
  rr=rr+[(sum(1<<i for i in range(n) if S[i][j]!=O),1<<j) for j in range(m)]
  selected=selected+[[] for j in range(m)]
 return audit(S,rr,selected=selected,overflow_only=True)

def core_from(S,rr):
 F=regions(S,rr);allp=[(k,i,j) for k,z in enumerate(F) for i,j in z];k=len(rr);rg=random.Random(183);rg.shuffle(allp)
 def bad(ls):
  z=[[] for _ in rr]
  for l,i,j in ls:z[l].append((i,j))
  return symbolic_prove(S,z,rr)[0]!='open'
 if not bad(allp):return None
 # ddmin batch removal then one at a time. Only strictly positive path/overcapacity contradictions allowed.
 for step in [32,16,8,4,2,1]:
  j=0
  while j<len(allp):
   z=allp[:j]+allp[j+step:]
   if bad(z):allp=z
   else:j+=step
 lbs=sorted(set(z[0] for z in allp));F=[[tuple((i,j)) for k,i,j in allp if k==l] for l in lbs];
 what,detail=symbolic_prove(S,F);assert what!='open';return F,what,detail

def data(S,k):
 P={};q=(len(S)+len(S[0]))*k
 for i,r in enumerate(S):
  for j,v in enumerate(r):
   if v==O:continue
   q+=k
   for l in range(k):q+=1;P[i,j,l]=q
 return P

def run():
 from prune_half import AR,AC,gg
 S=S0();n,m=len(S),len(S[0]);k=9;C=AC[1:];maps=[]
 for g in sorted(gg):
  assert g[32+AC[0]]==AC[0];maps.append(([AR.index(g[x]) for x in AR],[C.index(g[32+x]) for x in C]))
 vid=data(S,k);corefile=here/'axial_learned_cores.jsonl';prog='/tmp/ico_sat_incr';p=subprocess.Popen([prog,'/tmp/ico_axial9joint.cnf','9','20','16'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1);clfile=here/'axial_learned_clauses.txt';seen=set();
 def send(z):p.stdin.write(z)
 def addcore(F,write):
  num=0
  for R,C in maps:
   for perm in permutations(range(k),len(F)):
    q=tuple(sorted(-vid[R[i],C[j],l] for l,ps in zip(perm,F) for i,j in ps))
    if q in seen:continue
    seen.add(q);s=' '.join(map(str,q))+' 0\n';send('a '+s);num+=1
    if write:write.write(s)
  return num
 with open(clfile,'w')as cf:
  if corefile.exists():
   for z in corefile.read_text().splitlines():c=json.loads(z);addcore(c['groups'],cf)
  for it in range(300):
   send('s\n');p.stdin.flush();line=p.stdout.readline();vals=list(map(int,line.split()));assert vals;z=vals[0];print('round',it,'sat',z,'valid learned cuts',len(seen),flush=True)
   if z!=10:break
   rr=list(zip(vals[1::2],vals[2::2]));res=core_from(S,rr)
   if res is None:
    print('SURVIVOR',rr,audit(S,rr),flush=True);(here/'axial_ratio_survivor.json').write_text(json.dumps(rr)+'\n');break
   F,ty,det=res;c={'groups':F,'type':ty,'evidence':det};c0=sum(map(len,F));print('core',c0,'labels',len(F),ty,det,flush=True)
   with corefile.open('a') as o:o.write(json.dumps(c)+'\n')
   addcore(F,cf);cf.flush()
 p.stdin.close();p.wait()
if __name__=='__main__':run()
