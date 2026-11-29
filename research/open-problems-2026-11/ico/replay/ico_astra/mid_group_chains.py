"""Disjunctive triangular rank lower bounds via positive S cells of contested ownership, using positive sums of factor columns or rows."""
from mid_chains import *
def gc(zeros,requirements,width):
 n=len(zeros);S=1<<width;dp=[None]*S
 for i,z in enumerate(zeros):dp[z]=[(i,0)]
 for z in sorted(range(S),key=int.bit_count,reverse=True):
  if dp[z] is None:continue
  for i,a in enumerate(requirements):
   q=zeros[i]&z
   if q==z:continue
   g=next((u for u in a if u&z==u),0)
   if not g:continue
   seq=dp[z]+[(i,g)]
   if dp[q] is None or len(dp[q])<len(seq):dp[q]=seq
 seq=max((v for v in dp if v is not None),key=len)
 for t,(i,g)in enumerate(seq[1:],1):
  assert g in requirements[i] and all(zeros[a]&g==g for a,h in seq[:t])
 return len(seq),seq
S=load(False);xxx=[(i,r)for i,r in enumerate(S)]
@lru_cache(None)
def row(b):return sum(1<<i for i,ss in xxx if all(v!=O for j,v in enumerate(ss)if b>>j&1))
def checks_group(r):
 R=[row(b)for b in r];M=[sum(1<<l for l,(a,b)in enumerate(zip(R,r))if a>>i&1 and b>>j&1)for i,j in E];C=[];wides=[]
 for side,P in enumerate([road,vc]):
  vv=r if side else R;Z=[sum(1<<l for l,a in enumerate(vv)if not(a>>i&1 or a>>h&1))for i,h in P];D={v:i for i,p in enumerate(P)for v in p};rq=[set()for _ in P]
  for e,m in zip(E,M):rq[D[e[side]]].add(m)
  # discard a nonminimal allowed label group when a smaller mandatory group is already present on that axis
  q=[sorted(a,key=int.bit_count)for a in rq];q=[[u for u in a if not any(v!=u and u&v==v for v in a)]for a in q];val,wit=gc(Z,q,len(r));C.append(val);wides.append(wit)
 return tuple(C),wides

def run_more(path):
 from collections import Counter
 sol=get_components(path,850);C=Counter();ex={}
 for r in sol:
  vals,w=checks_group(r);C[vals]+=1
  if vals not in ex:ex[vals]={'masks':r,'trial':w}
 print(path.name,'size',len(sol),'group chain rank lower',sorted(C.items()),'strictly excluded',sum(k for ((a,b),k)in C.items()if a+b>9),flush=True)
 (here/(path.stem+'_midgroup_chains.json')).write_text(json.dumps([{'lb':s,'count':C[s],**h}for s,h in ex.items()])+'\n')
if __name__=='__main__':
 for p in sys.argv[1:]:run_more(Path(p))
