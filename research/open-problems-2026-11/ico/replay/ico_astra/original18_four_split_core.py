"""At <=18 true points, the four-defect four-on-plane branch has unique canonical 13 off-plane points. Four native failures plus thirteen canonicals force xc>=12 directly. One surplus off-plane generator can only make a degree-two canonical point absent, by splitting its two edges into two unary rays. In that case all the *other* canonical endpoints are literally present, and both native columns are guaranteed, not just abstract allowed. Enumerate stabilizer-equivalent cases and test these necessary full 32-facet matrices."""
from original17_xc12_witness import *
from collections import Counter
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sys,os,subprocess,inspect
def cases():
 obj=json.loads((h/'original_17_vertices_witness.json').read_text());U=[[tuple(map(F,x))for x in c]for c in obj['source_columns']];A=[[tuple(map(F,x))for x in c]for c in obj['target_coefficients']];S=[tuple(s)for s in zip(*SS)]
 E=[tuple(i for i,v in enumerate(w)if v!=O)for w in zip(*A)];deg=Counter(k for e in E if len(e)==2 for k in e);assert len(deg)==13 and min(deg.values())==2;D=[i for i,e in enumerate(E)if len(e)==1];small=[i for i in deg if deg[i]==2];print('17-model leaves by degree',sorted(deg.values()),'one surplus can only unpin at most one of these',small,flush=True)
 assert all(not(len(e)==2 and all(deg[i]==2 for i in e))for e in E),'two unary-degenerating groups could not both adjoin a deleted edge';print('PASS no two canonical degree-two atoms adjacent',flush=True)
 M=[sum(1<<i for i,x in enumerate(v)if x!=O)for v in U];rscale=[max(v,key=lambda x:float(x[0])+1.618*float(x[1]))for v in SS]
 # Check supports AND projective true source columns under all genuine raw physical H3 row permutations preserving their set (a row's permutational scale cancels on offset-one normalisation).
 def cn(z):return tuple(div(t,next(x for x in z if x!=O))for t in z)
 vc=[cn(v)for v in U];perms=[]
 for g in G:
  p=g[:32];pp=[sum(1<<p[i]for i in range(32)if m>>i&1)for m in M]
  if not all(c in M for c in pp):continue
  q=[M.index(z)for z in pp]
  assert all(cn([U[q[k]][p[i]]for i in range(32)])==vc[k]for k in range(17));assert all(deg.get(k,0)==deg.get(q[k],0)for k in range(17));perms.append(q)
 Oa=[];C=set(small)
 while C:
  i=min(C);orb={p[i]for p in perms};assert orb<=C;C-=orb;Oa.append((i,sorted(orb)))
 print('true physical H3 model-stabilizer order',len(perms),'degree-two missing atom orbits',Oa,flush=True);out=[]
 for i,o in Oa:
  t=[j for j,e in enumerate(E)if i in e];assert len(t)==2;V=[u for j,u in enumerate(U)if j!=i]+[S[j]for j in t];out.append((i,list(zip(*V)),t,sorted(o)))
 return out
if __name__=='__main__':
 V=cases();print('branch data',[(i,t,o)for i,b,t,o in V],flush=True)
 if len(sys.argv)>1:
  import polar_b17_last_joint as hp
  j=int(sys.argv[1]);i,B,t,o=V[j];r=inspect.getsource(hp.run);a=r.index("else:code=subprocess.run([ca,");b=r.index("  print('solver/archived",a);r=r[:a]+"""else:
   import resource
   def capfile():resource.setrlimit(resource.RLIMIT_FSIZE,(47*1024**2,47*1024**2))
   code=subprocess.run([ca,'-q','-t',str(cap),cs,pf],capture_output=True,preexec_fn=capfile).returncode
"""+r[b:];ns={};exec(r,dict(hp.__dict__,get=lambda n:B),ns);ns['run'](1,600,'--replay'in sys.argv,0,0,'original18_four_split_missing_'+str(i))
