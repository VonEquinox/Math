"""Find *separate* four-private-cell, two-label obstructions in actual full 11-label ordinary covers, without relying on any unrelated strict-pair failures."""
from near_symmetric_support import *
from positive_orbits import orbs
from residual_screen import div,add
from construct_ico import fl
from fractions import Fraction
def check(rr):
 M=[sum(1<<l for l,(a,b)in enumerate(rr)if a>>i&1 and b>>j&1)for i,j in E];assert all(M)and len(rr)==11 and all(not(a>>i&1 and b>>j&1)for a,b in rr for i,j in D);npriv=[sum(M[ix[e]].bit_count()==1 for e in o)for f,v,o in orbs];bad=[(x,y)for x,y in strict if (M[x]|M[y]).bit_count()==1];st={tuple(sorted((action(g,a),action(h,b))for a,b in rr)) for g,h in Gtab};counts=[[sum(1 for x in M if x==1<<l)for l in range(11)],npriv];worst=None;num=0
 for x,(i,j) in enumerate(E):
  terms=[]
  for l in range(11):
   if not(M[x]>>l&1):continue
   best=None
   for p in range(30):
    if p==j or (i,p)not in ix or M[ix[i,p]]!=1<<l:continue
    for b in range(32):
     if b==i or (b,j)not in ix or M[ix[b,j]]!=1<<l:continue
     v=div(mul(S[i][p],S[b][j]),S[b][p]); assert sign(v)>0
     if sign(sub(S[i][j],v))<=0:continue # insists strictly below individual capacity, even excludes local saturation
     if best is None or sign(sub(v,best[1]))>0:best=(l,v,(i,p),(b,j),(b,p))
   if best:terms.append(best)
  for a,b in combinations(terms,2):
   v=div(add(a[1],b[1]),S[i][j])
   if sign(sub(v,(1,0)))<=0:continue
   num+=1
   if worst is None or sign(sub(v,worst[0]))>0:worst=(v,(i,j),a,b)
 assert worst
 v,cell,a,b=worst;strf=lambda x:[str(z)for z in x]
 def lab(t):
  l,v,p,q,c=t;return dict(label=l,forced_target_at_least=strf(v),private=[p,q],cross=c,private_values=[strf(S[i][j])for i,j in (p,q)],cross_capacity=strf(S[c[0]][c[1]]))
 out={'rectangles':rr,'private_by_label_class':counts,'geometry_orbit_size':len(st),'stabilizer_size':120//len(st),'violated_refined_pairs':len(bad),'two_label_four_private_witnesses':num,'largest_ratio':strf(v),'target':cell,'target_capacity':strf(S[cell[0]][cell[1]]),'labels':[lab(a),lab(b)]}
 assert len({p for t in (a,b)for p in t[2:4]})==4
 print('verified actual 11-cover private/classes, symmetry, strict-pair failures, *independent* four-edge pair-feasible local core',counts,120//len(st),len(bad),num,cell,fl(v),flush=True);return out
if __name__=='__main__':
 st=Path(sys.argv[1]).read_text().splitlines();rr=[tuple(map(int,q.split()))for q in st[1:]];o=check(rr);(here/'full_nonsym_joint_core.json').write_text(json.dumps(o)+'\n')
