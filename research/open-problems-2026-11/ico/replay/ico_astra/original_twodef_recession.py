"""A recession direction of any signed contact polyhedron at mixed defect delta=1 must give an EXACTLY width20 balanced native representation in which both defective antipodes are used as their own separate physical point generators. Test graph rigidity at each one of the ten independently classified real width20 slopes."""
from original_balanced_low_endpoint import *
from original_two_defect import pre
def go():
 out,orbs=run();D=pre()[0];good=[]
 for i,(b,w,V,E,core)in enumerate(out):
  if w!=20:continue
  # Existence of size 20 *including* the two mandatory physical generators S_D. Delete these two edges, pay two, and take optimum for the other 28; the S_D rays do not act as either nonphysical endpoint for any native pair.
  take=[e for j,e in enumerate(E)if j not in D];adj=[set()for _ in V]
  for j,k in take:adj[j].add(k);adj[k].add(j)
  seen=set();ss=2
  for j,A in enumerate(adj):
   if not A or j in seen:continue
   vs={j};q=[j]
   for k in q:
    u=adj[k]-vs;q.extend(u);vs|=u
   seen|=vs;ss+=min(len(vs),sum(len(adj[k])for k in vs)//2)
  if ss<=20:good.append(b)
  print('balanced inner recession test native D singles',i,'true cost',ss,'b',b,flush=True)
 print('possible projective balanced directions at infinity',len(good),good,flush=True)
 return good
if __name__=='__main__':go()
