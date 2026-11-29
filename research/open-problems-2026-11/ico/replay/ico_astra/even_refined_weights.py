"""Symmetry-invariant duals on restricted input-support catalogues for ordinary and refined covers. No symmetry assumed on selected labels."""
from even_rank_one import *
from near_symmetric_support import E,strict
from fractions import Fraction
from math import gcd,lcm
from itertools import product
def makepairs():
 eidx={e:x for x,e in enumerate(E)};ap=[[eidx[g[i],g[32+j]]for i,j in E]for g in G];pid={};members=[]
 for x,y in strict:
  if(x,y)in pid:continue
  orb=sorted({tuple(sorted((p[x],p[y])))for p in ap});o=len(members);members.append(orb)
  for x0,y0 in orb:pid[x0,y0]=o
 assert len(pid)==len(strict);return pid,members

def prepare():
 pid,mem=makepairs();PP=np.asarray(strict,dtype=np.int32);II=np.array([pid[x,y]for x,y in strict],dtype=np.int32);ss=np.array([len(o)for o in mem]);V=np.array(E,dtype=np.int64);return PP,II,ss,V,mem
def run():
 t=np.load(RFILE);rr=t['reps'];co=t['counts'].astype('int64');d=t['sizes'].astype('int64');PP,II,ss,V,mem=prepare();rhs=np.r_[d,2*ss].astype(np.int64)
 for side in range(2):
  sel=[i for i,(r,c,w)in enumerate(rr)if full(int([r,c][side]),[road,vc][side])];q=[]
  for ind in sel:
   a,b,_=rr[ind];hit=((a>>V[:,0])&(b>>V[:,1])&1).astype(np.bool_);h=hit[PP[:,0]]|hit[PP[:,1]];q.append(np.r_[co[ind],np.bincount(II,weights=h,minlength=len(mem))].astype('int64'))
  C=np.array(q);res=linprog(-rhs,A_ub=C,b_ub=np.ones(len(C)),bounds=(0,None),method='highs');assert res.success;w=res.x;z=np.flatnonzero(w>1e-8)
  print('side',side,'maximal catalogue',sum(int(rr[i,2])for i in sel),'orbits',len(sel),'fractional refined bound',-res.fun,'nonzeros',len(z),flush=True)
  # Round to integers, normalize by gcd; verify all 63 or 90 restricted rectangle orbits with exact arithmetic.
  for scale in (10,30,50,100,300,1000,10000,100000,1000000):
   v=np.floor(w*scale+.5).astype('int64');g=0
   for p in v:g=gcd(g,int(p))
   if not g:continue
   v//=g;val=int(v@rhs);bound=max(C@v)
   if bound and val/bound>=int(-res.fun)+.001:break
  nz=np.flatnonzero(v);js=[([E[x]for x in mem[i-10][0]] if i>=10 else [orbs[i][2][0]],int(v[i]))for i in nz]
  print('dual exact',val,int(bound),round(val/bound,7),'weights',js,flush=True)
  (here/f'even_refined_dual{side}.json').write_text(json.dumps(dict(side=side,demand=val,max_load=int(bound),terms=js,permitted_rectangles=sum(int(rr[i,2])for i in sel)))+'\n')
if __name__=='__main__':run()
