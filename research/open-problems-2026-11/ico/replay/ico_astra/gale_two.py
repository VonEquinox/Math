"""Full directed rank-two Gale-circuit reduction for arbitrary five-dimensional lifts, includes all coincident/antipodal/zero projected directions. It does NOT presuppose uniformity or label equivariance."""
from sparse_shore import *
def augment(src,out,side,uniform=False,w=11):
 h=open(src,'rb');old=h.readline().split();nv,nc=map(int,old[2:]);F=[];L=range(w);N=32 if side==0 else 30
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*v):F.append(v)
 def coord(i,l):return 1+i*w+l if side==0 else 1+(32+i)*w+l
 # Every nonzero quotient direction through 0 has an orientation sign and an angle in RP¹ in a common half-open semicircle.
 # le_ij is a total PREORDER on projective directions (equal permits coincident/antipodal quotient directions).
 zero=[new()for l in L];sg=[new()for l in L];le={(l,k):new()for l in L for k in L if l!=k}
 for i,j in combinations(L,2):add(le[i,j],le[j,i]); 
 for i in L:
  for j in L:
   for k in L:
    if len({i,j,k})==3:add(-le[i,j],-le[j,k],le[i,k])
 if uniform:
  for i in L:add(-zero[i]);
  for i,j in combinations(L,2):add(-le[i,j],-le[j,i])
 ops={};sets=[]
 for z in range(1,4):
  for K in combinations(L,z):
   v=new();ops[K]=v;sets.append(K)
   if z==1:add(-v,zero[K[0]]);continue
   for l in K:add(-v,-zero[l])
   if z==2:
    i,j=K;add(-v,le[i,j]);add(-v,le[j,i]);add(-v,sg[i],sg[j]);add(-v,-sg[i],-sg[j]);continue
   trans=[]
   for mid in K:
    i,k=sorted(set(K)-{mid})
    for a,b in ((i,k),(k,i)):
     # strict ordering angle_a < angle_mid < angle_b, endpoints same sign, middle opposite
     t=new();trans.append(t);add(-t,-le[mid,a]);add(-t,-le[b,mid]);add(-t,-sg[a],sg[b]);add(-t,sg[a],-sg[b]);add(-t,sg[a],sg[mid]);add(-t,-sg[a],-sg[mid])
   add(-v,*trans)
 own={}
 for i in range(N):
  sel=[]
  for K in sets:
   t=new();own[i,K]=t;sel.append(t);add(-t,ops[K])
   for l in L:add(-t,coord(i,l)if l in K else -coord(i,l))
  add(*sel)
 # If a label has zero quotient direction and is used in a positive circuit it is the sole label, hence appears only at its own original vertex.
 # The distinct original facet-incidence columns already imply no two original points can have identical true code.
 with open(out,'wb')as f:f.write(f'p cnf {nv} {nc+len(F)}\n'.encode());import shutil;shutil.copyfileobj(h,f);f.writelines((' '.join(map(str,v))+' 0\n').encode()for v in F)
 print('rank-two Gale, side',side,'uniform',uniform,'vars clauses',nv,nc+len(F),flush=True);return own,zero,sg,le
if __name__=='__main__':augment(sys.argv[1],sys.argv[2],int(sys.argv[3]),'--uniform'in sys.argv)
