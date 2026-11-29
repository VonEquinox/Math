"""Exact combinatorial consequence of the numerical midpoint moment: (A_i-A_h) V=0, U(C_j-C_k)=0 on *original signed* factor coordinates, not merely on grouped columns."""
from even_rank_two_sat import *
from even_rank_one import road,vc
from pathlib import Path
import shutil,subprocess as sp
def augment(src,out,side,kind,w=11):
 h=open(src,'rb');header=h.readline().split();nv,nc=map(int,header[2:]);F=[]
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*v):F.append(v)
 n0=62*w+len(E)*w;p=[road,vc][side];t=lambda l,s:n0+len(p)*kind+1+l*kind+s;L=range(w)
 # Record true signed coordinates on opposite shore independently of expanded rectangles.
 coords=30 if side==0 else 32;V=[[new()for l in L]for j in range(coords)]
 for j in range(coords):
  for l in L:add(-V[j][l],1+(32+j)*w+l if side==0 else 1+j*w+l)
 for x,(i,j) in enumerate(E):
  g=[]
  for l in L:
   z=new();g.append(z);add(-z,1+(62+x)*w+l);add(-z,V[(i,j)[1-side]][l])
  add(*g)
 pos=[new()for _ in L];neg=[new()for _ in L];add(*pos);add(*neg)
 for l in L:
  add(-pos[l],-neg[l]);add(-t(l,0),pos[l])
  if kind==2:add(-t(l,1),neg[l])
 for q in V:
  qp=[];qm=[]
  for l in L:
   a=new();b=new();qp.append(a);qm.append(b);add(-a,pos[l]);add(-a,q[l]);add(-b,neg[l]);add(-b,q[l])
  for l in L:add(-pos[l],-q[l],*qm);add(-neg[l],-q[l],*qp)
 # simple additional covering necessities from rigorously checked dual inequalities
 minlabels=2 if side==0 else 3
 for ex in combinations(L,minlabels-1):add(*(t(l,s)for l in L if l not in ex for s in range(kind)))
 with open(out,'wb')as g:g.write(f'p cnf {nv} {nc+len(F)}\n'.encode());shutil.copyfileobj(h,g);g.writelines((' '.join(map(str,c))+' 0\n').encode()for c in F)
 h.close();print('signed-moment branch',side,kind,nv,nc+len(F),flush=True)
if __name__=='__main__':augment(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
