"""Rebuild all 36 circuits in the signed 12-coordinate control, including six hidden zero-image pairs. Supply an actual assignment to every literal of the new complete-fiber oracle, not just 30 selected images. Coordinates of the 30 are the icosahedral 6-zone control."""
from eight_full_fiber import cnf,faces,stars,h
from eight_medial_positive import div
from construct_ico import build,dot,sign,O
from itertools import combinations
def go():
 V,F=build();fs=list(F);G=[tuple(div(z,F[f][1])for z in F[f][0])for f in fs if len(f)==5 and sign(next(z for z in F[f][0]if z!=O))>0];assert len(G)==6;D=[[dot(v,g)for g in G]for v in V];C=[sum(1<<(2*i+int(sign(u)>0))for i,u in enumerate(r)if u!=O)for r in D]+[3<<(2*i)for i in range(6)];assert len(set(C))==36
 Q=[sum(1<<j for j in f)for f in fs];assert set(Q)==set(faces);B=[0]*32
 for i,F in enumerate(faces):
  row=[j for j in range(30)if F>>j&1];b=0
  for l in range(6):
   ss={sign(D[j][l])for j in row} - {0};assert len(ss)==1;b|=1<<(2*l+int(ss.pop()>0))
  B[i]=b
 X,txt=cnf(C,12,False);truth={}
 for k,n in X.items():
  t,s,i=k;truth[n]=((B[s]>>i&1)==1 if t=='allows'else((C[s]&~B[i])==0 if t=='in'else s==i))
 for l in txt.decode().splitlines()[1:]:
  w=list(map(int,l.split()));assert w.pop()==0;assert any(truth[abs(z)]==(z>0)for z in w)
 print('PASS full raw native-face oracle accepts a literal model for the actual 12-source crosspolytope. All 30 genuine stars and six hidden zero-image circuits (in no proper true facet), 32 facet-eligibility masks, and every clause checked.')
if __name__=='__main__':go()
