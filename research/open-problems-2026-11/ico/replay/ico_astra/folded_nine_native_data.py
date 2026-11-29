"""Emit the exact point-face partial incidence table for the non-square cost-two folded residual."""
from folded_native_outer import *
from construct_ico import neg,sub
def main():
 ds=json.loads((h/'folded_native_polar_cones.json').read_text());S=load(True)
 with(h/'folded_nine_native.dat').open('w')as f:
  for side in range(2):
   B=S if not side else list(zip(*S));m=len(B);n=len(B[0]);D=ds[side];E=D['extreme'];piv=ref(list(zip(*B)))[0];V=[tuple(B[i][j]for i in piv)for j in E];assert len(piv)==4
   print(m,n,len(E),len(D['surface']),file=f);print(*D['cols'],file=f);print(*E,file=f);print(*D['surface'],file=f)
   for j,k,p in combinations(range(len(E)),3):
    q=ker((V[j],V[k],V[p]));assert len(q)==1;mask=sum(1<<i for i,v in enumerate(V)if dot(v,q[0])==O);print(j,k,p,mask,file=f)
   bad=[]
   for t in range(m):
    for p in range(t):
     for u,j in enumerate(E):
      for v,k in enumerate(E):
       if u==v:continue
       if sign(sub(mul(B[t][j],B[p][k]),mul(B[t][k],B[p][j])))>0:bad.append((t,u,p,v))
   print(len(bad),file=f)
   for a in bad:print(*a,file=f)
 print('PASS physical native folded data with actual coplane incidence and strictly signed private conflicts for both shores',flush=True)
if __name__=='__main__':main()
