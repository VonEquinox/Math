from section_grid_data import *
from residual_screen import div
from reflection_search import F,fs
def gen():
 V=[tuple(div(x,F[f][1])for x in F[f][0])for f in fs];C=set()
 for i,j,k in combinations(range(len(V)),3):
  n=cross(diff(V[j],V[i]),diff(V[k],V[i]));assert any(v!=O for v in n);H=tuple(t for t in range(len(V))if dot(n,diff(V[t],V[i]))==O);C.update(combinations(H,4))
 with open('/tmp/ico_gridpolar.dat','w')as f:print(len(C),file=f);f.writelines(' '.join(map(str,z))+'\n'for z in sorted(C))
 print('polar distinct vertices',len(V),'coplanar quadruples',len(C),flush=True)
if __name__=='__main__':gen()
