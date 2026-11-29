"""Complete actual nine-projective-direction catalogs when all rich lines (>=3 old directions) are disjoint. >=6 triples and >=10 distinct native short circuits. All but one raw direction are on two disjoint native lines; record complete true metric-free sign chart by a Ferrers diagram. Every captured chart realizable from ordered real coordinates (short target assignments still not assumed)."""
from nine_disjoint_rich_lines import *
from pathlib import Path
h=Path(__file__).resolve().parent
def cm(k,s):
 out=[]
 for m in splits(s,k):
  p=sum(a*b for a,b in m);t=sum(m[i][0]*m[j][1]*m[l][0]+m[i][1]*m[j][0]*m[l][1]for i,j,l in combinations(range(k),3));out.append((m,p+t))
 return out
def dec():
 P=[(4,4,1),(5,3,1),(6,2,1)];res={}
 for k in P:
  ds=[]
  for z in range(3):
   for S in product(*(range(a,min(6-z,a+2-z)+1)for a in k)):
    if sum(S)!=11-z:continue
    for a,b,c in product(*(cm(j,s)for j,s in zip(k,S))):
     H=z+a[1]+b[1]+c[1]
     if H>=10:ds.append((z,H,a[0]+b[0]+c[0]))
  res[k]=ds
 print('genuinely all nine direction disjoint-rich strata after at least ten true shorts (two planes apart), decorated slope-independent size',[(p,len(r),Counter(h for z,h,m in r))for p,r in res.items()],flush=True);return res
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def go():
 from itertools import combinations_with_replacement
 S=dec();out=h/'nine_disjoint';out.mkdir(exist_ok=True)
 with (out/'decs.dat').open('w')as f,(out/'charts.dat').open('w')as g:
  for (a,b,_),D in S.items():
   for z,h0,M in D:f.write(' '.join(map(str,[a,b,z,h0,*[v for p in M for v in p]]))+'\n')
   for H in combinations_with_replacement(range(b+1),a):
    K=H[::-1];Y=[(j*(a+2),0,1)for j in range(b)];X=[(-(k-1)*(a+2)-a-1+i,1,0)for i,k in enumerate(K)];P=X+Y+[(0,-1,-1)];assert all(sum(x[0]+y[0]<0 for y in Y)==k for x,k in zip(X,K)),(a,b,K,X,Y)
    C=[det(P[i],P[j],P[k])for i,j,k in combinations(range(9),3)];required=comb(a,3)+comb(b,3);assert sum(x==0 for x in C)==required
    g.write(' '.join(map(str,[a,b,*[(v>0)-(v<0)for v in C]]))+'\n')
 print('PASS all 154 true projective Ferrers representative charts; rank-three closures exactly disjoint-rich native lines',flush=True)
if __name__=='__main__':go()
