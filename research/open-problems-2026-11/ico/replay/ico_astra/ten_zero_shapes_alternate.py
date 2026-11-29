"""Two independent carrier reconstructions for the last ten-direction one-zero locus.
A: choose four right abscissae in the nine open-gap-or-singleton bins amongst four fixed left marks.
B: delete the corner shared by the five-line and one four-line, recover its precise projective intersection via 9-basis brackets, enumerating all weak relative slopes of the two outside directions. This is independent of counting isotone 3x2x2 product-score diagrams.
"""
from pathlib import Path
from itertools import combinations,permutations,combinations_with_replacement,product
from collections import Counter
import subprocess
h=Path(__file__).resolve().parent;D=h/'ten_zero';N=h/'nine_intersect';t8=list(combinations(range(8),3));t9=list(combinations(range(9),3));t10=list(combinations(range(10),3));p8=list(combinations(range(8),2));index={p:i for i,p in enumerate(t9)};seen={}
def s(v):return (v>0)-(v<0)
def det(p,q,r):return sum(p[i]*(q[(i+1)%3]*r[(i+2)%3]-q[(i+2)%3]*r[(i+1)%3])for i in range(3))
def data():
 chart={}
 for l in(N/'eight_all.dat').open():
  v=list(map(int,l.split()));chart[v[0]]={t:x for t,x in zip(t8,v[4:])}
 for l in(N/'all_canonical.dat').open():
  ix,b,k,z,d=map(int,l.split())
  if z<9:continue
  q=dict(chart[b])
  for i,j in p8:q[i,j,8],k=k%3-1,k//3
  L={}
  for t,sg in q.items():
   if not sg:
    for i in combinations(t,2):L[i]=L.get(i,0)|sum(1<<k for k in t)
  F=set(L.values());small=[x for x in F if x.bit_count()==3];large=[x for x in F if x.bit_count()==4];fs=[(x,y)for x in large for y in small if not(x&y) and any(z!=x and(z&x).bit_count()==(z&y).bit_count()==1 and(x|y|z)==511 for z in large)];
  if not fs:continue
  G={}
  for t,v in q.items():
   for p in permutations(t):G[p]=v*(-1)**sum(p[i]>p[j] for i in range(3)for j in range(i+1,3))
  yield ix,fs,G
def gather():
 A=set();X=[7,42,97,212]
 for key in combinations_with_replacement(range(9),4):
  if any(key.count(j)>1 for j in(1,3,5,7)):continue
  a=[]
  for i,j in enumerate(key):
   if j%2:a.append(X[j//2])
   else:
    lo=X[j//2-1]if j else -39;hi=X[j//2]if j<8 else 311
    a.append(lo+(i+1)*(hi-lo)//7)
  assert len(set(a))==4;V=[(x,1,0)for x in X]+[(-y,0,1)for y in a[::-1]]+[(0,-1,-1),(1,0,0)];A.add(tuple(s(det(*(V[k]for k in t)))for t in t10))
 assert len(A)==321;B=set();charts=0;strata=0
 for ix,fs,q in data():
  at=lambda a,b,c:q.get((a,b,c),0);charts+=1
  for f,g in fs:
   strata+=1;a,b=[i for i in range(9)if f>>i&1][:2];c,d=[i for i in range(9)if g>>i&1][:2];x=[at(c,d,i)*at(c,d,a)for i in range(9)];y0=[at(a,b,i)*at(a,b,c)for i in range(9)];o=[i for i in range(9)if x[i]and y0[i]];assert len(o)==2;gr=at(a,c,d)*at(b,a,c)
   for p in[(1,1),(1,2),(2,1)]:
    y=y0[:];y[o[0]]*=p[0];y[o[1]]*=p[1];nu={};ok=True
    for i,j in combinations(range(9),2):
     v=gr*s(x[i]*y[j]-x[j]*y[i]);A1=at(a,c,d)*at(b,i,j);A2=-at(b,c,d)*at(a,i,j);B1=at(a,b,d)*at(c,i,j);B2=-at(a,b,c)*at(d,i,j)
     if any(n1*n2>=0 and s(n1+n2)!=v for n1,n2 in [(A1,A2),(B1,B2)]):ok=False;break
     nu[i,j,9]=v
    if ok:B.add(tuple(nu[t]if 9 in t else q[t]for t in t10))
 print('PASS alternate carrier coverage 321 rank bins; all complete nine-direction parent charts, relevant 5,4,4-minus-one native corner',charts,'marked carrier pairs',strata,'signed ten-point lifts retained',len(B),flush=True)
 with(D/'alt_charts.dat').open('w')as f:
  for i,S in enumerate((A,B),1):
   for q in sorted(S):f.write(' '.join(map(str,[i,*q]))+'\n')
def go():
 gather();s0=(h/'ten_zero_final_shapes.cpp').read_text().split('int main(')[0]
 main=r'''int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream p(av[2]);for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){ix[i][j][k]=T.size();T.push_back({i,j,k});}int t,id=0;Rs r[3]{};while(f>>t){S s;int x;for(auto&j:s){f>>x;j=x;}check(s,r[t],p,t,id++);}for(int j:{1,2})cout<<"alternate shape "<<j<<" charts "<<r[j].charts<<" unambiguous closure "<<r[j].axiom<<" globally signed, plane-valid and ten shorts "<<r[j].hitP<<" N maximum "<<r[j].best<<" residual N>=30 "<<r[j].hitfull<<endl;}'''
 (D/'alt_shapes.cpp').write_text(s0+main);e='/tmp/ico10zshapealt';subprocess.run(['g++','-O3','-std=c++17',D/'alt_shapes.cpp','-o',e],check=True);subprocess.run([e,D/'alt_charts.dat',D/'alt_survive.dat'],check=True)
if __name__=='__main__':go()
