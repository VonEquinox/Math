"""Every pair of disjoint swappable slot pairs on rays with three guaranteed genuine pairs; optional same-signed group of four also supplies disjoint pairs, without requiring any actual source symmetry. Every retained source gives each projected pair-profile below as a necessary condition."""
from pathlib import Path
from itertools import combinations
from collections import Counter
h=Path(__file__).resolve().parent
def run():
 profiles={};raw=tot=0;dst=(h/'eight_external_source_profile_map.dat').open('w')
 for l in(h/'eight_reduced_30.dat').open():
  w=l.split();i,z=int(w[0]),int(w[2]);N,ns=map(int,w[4:6]);C=list(map(int,w[6:]));pos=z;groups=[];tag=[]
  for k,v in enumerate(w[3]):
   g=ord(v)-97
   if g>=2:
    n1=sum(c>>pos&1 for c in C);s1=sum(c.bit_count()<=3 and c>>pos&1 for c in C)
    if max(n1-(N-30),s1-(ns-10))>=3:
     groups.append((pos,pos+1));
     if g>=4:groups.append((pos+2,pos+3))
   pos+=g
  for a,b in combinations(groups,2):
   cp=[0]*8
   for c in C:
    ss=c.bit_count()>3;u=c>>a[0]&1;v=c>>b[0]&1
    if c>>a[1]&1 or c>>b[1]&1:continue
    cp[4*ss+u+2*v]+=1
   assert sum(2**((j%4).bit_count())*n for j,n in enumerate(cp))==N
   cp=min(cp,[cp[j]for j in(0,2,1,3,4,6,5,7)]);key=tuple(cp);pid=profiles.setdefault(key,len(profiles));tag.append(pid);tot+=1
  print(i,len(set(tag)),*sorted(set(tag)),file=dst);raw+=bool(tag)
 dst.close()
 with(h/'eight_external_source_profiles.dat').open('w')as f:
  for q,i in profiles.items():print(i,*q,file=f)
 print('PASS all physical 8-direction candidates with at least two covered exterior-pencil pairs',raw,'literal requirements',tot,'source short/long resource profiles modulo ONLY the two selected group names',len(profiles),flush=True)
if __name__=='__main__':run()
