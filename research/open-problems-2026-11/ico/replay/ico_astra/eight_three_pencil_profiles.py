from eight_exterior_source_profiles import h,combinations
from itertools import permutations
def run():
 Q={};out=(h/'eight_three_pencil_source_map.dat').open('w');ct=0
 for l in(h/'eight_reduced_30.dat').open():
  a=l.split();i,z=int(a[0]),int(a[2]);N,ns=map(int,a[4:6]);C=tuple(map(int,a[6:]));G=[];slot=z
  for ch in a[3]:
   m=ord(ch)-97
   if m>=2:
    rr=[c for c in C if c>>slot&1];ss=sum(c.bit_count()<=3 for c in rr)
    if max(len(rr)-N+30,ss-ns+10)>=3:
     G.append(slot)
     if m>=4:G.append(slot+2)
   slot+=m
  if len(G)<3:continue
  assert len(G)==3;ct+=1;V=[0]*16
  for c in C:
   if any(c>>(u+1)&1 for u in G):continue
   y=sum((c>>u&1)<<j for j,u in enumerate(G));V[y+(c.bit_count()>3)*8]+=1
  assert sum((1<<(j%8).bit_count())*w for j,w in enumerate(V))==N
  pat=min(tuple(V[sum((v>>j&1)<<p[j]for j in range(3))+s]for s in(0,8)for v in range(8))for p in permutations(range(3)));idx=Q.setdefault(pat,len(Q));print(i,idx,file=out)
 out.close();ps={tuple(map(int,v[1:])):int(v[0])for l in(h/'eight_external_source_profiles.dat').open()if(v:=l.split())}
 with(h/'eight_three_pencil_profiles.dat').open('w')as o:
  for v,k in Q.items():
   R=[]
   for a,b in combinations(range(3),2):
    g=3-a-b;u=tuple(v[(m&1)<<a|(m>>1)<<b|s]+2*v[(1<<g)|(m&1)<<a|(m>>1)<<b|s]for s in(0,8)for m in range(4));u0=tuple(u[j]for j in(0,2,1,3,4,6,5,7));R.extend([ps[min(u,u0)],int(u0<u)])
   print(k,*R,*v,file=o)
 print('PASS true source charts possessing three independent pairs each with >=3 compulsory exterior chord contexts',ct,'different 3-orbit graded occupancy census',len(Q),flush=True)
if __name__=='__main__':run()
