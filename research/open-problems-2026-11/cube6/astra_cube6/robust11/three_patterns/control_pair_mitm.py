from pathlib import Path
import random,subprocess
p=Path(__file__).resolve().parent;R=random.Random(20873);f=(p/'pair-mitm-bil.in').read_text().splitlines();n,m,_=map(int,f[0].split());V=[tuple(map(int,l.split()))for l in f[1:n+m+1]];Y=[None]*64
for z in V:Y[z[0]]=z
add=lambda u,v:tuple([u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4]])
q=[];expected=[];I=[x[0]for x in V];C=[x for x in I if max(Y[x][1:3])<=2]
for i in range(20):
 z=sorted(R.choices(C,k=R.randrange(0,4)));k=(0,0,0,0,0);a=b=0
 for s in z:
  _,u,v,*w=Y[s];a+=u;b+=v;k=add(k,w)
 q.append((i,a,b,*k));expected.append(z)
inp=p/'pair-mitm-control.in';out=p/'pair-mitm-control-hits.txt';inp.write_text('\n'.join(['%d %d %d'%(n,m,len(q)),*f[1:n+m+1],*[' '.join(map(str,l))for l in q]])+'\n');subprocess.run([p/'pair_lattice_mitm',inp,out],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL);got=[set()for _ in q]
for l in out.read_text().splitlines():v=l.split();got[int(v[0])].add(tuple(sorted(map(int,v[2:]))))
for i,l in enumerate(expected):assert tuple(l)in got[i]
# Independent brute enumerator at budgets up to 3 on both sides.
for i,(n,a,b,*target)in enumerate(q):
 if max(a,b)>3:continue
 visit=set()
 def rec(j,x,y,z,co):
  if not(x or y):
   if tuple(co)==tuple(target):visit.add(tuple(sorted(z)))
   return
  for h in range(j,len(V)):
   s,u,v,*w=V[h]
   if u<=x and v<=y:rec(h,x-u,y-v,z+[s],add(w,co))
 rec(0,a,b,[],(0,0,0,0,0));assert visit==got[i]
print('PASS 20 constructed marked positive multisets, with full independently brute-forced comparison on',sum(max(qi[1:3])<=3 for qi in q),'small-charge systems.')
