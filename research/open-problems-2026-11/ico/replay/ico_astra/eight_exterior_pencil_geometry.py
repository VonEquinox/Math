"""All actual degree>=3 projective source-swap poles, including finite outside poles, native tangent cones, and Lorentz-orthogonal (conjugate) center pairs. Opposite line segments of any complete native two-by-two swapping rectangle meet at conjugate diagonal points of its circumsphere conic, not merely when both are ideal Euclidean normals."""
from eight_triple_context_capacity import *
from itertools import product
def data():
 _,_,_,Z=run();V,F=build();f=list(F);s=dot(V[0],V[0]);A=defaultdict(set);ch=list(combinations(range(30),2));ix={x:j for j,x in enumerate(ch)}
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,p=map(int,l.split())
  if p in Z:A[p].update([i,j])
 centers=sorted(Z);ids={q:i for i,q in enumerate(centers)};signature={tuple(sorted(A[q])):i for i,q in enumerate(centers)};rows=[];R=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];G={tuple(range(30))};q=list(G)
 while q:
  m=q.pop()
  for r in R:
   p=tuple(r[j]for j in m)
   if p not in G:G.add(p);q.append(p)
 perms=[];unique=tuple(range(len(centers)))
 for p in G:perms.append(tuple(signature[tuple(sorted(ix[tuple(sorted((p[ch[y][0]],p[ch[y][1]])))]for y in A[k]))]for k in centers))
 for p in centers:
  w=Z[p];fin=(w[3]!=O);nx=[sub(mul(h0,w[3]),dot(n,w[:3]))for n,h0,_ in F.values()];cap=[0,0];sphere=[0,0];m=[-1]*30
  for j,v in enumerate(V):
   sign0=sign(sub(dot(v,w[:3]),s))if fin else -sign(dot(v,w[:3]));sphere[0]|=(sign0==1)<<j;sphere[1]|=(sign0==-1)<<j
   t={sign(nx[i])for i,f0 in enumerate(f)if j in f0};assert t!={0}
   # finite: approaching the further source from the near one moves along v-X; ideal: signed source 0 moves +D, the sign is reversed.
   if t<={0,(-1 if fin else 1)}:cap[0]|=1<<j
   if t<={0,(1 if fin else -1)}:cap[1]|=1<<j
  assert not(cap[0]&~sphere[0])and not(cap[1]&~sphere[1])
  for a in A[p]:
   i,j=ch[a];assert m[i]<0 and m[j]<0;m[i]=j;m[j]=i;assert ((cap[0]>>i&1 and cap[1]>>j&1)or(cap[1]>>i&1 and cap[0]>>j&1))
  rows.append((len(A[p]),int(not fin),*cap,*m))
 # Every configuration of ordered physical centers up to true physical group, without arbitrary symmetry of a lift. Include the same finite center twice as a relaxation except when a genuine rectangle is mandatory.
 flags=[];seen=set()
 for i,a in enumerate(centers):
  for j,b in enumerate(centers):
   if(i,j)in seen:continue
   orb={(p[i],p[j])for p in perms};seen|=orb
   x,y=Z[a],Z[b];L=sub(dot(x[:3],y[:3]),mul(s,mul(x[3],y[3])))==O
   # Count disjoint oriented native squares. Ignoring orientation gives a safe larger bound; divided by four because each corner names exactly the same square, partners deterministic.
   X,Y=rows[i],rows[j];m0,m1=X[4:],Y[4:];sq=set()
   for u in range(30):
    v,w=m0[u],m1[u]
    if v>=0 and w>=0 and v!=w and m1[v]>=0 and m1[v]==m0[w] and m1[v]not in[u,v,w]:sq.add(tuple(sorted((u,v,w,m1[v]))))
   assert not sq or L
   assert all(set(q).isdisjoint(s0)for q,s0 in combinations(sq,2))
   flags.append((i,j,int(L),len(sq),len(orb)))
 assert len(seen)==len(centers)**2
 print('PASS native exterior poles by degree/finite/tangent cap sizes; count',Counter((q[0],q[1],q[2].bit_count(),q[3].bit_count())for q in rows),flush=True)
 print('PASS literal center pairs',len(seen),'real H3 ordered orbits',len(flags),'exact Lorentz conjugate/maximum disjoint whole physical squares distribution',Counter((s,z)for a,b,s,z,oo in flags),flush=True)
 with(h/'eight_all_external_poles.dat').open('w')as f0:
  print(len(rows),len(flags),file=f0)
  for s0,v in zip(centers,rows):print(s0,*v,file=f0)
  for v in flags:print(*v,file=f0)
 return centers,Z,rows,flags
if __name__=='__main__':data()
