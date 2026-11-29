"""When 3 or 4 complete three-source contexts are compulsory, their exact exterior pencils are already fixed to a small physical catalogue. Their polar caps constrain even the native images whose other two mates were not selected. Every further selected double consumes a true edge of a matching on as-yet-uncovered physical vertices. This is a relaxation, never a realization."""
from eight_triple_context_capacity import *
from functools import lru_cache
from itertools import chain
def main():
 V,F=build();H=[]
 L=(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]
 for l in L:
  a,b=map(int,l.split()[:2]);H.extend([set(j for j in range(30)if not (r>>j&1))for r in(a,b)])
 cdat=(h/'eight_all_external_poles.dat').read_text().splitlines();ncc=int(cdat[0].split()[0]);native={}
 for l in cdat[1:1+ncc]:
  v=list(map(int,l.split()));native[v[0]]=[set(j for j in range(30)if q>>j&1)for q in v[3:5]]
 sq=dot(V[0],V[0]);C,S,sets,cent=run();I=defaultdict(set);ch=list(combinations(range(30),2))
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  a,b,c=map(int,l.split())
  if c in cent:I[c].update([a,b])
 # Source sublabel counts; replacing any one of the three by either other preserves all positive circuits. The remaining if any fourth/fifth member is deliberately allowed arbitrary extra native capacity.
 N0={};P0={}
 for l in(h/'eight_reduced_30.dat').open():
  d=l.split();idx,z=int(d[0]),int(d[2]);N,h0=map(int,d[4:6]);R=list(map(int,d[6:]));g=[-1]*z+[j for j,x in enumerate(d[3])for _ in range(ord(x)-97)];A=[]
  for w in set(g)-{-1}:
   if g.count(w)<3:continue
   k=g.index(w);r=[c for c in R if c>>k&1];m=len(r);ss=sum(c.bit_count()<=3 for c in r);u=max(m-(N-30),ss-(h0-10))
   if u>=3:A.append((N,h0,m,ss,u))
  if A:N0[idx]=A
 P0={q for a in N0.values()for q in a};print('whole-coordinate >=3 triples raw admissibility',len(N0),'distinct profiles',len(P0),flush=True);ans=Counter();configs=Counter();cls={p:None for p in P0};caps={}
 for k,wit in sets.items():
  t=len(wit)
  if t<3 or not S[tuple(sorted(k[:3]))]:continue
  a,b,c,i,j,k0=k
  # finite convention positive means first endpoint nearer than second; infinity positive means movement along +direction. A step inward on sphere from p gives sign as below. On a fixed pencil's chosen edge sources also verify that the class masks contain its tagged endpoints.
  side=[]
  for v,eps in zip((a,b,c),(i,j,k0)):
   s0,s1=native[v][::eps];side.append((s0,s1))
  allow=[side[0][0]&side[1][0],side[0][1]&side[2][0],side[1][1]&side[2][1]];assert not(allow[0]&allow[1]or allow[1]&allow[2]or allow[0]&allow[2]);assert all(all(v in A for v,A in zip(w,allow))for w in wit);tot=sum(map(len,allow))
  if any(sum(not(x&w0)for x in allow)>=2 for w0 in H):continue
  edge=[(x,y)for g0,(r,s)in enumerate(((0,1),(0,2),(1,2)))for x,y in(ch[id0]for id0 in I[(a,b,c)[g0]])if(x in allow[r]and y in allow[s])or(y in allow[r]and x in allow[s])]
  for f0 in(3,4):
   if f0>t:continue
   for use in combinations(wit,f0):
    mask=sum(1<<v for w in use for v in w);E=[(x,y)for x,y in edge if not mask>>x&1 and not mask>>y&1];good=0
    def mm(z,st,t):
     if not z:return t
     x=z[0];w=mm(z[1:],st,t)
     if not st>>x[0]&1 and not st>>x[1]&1:w=max(w,mm(z[1:],st|(1<<x[0])|(1<<x[1]),t+1))
     return w
    matching=mm(E,0,0);key=f0,tot-3*f0,matching;configs[key]+=1
 print('distinct physical triple-completion profiles (full,mates-free native,maximum disjoint native pairs)',sorted(configs.items()),flush=True)
 for q in P0:
  N,h0,m,s,u=q
  if u>4:continue
  for (t,n,p),k in configs.items():
   if t<u or t>m:continue
   # Upper bound on total native coverage. The other m-t partial contexts can each consume at most two vertices, two only using an edge of a genuine matching.
   inside=3*t+min(n,m-t+min(m-t,p));outside=N-3*m
   if inside+outside<30:continue
   # selected global shorts >=10; even if all physically full contexts assigned to shorts for this bound, singles/pairs of short contexts cannot exceed physically achievable size.
   t0=min(t,s);short_in=3*t0+min(n,s-t0+min(s-t0,p));short_out=h0-3*s
   if short_in+short_out<10:continue
   cls[q]=(t,n,p);break
 B={i for i,A in N0.items()if any(cls[q]is None for q in A)};easy={i for i,A in N0.items()if any(q[-1]>=5 for q in A)}
 with(h/'eight_triple_tangent_status.dat').open('w')as ff:
  for i in sorted(N0):print(i,int(i in B),int(i in easy),file=ff)
 print('PASS native tangent/true half rank10 exterior-pencil cap + disjoint partial matching necessary restriction on original signed source dictionaries:',len(N0),'charts have a triple for which >=3 complete native contexts compulsory; simple no-five exclusions',len(easy),'joint physical matching excluded',len(B),'extra beyond no-five',len(B-easy),flush=True)
if __name__=='__main__':main()
