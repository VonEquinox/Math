"""Use a *strict superset* of candidate supporting hyperplanes. For an admissible actual face F, include an arbitrary full-dimensional ambient extension of every rank-(d-1) projected subset of its rays, supporting or not, and exact equations for its span. This contains successive extreme-ray opportunities for every true signed face intersection."""
from original_small_extreme_setup import *
def start():
 setup();data,proj,aa=algebra();D,I,R,T,C=data;A=set();e=[tuple((Fr(int(i==j)),Fr(0))for j in range(4))for i in range(4)]
 for m,z,p,q,rs in T:
  V=[tuple(proj[b])for b,v,k in rs];A.update(norm(v)for v in ker(V));dim=len(ref(V)[0]);basis=[]
  for v in V:
   if not basis or len(ref(basis+[v])[0])>len(basis):basis.append(v)
  rest=[]
  for v in reversed(e):
   if len(ref(basis+rest+[v])[0])>len(basis)+len(rest):rest.append(v)
  assert len(rest)+dim==4
  for w in combinations(sorted(set(V)),dim-1):
   eq=list(w)+rest
   if not eq:continue
   k=ker(eq)
   if len(k)==1:A.add(norm(k[0]))
 # Compute native slack values independently by raw golden slack entries (positive column scales do not affect comparing rays across target columns).
 sl=[]
 for j in I:
  g=[SS[i][j]for i in range(32)];den=lcm(*(a.denominator for v in g for a in v));sl.extend(str(int(a*den))for v in g for a in v)
 (h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_native_slacks.dat')).write_text(' '.join(sl)+'\n')
 f=(h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_planes.dat')).read_text().splitlines();n=int(f[0]);(h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_superplanes.dat')).write_text('\n'.join([str(len(A)),*[' '.join(map(str,ints(v)))for v in sorted(A)],*f[1+n:]])+'\n');print('PASS independent arbitrary-completion overgroup of actual contact facet/equality planes',len(A),flush=True)
if __name__=='__main__':start()
