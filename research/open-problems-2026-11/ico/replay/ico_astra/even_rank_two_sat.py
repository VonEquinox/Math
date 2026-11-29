"""Necessary exact zero-pattern structure of a rank-two midpoint shore. No extension symmetry, no forced optional positive mass."""
from ordinary_candidates import *
from equivariant_cnf import groupelt
from near_symmetric_support import E,D,strict
def aug(path,side=0,h=1,rpair='sparse',w=11):
 n,m=32,30;inv,_=groupelt('central');g=(inv[:32],inv[32:])[side];a=lambda i,l:1+i*w+l if side==0 else 1+(32+i)*w+l;other=lambda j,l:1+(32+j)*w+l if side==0 else 1+j*w+l;lengths=(32,30)[side],(30,32)[side];p=[(i,k) for i,k in enumerate(g) if i<k];num=(n+m)*w;cs=[]
 def new():
  nonlocal num;num+=1;return num
 Z=[]
 for i,j in E:
  z=[new()for _ in range(w)];Z.append(z);cs.append(tuple(z))
  for l,f in enumerate(z):cs.extend(((-f,1+i*w+l),(-f,1+(32+j)*w+l)))
 for i,j in D:
  for l in range(w):cs.append((-1-i*w-l,-1-(32+j)*w-l))
 # endpoint membership markers c[i,s]; disjoint. h=1 means only one nonempty class of omitted pairs. h=2 both may occur.
 c=[[new()for _ in range(h)]for _ in p];t=[[new()for _ in range(h)]for _ in range(w)]
 for v in c+t:
  if h==2:cs.append(tuple(-z for z in v))
 for z in range(h):cs.append(tuple(ci[z]for ci in c));cs.append(tuple(li[z]for li in t))
 # Type groups need not have equal positive choices of *sign*: both orientations may be present on a nonmissing axis.
 miss={}
 for v,(i,k)in enumerate(p):
  for l in range(w):
   missing=new();miss[i,l]=miss[k,l]=missing;A=a(i,l);B=a(k,l);cs.extend(((-missing,-A),(-missing,-B),(missing,A,B)));conv=[]
   for s in range(h):
    z=new();cs.extend(((-c[v][s],-t[l][s],z),(-z,c[v][s]),(-z,t[l][s]),(-z,missing)));conv.append(z)
   cs.append((-missing,*conv))
 # Maximize only in the permitted restricted row universe; identical missing groups are never filled in by this maximalization.
 zeros=D if side==0 else [(j,i)for i,j in D]
 for l in range(w):
  for i in range(lengths[0]):cs.append((miss[i,l],a(i,l),*(other(j,l)for k,j in zeros if k==i)))
  for j in range(lengths[1]):cs.append((other(j,l),*(a(i,l)for i,k in zeros if k==j)))
 anc=anchors(list(range(len(E))),11)
 for l,x in enumerate(anc):cs.append((Z[x][l],))
 for l in range(len(anc),w-1):
  prev=()
  for i in range(32):
   A=1+i*w+l;B=1+i*w+l+1;cs.append((*prev,-A,B))
   if i<31: v=new();cs.extend(((*prev,-A,-B,v),(*prev,A,B,v)));prev=(-v,)
 eidx={e:x for x,e in enumerate(E)}
 if rpair=='full':pairs=strict
 else:
  src=[((0,1),(24,2)),((0,4),(1,6)),((0,4),(24,12))]
  from reflection_search import G
  pairs=sorted({tuple(sorted((eidx[g[i],g[32+j]],eidx[g[a],g[32+b]])))for(i,j),(a,b)in src for g in G})
 for x,y in pairs:
  for l in range(w):cs.append(tuple(v for k in range(w)if k!=l for v in (Z[x][k],Z[y][k])))
 with open(path,'w')as f:f.write(f'p cnf {num} {len(cs)}\n');f.writelines(' '.join(map(str,z))+' 0\n' for z in cs)
 print('side',side,'missing classes',h,'strict pairs',len(pairs),'vars clauses',num,len(cs),flush=True)
if __name__=='__main__':aug(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]if len(sys.argv)>4 else 'sparse')
