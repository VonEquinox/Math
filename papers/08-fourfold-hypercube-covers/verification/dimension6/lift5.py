import glob,itertools as it,json,numpy as np,time,math,sys,os
root_out=os.environ.get('CLIFTON_OUTPUT','astra_clifton4')
Ts=list(map(int,open(os.environ.get('CLIFTON6_CATALOG','/tmp/ch4_real6t.txt'))));assert len(Ts)==len(set(Ts))==223559
T=np.array(Ts,dtype=np.uint64); OUT=31;ALL5=2**31-1
E=list(it.combinations(range(6),2));V=list(range(1,32));cuts={e:sum(1<<(v-1) for v in V if ((v>>e[0])^(v>>e[1]))&1)for e in E}
def perm_index(u,p):
 y=sum((u>>k&1)<<p[k] for k in range(6))
 if y>>5&1:y^=63
 return y
s5=list(it.permutations(range(5)));maps=[]
for p0 in s5:
 p=p0+(5,)
 # vector remapping precomp tables in four byte segments
 table=[]; vi=[perm_index(v,p) for v in V]
 for by in range(4):
  b=[0]*256
  for k in range(1,256):
   bit=(k&-k).bit_length()-1;j=8*by+bit
   b[k]=b[k&(k-1)] | ((1<<(vi[j]-1)) if j<31 else 0)
  table.append(b)
 maps.append(table)
def can(A):
 return min(tuple(sorted(t[0][h&255]|t[1][h>>8&255]|t[2][h>>16&255]|t[3][h>>24&255] for h in A)) for t in maps)
def charts():
 atlas=set()
 paths=sorted(glob.glob(root_out+'/enum5g*.json'));assert len(paths)==37
 for f in paths:
  d=json.load(open(f));edges=[cuts[tuple(e)] for e in d['graph_edges']]
  for s in d['solutions']:
   base=list(s)+edges; assert len(base)==10
   for pole in range(6):
    p=list(range(6));p[pole],p[5]=p[5],p[pole]
    NEW=[sum(1<<(perm_index(v,p)-1) for v in V if h>>(v-1)&1) for h in base]
    atlas.add(can(NEW))
 return sorted(atlas)
def groups(A):
 cov=[sum(h>>(v-1)&1 for h in A) for v in V];assert min(cov)==4;tight=sum(1<<(v-1)for v,d in zip(V,cov) if d==4)
 low=T&ALL5;return [T[((low&(ALL5^h))==0)&((low&(h&tight))==(h&tight))]for h in A]
def solve(G):
 # each group selects one real maximal hyperplane; x6=1 already installed
 d0=np.array([4]*31+[3]*32,dtype=np.int64);V=np.arange(63,dtype=np.uint64); nodes=0
 mats=[((g[:,None]>>V)&1).astype(np.uint8) for g in G]
 def go(Is,d):
  nonlocal nodes
  nodes+=1
  if d.max()==0:return []
  while True:
   if not Is:return None
   Is=[(i,v)for i,v in Is]
   if any(not len(v) for i,v in Is):return None
   B=[mats[i][v]for i,v in Is]
   supp=np.array([q.max(0)for q in B],dtype=np.uint8)
   avail=supp.sum(0).astype(np.int64)
   if (avail<d).any():return None
   tight=(avail==d)&(d>0);changed=False
   for k,(i,v) in enumerate(Is):
    need=tight&(supp[k]>0)
    if not need.any():continue
    mask=B[k][:,need].all(1)
    if not mask.all():Is[k]=(i,v[mask]);changed=True
   if changed:continue
   # Constant-weight exact capacity, then bias vertex scarcity
   for y in [(d>0).astype(np.int64),d, ((d>0)*(24//(1+avail-d))).astype(np.int64)]:
    assert y.min()>=0 and y.max()<=1000
    Ws=[q@y for q in B]; maxima=[int(w.max()) for w in Ws]; total=sum(maxima); req=int(d@y);gap=total-req
    if gap<0:return None
    for k,((i,v),w,m) in enumerate(zip(Is,Ws,maxima)):
     keep=w>=m-gap
     if not keep.all():Is[k]=(i,v[keep]);changed=True
    if changed:break
   if changed:continue
   break
  k=min(range(len(Is)),key=lambda j:len(Is[j][1]));i,vs=Is[k];others=Is[:k]+Is[k+1:]
  for v in vs:
   sub=go(others,np.maximum(d-mats[i][v],0))
   if sub is not None:return [(i,int(G[i][v]))]+sub
  return None
 sol=go([(i,np.arange(len(g)))for i,g in enumerate(G)],d0);return sol,nodes
if __name__=='__main__':
 C=charts();print('S5 pointed 5D charts',len(C),flush=True)
 out=[]
 for i,a in enumerate(C):
  G=groups(a);sizes=list(map(len,G));sol,nn=solve(G)
  out.append({'base':a,'sizes':sizes,'nodes':nn,'witness':sol})
  print(i,'max group',max(sizes),'nodes',nn,'witness',sol,flush=True)
  if sol:
   print('WITNESS FOUND',sol,flush=True);break
 with open(root_out+'/lift5_results.json','w') as f:json.dump(out,f,separators=(',',':'))
