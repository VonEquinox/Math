import sys,json,itertools,collections
G=json.load(open(sys.argv[1])); F=json.load(open('/tmp/root_m6_context_grids_cond.json')); S=json.load(open('/tmp/root_polar_double_bank_squares.json')); K=json.load(open('/tmp/root_polar_double_bank_sieve.json'))
Q={2:[],3:[],4:[]}
rank={}
for r in S['roles']:
 i,j,d,ni,nj=(r[k]for k in ('i','j','d','ni','nj')); rank[i]=ni;rank[j]=nj
 for t in Q:
  if d>=t:Q[t].append((i,j))
ruled={q[0]for q in K['gone']}
gone=[];witness={}
for s in F['witnesses']:
 s=int(s)
 if s in ruled:continue
 o=G[s];C=o['C']; D=o['R']['D'];v=o['R']['v'];N=len(C);d=N-32;r=0;pairs=[]
 for i,t in zip(D,v):
  for p in [list(range(r,r+t)),list(range(r+t,r+i))]:
   if len(p)>=2:pairs.append(p)
  r+=i
 edges={}
 weights={}
 for x,y in itertools.combinations(range(len(pairs)),2):
  A,B=pairs[x],pairs[y]
  a,b=(1<<A[0]),(1<<B[0])
  q=sum(bool(c&a) and bool(c&b) for c in C)-d
  if q<2:continue
  if q>4:raise ValueError('single filter failed')
  w=lambda a:sum(bool(c&a) for c in C)-d
  wx,wy=w(a),w(b)
  edges[x,y]={i:[] for i in rank}
  for i,j in Q[q]:
   for a,b in [(i,j),(j,i)]:
    if rank[a]>=wx and rank[b]>=wy:edges[x,y][a].append(b)
  weights[x,y]=(wx,wy,q)
 nodes=sorted(set(itertools.chain.from_iterable(edges)),key=lambda x:-sum(x in e for e in edges))
 rev={}
 for (x,y),terms in edges.items():
  M={i:set()for i in rank}
  for i,jj in terms.items():
   for j in jj:M[j].add(i)
  rev[y,x]=M
  rev[x,y]={i:set(jj)for i,jj in terms.items()}
 def prun(r):
  change=True
  while change:
   change=False
   for (x,y),m in rev.items():
    H={a for a in r[x] if m[a]&r[y]}
    if not H:return None
    if H!=r[x]:r[x]=H;change=True
  return r
 def dfs(r):
  r=prun(r)
  if r is None:return None
  if all(len(d)==1 for d in r.values()):return {x:next(iter(d))for x,d in r.items()}
  x=min((a for a in r if len(r[a])>1),key=lambda x:len(r[x]))
  for a in sorted(r[x]):
   q=dfs(r|{x:{a}})
   if q is not None:return q
  return None
 D=[*rank]
 w=dfs({x:set(D)for x in nodes})
 if w is None:gone.append([s,pairs,[(x,y,*weights[x,y])for x,y in weights]])
 else:witness[s]=w
print(json.dumps({'gone':gone,'witness':witness}))
print(len(gone),len(witness),file=sys.stderr)
