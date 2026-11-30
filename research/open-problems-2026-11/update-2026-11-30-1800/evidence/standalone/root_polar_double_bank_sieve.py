import sys,json,itertools,collections
G=json.load(open(sys.argv[1])); F=json.load(open('/tmp/root_m6_context_grids_cond.json')); S=json.load(open('/tmp/root_polar_double_bank_squares.json'))
gone=[]; info=[]; limits=collections.Counter()
for s in F['witnesses']:
 o=G[int(s)];C=o['C']; D=o['R']['D'];v=o['R']['v'];N=len(C);d=N-32;r=0;pairs=[]
 for i,t in zip(D,v):
  for p in [list(range(r,r+t)),list(range(r+t,r+i))]:
   if len(p)>=2:pairs.append(p)
  r+=i
 rem=True
 for A,B in itertools.combinations(pairs,2):
  a,b=(1<<A[0]),(1<<B[0])
  q=sum(bool(c&a) and bool(c&b) for c in C)-d
  if q<2:continue
  m=sum(bool(c&a) for c in C)-d;n=sum(bool(c&b)for c in C)-d
  matches=[R for R in S['roles'] if R['d']>=q and min(R['ni'],R['nj'])>=min(m,n) and max(R['ni'],R['nj'])>=max(m,n)]
  if not matches:gone.append([int(s),A,B,m,n,q]);rem=False;break
  info.append([int(s),A,B,m,n,q,len(matches)]);limits[q]+=1
print(json.dumps(dict(gone=gone,comparisons=info,hist=limits)))
