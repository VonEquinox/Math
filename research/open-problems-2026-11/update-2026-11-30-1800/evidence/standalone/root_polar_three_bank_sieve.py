import sys,json,collections,itertools
G=json.load(open(sys.argv[1])); F=json.load(open('/tmp/root_m6_context_grids_cond.json')); S=json.load(open('/tmp/root_polar_double_bank_squares.json')); B=json.load(open('/tmp/root_polar_three_bank_cube.json'))
P={(x['i'],x['j']):x['d'] for x in S['roles']}
gone=[];pos=[];best=collections.Counter()
for s in F['witnesses']:
 i=int(s); z=G[i]; C=z['C'];D=z['R']['D'];v=z['R']['v'];off=0;g=[]; modes=[]; fail=False
 for d,t in zip(D,v):
  for b in [range(off,off+t),range(off+t,off+d)]:
   if len(b)>=2:g.append(1<<b[0])
  off+=d
 d=len(C)-32
 gF=lambda m:sum(t&m==m for t in C)-d
 for a,b,c in itertools.combinations(g,3):
  q=gF(a|b|c)
  if q<=0:continue
  mp=[gF(a),gF(b),gF(c)]
  qp=[gF(a|b),gF(a|c),gF(b|c)]
  W=[]
  if q<=1:
   for X in B['cubes']:
    I=[X[k] for k in ['i','j','k']];ds=dict(zip(I,X['deg']))
    for x,y,z in itertools.permutations(I):
     if all(w>=v for w,v in zip([ds[x],ds[y],ds[z]],mp)) and all(P[tuple(sorted(e))]>=v for e,v in zip([(x,y),(x,z),(y,z)],qp)):W.append((x,y,z))
  if not W:gone.append([i,[a,b,c],q,mp,qp]);fail=True;break
  modes.append([i,q,mp,qp,len(W)])
 if not fail:pos.extend(modes)
print(json.dumps(dict(gone=gone,pass_pos=pos)))
