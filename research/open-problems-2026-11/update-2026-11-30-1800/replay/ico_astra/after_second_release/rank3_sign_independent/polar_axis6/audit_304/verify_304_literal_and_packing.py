import argparse,json,itertools,collections,functools,time,ctypes
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('id',type=int);ap.add_argument('banks',type=int,default=2,nargs='?');ap.add_argument('--anchor',type=int,default=0);ap.add_argument('--second',type=int,default=-1);args=ap.parse_args()
B=Path('ico_astra/after_second_release/rank3_sign_independent/polar_axis6/exact_plane_stress_full');G=json.loads((B/'right7_m5_shapes.json').read_text())
z=G[args.id];C=z['C'];N=len(C);delta=N-32
md=json.loads((B/'polar_switch_meta.json').read_text())[str(args.id)]
bank=md['banks'][:args.banks];d=len(bank);assert d==args.banks and 2<=d<=3
A=json.loads((B/'polar_switch_centers.json').read_text())
P0=json.load(open('ico_mining/ico_exact.json'))['facets'];P=sum(1<<i for i,f in enumerate(P0)if len(f)==5)
SQ=json.load(open('/tmp/root_polar_all_center_squares_layouts.json'));sqsets={k:{sum(1<<j for j in a)for a in v}for k,v in SQ['layouts'].items()}
for q in A:q['wi']={b:a for a,b in enumerate(q['w'])if b>=0}
def pc(x):return x.bit_count()
def bit(x,j):return x>>j&1
mask_all=(1<<32)-1
mask=[(1<<m['p'])|(1<<m['q'])for m in bank]
assert len(set(x for j in mask for x in range(11)if bit(j,x)))==2*d
union=sum(mask);D0={}
def verts(k):return [q for q in range(1<<d)if q&k==q]
for c in C:
 typ=sum(1<<i for i,m in enumerate(mask)if c&m);card=pc(c)<=3
 sw=sum(1<<i for i,m in enumerate(bank)if c>>m['q']&1)
 D0.setdefault((c&~union,typ,card),set()).add(sw)
assert all(v==set(verts(typ))for (_,typ,_),v in D0.items())
classes=collections.Counter((t,p)for _,t,p in D0)
def comp(typ,active,sh):
 todo=set(active);out=[]
 while todo:
  q=todo.pop();Q=[q]
  for x in Q:
   for j in range(d):
    y=x^(1<<j)
    if y in todo:todo.remove(y);Q.append(y)
  out.append((typ,sum(1<<y for y in Q),sh))
 return tuple(sorted(out))
def profiles(typ,sh,n):
 V=verts(typ);opt=[(len(V)-len(q),comp(typ,q,sh))for k in range(len(V)+1)for q in itertools.combinations(V,k)]
 out=set()
 # Multiset of patterns across indistinguishable blocks of same bank presence/shortness.
 def rec(k,last,om,C0):
  if not k:
   out.add((om,tuple(sorted(C0))));return
  for i in range(last,len(opt)):
   o,C1=opt[i]
   if o+om<=delta:rec(k-1,i,o+om,C0+C1)
 rec(n,0,0,())
 return out

buf=(Path(__file__).with_name("canon_passed_profiles.dat")).read_bytes()
i=0;raw=[]
while i<len(buf):
 n=buf[i];i+=1;assert n%2==0 and n>0 and i+n<=len(buf)
 row=[]
 for j in range(i,i+n,2):
  q=(buf[j]<<8)|buf[j+1]
  row.append((q>>9,q&255,bool(q>>8&1)))
 raw.append(tuple(row));i+=n
assert len(raw)==327750
def properties(Q):
 short=sum(pc(m)for t,m,s in Q if s)
 if short<4:return None
 A0=[[0,0]for _ in range(d)];edges=[0]*d;sq=[[0]*d for _ in range(d)];ncube=0
 for t,m,sh in Q:
  for x in verts(t):
   if not bit(m,x):continue
   for i in range(d):
    if bit(t,i):A0[i][bit(x,i)]+=1
    if bit(t,i)and not bit(x,i)and bit(m,x^(1<<i)):edges[i]+=1
   for i,j in itertools.combinations(range(d),2):
    if any(bit(x,k) or not bit(t,k)for k in (i,j)):continue
    f=(1<<i)|(1<<j)
    if all(bit(m,x^u)for u in (0,1<<i,1<<j,f)):sq[i][j]+=1
   if m==255 and x==0: ncube+=1
 if any(x+y>24 or min(x,y)<2 for x,y in A0)or any(max(x)>4 for x in sq)or ncube>1:return None
 return (Q,edges,sq)
sc=[q for p in raw if(q:=properties(p))]
print('distinct omission profiles',len(raw),'simple passing',len(sc),flush=True)
def cap(J,s):
 for i,j in itertools.combinations(range(len(J)),2):
  key='|'.join(sorted([A[J[i]]['C'],A[J[j]]['C']]))
  if len(sqsets.get(key,()))<s[i][j]:return False
 return True
Cst=[m['K'] for m in bank]
if args.anchor>=0:Cst[0]=[Cst[0][args.anchor]]
poss=[]
for J in itertools.product(*Cst):
 if J[1] not in md['stabilizer'][str(J[0])]:continue
 if args.second>=0 and J[1]!=args.second:continue
 poss.append(J)
print('center modes',len(poss),flush=True)
TYPE=sorted({x for a,e,s in sc for x in a if x[0]!=0})
# Exact component embedding in known oriented chord mates. It is a
# relaxation because non-calibrated individual labels no longer tracked.
def embeddings(J):
 val=[A[u]for u in J];maps=[(q['w'],q['wi'])for q in val];yes=[q['F']for q in val]
 sf={(i,j):sqsets.get('|'.join(sorted([val[i]['C'],val[j]['C']])),set())for i,j in itertools.combinations(range(d),2)}
 def one(t,m,sh):
  H=[x for x in verts(t)if bit(m,x)]
  st=H[0]; ans=set()
  for root in range(32):
   xmap={st:root};cur=[st];good=True
   for u in cur:
    for j in range(d):
     v=u^(1<<j)
     if v not in H:continue
     row=maps[j][bit(u,j)];w=row[xmap[u]] if isinstance(row,list)else row.get(xmap[u],-1)
     if w<0 or (v in xmap and xmap[v]!=w):good=False;break
     if v not in xmap:xmap[v]=w;cur.append(v)
    if not good:break
   if not good or len(xmap)!=len(H) or len(set(xmap.values()))!=len(H):continue
   if not all(not bit(t,j)or bit(yes[j][bit(u,j)],w)for u,w in xmap.items()for j in range(d)):continue
   for (i,j),allow in sf.items():
    for u in H:
     if bit(u,i) or bit(u,j):continue
     v0=[u,u^(1<<i),u^(1<<j),u^(1<<i)^(1<<j)]
     if all(v in xmap for v in v0) and sum(1<<xmap[v]for v in v0)not in allow:good=False;break
    if not good:break
   if good:
    mm=sum(1<<k for k in xmap.values());ans.add((mm,pc(mm&P)if sh else 0))
  return sorted(ans,key=lambda q:(-q[1],q[0]))
 return {a:one(*a)for a in TYPE}
lib=ctypes.CDLL(str(Path(__file__).with_name('independent_cover.so')))
ii=ctypes.c_int;uu=ctypes.c_uint32
lib.make.argtypes=[ii,ctypes.POINTER(ii),ctypes.POINTER(uu),ctypes.POINTER(ii),uu]
lib.pack.argtypes=[ctypes.POINTER(ii),ii];lib.pack.restype=ii
ix={g:i for i,g in enumerate(TYPE)}
data=[]
for q,e,s in sc:
 counts=collections.Counter(t for t in q if t[0])
 n0=sum(t[0]==0 and t[2]for t in q)
 Y=[0]*len(TYPE)
 for t,k in counts.items():Y[ix[t]]=k
 data.append((counts,(ii*len(Y))(*Y),n0,e,s))
hits=[];chk=0;limit_count=0
for J in reversed(poss):
 cuts=[(r,x,p) for r,x,p,e,s in data if all(A[k]['n']>=b for k,b in zip(J,e))and cap(J,s)]
 if not cuts:continue
 G0=embeddings(J);lens=[len(G0[t])for t in TYPE]
 flat=[q for t in TYPE for q in G0[t]]
 lib.make(len(TYPE),(ii*len(TYPE))(*lens),(uu*len(flat))(*(a for a,b in flat)),(ii*len(flat))(*(b for a,b in flat)),P)
 for counts,R,freeP in reversed(cuts):
  if any(not G0[t]for t in counts):continue
  chk+=1;status=lib.pack(R,freeP)
  if status!=0:
   hits.append(J)
   if status<0:limit_count+=1
   break
print('finished',args.id,'tested',chk,'hits/count',len(hits),'of',len(poss),'limits',limit_count,'hits',hits)
Path('/tmp/euler_independent_literal_304_full_'+str(args.id)+'_'+str(d)+'_'+str(args.second)+'.json').write_text(json.dumps({'id':args.id,'banks':bank,'centers_survive':hits,'centers_full':len(poss),'profiles':len(sc),'checked':chk,'anchor':args.anchor,'limits':limit_count}))
