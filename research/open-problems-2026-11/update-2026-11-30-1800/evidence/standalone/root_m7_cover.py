import collections,sys,json
G=json.load(open('/tmp/root_right_m7_atlas_prefilter.json'))
H=collections.defaultdict(list)
for z in G:
 d=z['R']['D'];v=z['R']['v'];off=[0]
 for n in d:off.append(off[-1]+n)
 _,h,sg=z['signs'];slot=[-1]*11;p=0;sig=[]
 for i in h:
  P=list(range(off[i],off[i]+v[i]))
  M=list(range(off[i]+v[i],off[i+1]))
  if sg[i]<0:P,M=M,P
  assert len(P)>=len(M)
  sig.append((len(P),len(M)))
  for a in P+M:slot[a]=p;p+=1
 Mask=lambda c:sum(1<<slot[j] for j in range(11)if c>>j&1)
 C=sum(1<<Mask(c)for c in z['C']);H[tuple(sig)].append((len(z['C']),C,z['id']))
anc={}
mh=collections.Counter();roll={}
for k,R in H.items():
 M=[];kk=0
 for l,b,i in sorted(R,reverse=True):
  hit=next((j for a,j in M if a&b==b),None)
  if hit is None:
   M.append((b,i));kk+=1
  else:anc[i]=hit
 mh[(len(R),kk)]+=1
 roll[str(k)]=[len(R),kk]
 print('',end='')
print('raw',len(G),'profiles',len(H),'removed',len(anc),'remaining',len(G)-len(anc),file=sys.stderr)
print(json.dumps({'parent':anc,'profiles':roll}))
