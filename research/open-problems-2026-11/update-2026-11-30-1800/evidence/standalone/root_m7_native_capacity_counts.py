import json,itertools,collections,pathlib
D='ico_astra/after_second_release/rank3_sign_independent/polar_axis6/exact_plane_stress_full/'
A={x['C']:(x['n'],(x['F'][0]|x['F'][1]).bit_count(),min(z.bit_count()for z in x['F']))for x in json.load(open(D+'polar_switch_centers.json'))}
Q=json.load(open('/tmp/root_polar_all_center_squares_cap.json'))['cap']
S1=list(set(A.values()))
S2={k:set()for k in range(1,5)}
for key,cap in Q.items():
 a,b=key.split('|');X,Y=A[a],A[b]
 for k in range(1,cap+1):S2[k].update([(X,Y),(Y,X)])
def le(a,b):return all(x<=y for x,y in zip(a,b))
def maximum(U):
 return [i for i in U if not any(i!=j and le(i,j)for j in U)]
S1=maximum(S1);S3={k:maximum({a+b for a,b in v})for k,v in S2.items()}
print('exact frontier vector counts',len(S1),{k:len(x)for k,x in S3.items()})
G=json.load(open('/tmp/root_right_m7_atlas_prefilter.json'));old=set(json.load(open('/tmp/root_m7_double_sieve.json'))['ruled'])
out={};stats=collections.Counter()
for obj in G:
 i=obj['id']
 if i in old:continue
 D=obj['R']['D'];v=obj['R']['v'];C=obj['C'];d=len(C)-32;off=0;B=[]
 for n,k in zip(D,v):
  B.extend([tuple(g)for g in [range(off,off+k),range(off+k,off+n)]if len(g)>=2])
  off+=n
 E=[]
 for T in B:
  p=1<<T[0];m=sum(c&p!=0 for c in C);q=max(m-d,0);r=max(2*m-d,0)
  E.append((T,p,m,(q,r,q)))
 good=True
 for T,p,m,req in E:
  if req[0]>=3 and not any(le(req,x)for x in S1):
   out[str(i)]=['one',T,req];stats['one']+=1;good=False;break
 if not good:continue
 for (T,p,m,x),(W,z,k,y)in itertools.combinations(E,2):
  q=sum(bool(c&p)and bool(c&z)for c in C)-d
  if q<1:continue
  if q>4:raise ValueError('prior q5 stage')
  if q==1 and min(x[0],y[0])<3:continue # atlas omits degree2 centers
  if not any(le(x+y,w)for w in S3[q]):
   out[str(i)]=['two',T,W,x,y,q];stats['two']+=1;break
print('profiles in',len(G)-len(old),'capacity reject',len(out),dict(stats),'remaining',len(G)-len(old)-len(out))
json.dump(out,open('/tmp/root_m7_native_capacity_sieve.json','w'))
