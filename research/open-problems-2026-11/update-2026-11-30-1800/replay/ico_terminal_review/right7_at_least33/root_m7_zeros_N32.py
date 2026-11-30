import json,collections,pathlib
def frozen(p):return json.load(open(p))
A=frozen('/tmp/root_right_m7_atlas_prefilter.json')
Q=set(frozen('/tmp/root_m7_double_sieve.json')['ruled'])
S=frozen('ico_mining/ico_exact.json')['S']
Z=[sum(1<<i for i in range(32)if not any(S[i][j]))for j in range(30)]
assert len(set(Z))==30 and {z.bit_count()for z in Z}=={4}
T=lambda V:collections.Counter((x&y).bit_count() for i,x in enumerate(V)for y in V[:i])
T0=T(Z);assert max(T0)==2
# Every row has a representation with at most 5 raw coefficients. In comparing this
# existence-only relaxation, replacing a row never changes the fixed other factor.
U=[i for i in range(1,2048)if i.bit_count()<=5]
res={}
for R in A:
 i=R['id']; C=R['C']
 if i in Q or len(C)!=32:continue
 W=[sum(1<<j for j,c in enumerate(C)if c>>k&1)for k in range(11)]
 # Enumerate all row support masks, quotient out identical zero sets.
 M=[0]*2048; F=(1<<32)-1; Z2=set()
 for k in range(1,2048):
  a=k&-k;M[k]=M[k^a]|W[a.bit_length()-1]
 for u in U:
  if M[u].bit_count()==28:Z2.add(F^M[u])
 z=sorted(Z2); short=sum(1<<j for j,c in enumerate(C)if c.bit_count()<=3)
 freq=T(z);used=0
 for a in z:used|=a
 wrong=[]
 if len(z)<30:wrong.append('number of distinct 4-zero rows')
 if len(z)>0 and min(freq[k]-T0[k] for k in range(3))<0:wrong.append('pair intersection budget')
 if used!=F:wrong.append('facet incidence support')
 # An original facet belongs to exactly 3 or 5 zero rows (vertices) and every
 # pair of native facet rows has at most 2 common incident vertices.
 present=[sum(x>>j&1 for x in z)for j in range(32)]
 if min(present)<3 or sum(x>=5 for x in present)<12 or sum(x>=5 and (short>>j)&1 for j,x in enumerate(present))<4:wrong.append('facet degree or short pentagon budget')
 # 30 native hyperedges form an induced compatibility clique (no intersections >2).
 res[str(i)]={'edgeCount':len(z),'reason':wrong,'zeros':z}
print('scoped',len(res),'cut',sum(bool(x['reason'])for x in res.values()),'hist',collections.Counter(x['edgeCount'] for x in res.values()).most_common(30))
print('native codegrees',T0)
json.dump(res,open('/tmp/root_m7_zeros_N32.json','w'),separators=(',',':'))
