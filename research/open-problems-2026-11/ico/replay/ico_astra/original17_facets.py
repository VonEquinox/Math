from original_four_nineteen_witness import h,Q,ker,sign,mul,neg,sumq,O,encode,ref,combinations,json
def facets(H):
 F={};I=set(range(len(H)))
 for J in combinations(I,4):
  k=ker([H[j]for j in J])
  if len(k)!=1:continue
  s=[sumq(mul(a,b)for a,b in zip(k[0],x))for x in H];sg=set(map(sign,s))
  if 1 in sg and -1 in sg:continue
  assert sg!={0};u=k[0]
  if -1 in sg:u=tuple(map(neg,u));s=list(map(neg,s))
  m=sum(1<<i for i,a in enumerate(s)if a==O);F[m]=s
 for i,x in enumerate(H):
  zero=[m for m in F if m>>i&1];v=set(range(len(H)))
  for m in zero:v&={j for j in I if m>>j&1}
  assert v=={i}
 out=dict(masks=list(sorted(F)),S=[encode(F[m])for m in sorted(F)])
 (h/'original_seventeen_facets.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('PASS exact genuine vertex proof via independently rebuilt facets: all 17 are extreme, four-dimensional outer with',len(F),'facets',flush=True)

raw=json.loads((h/'original_17_vertices_witness.json').read_text());v=[[tuple(map(Q,x))for x in r]for r in raw['source_columns']];ix=ref(v)[0];facets([[r[i]for i in ix]for r in v])
