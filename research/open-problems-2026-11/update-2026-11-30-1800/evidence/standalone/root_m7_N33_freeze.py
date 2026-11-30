import pathlib,json,collections,hashlib,sys
P=pathlib.Path('/tmp');D=P/'root_m7_N33_johnson';R=P/'root_right_m7_support_iso.out'
def lines(p):
 t=p.read_text();return t[:t.rfind('\n')].splitlines()
I={}
for s in lines(R):
 r=list(map(int,s.split()));assert len(r) in (4,15)
 i,d,j,e=r[:4];I[i,d]=j,e
assert len(I)==108075
assert len(set(I.values()))==57220
all_ids={i for i,d in I};assert len(all_ids)==3275
M=set();mtests=collections.Counter();maxt=0
for p in D.glob('modeout*'):
 for l in lines(p):
  i,d,s,n,z=l.split()
  mtests[s]+=1
  if s=='X':M.add(I[int(i),int(d)]);maxt=max(maxt,int(n))
split=collections.Counter();G=set();rawG=collections.Counter()
for p in D.glob('split[0-9]'):
 for l in lines(p):
  a=l.split();s=a[1];split[s]+=1
  if s=='S':continue
  n=int(a[3]);oo={int(d)for d in a[5:]};assert n+len(oo)==33
  i=int(a[0])
  for d in set(range(33))-oo:M.add(I[i,d])
for p in P.glob('root_m7_N33_B[34]_*/result.log'):
 for l in lines(p):
  a=json.loads(l);rawG[a['closed']]+=1
  if a['closed']:G.add(a['id'])
H={i for i in all_ids if all(I[i,d] in M for d in range(33))}
assert G<=all_ids
result={'verified':len(H|G),'denominator':len(all_ids),'onlySupport':len(H-G),'onlyGeometry':len(G-H),'both':len(G&H),'supportModeExactDistinct':len(M),'supportModeDistinctTotal':57220,'highCapModeAttempts':mtests,'highCapMaxTerminalNodes':maxt,'allOmitClassicAttempts':split,'geometryAttempts':rawG,'supportTerminalIDs':sorted(H),'geometryTerminalIDs':sorted(G),'geometryOrSupportIDs':sorted(H|G),'isoMappingHash':hashlib.sha256(R.read_bytes()).hexdigest()}
json.dump(result,open(sys.argv[1] if len(sys.argv)>1 else D/'freeze.json','w'),separators=(',',':'))
print(json.dumps({k:v for k,v in result.items() if not k.endswith('IDs')},separators=(',',':')))
