import json,pathlib,sys
N=json.load(open('ico_mining/ico_exact.json'))['S']
P=sum(1<<i for i,r in enumerate(N) if sum(not any(x)for x in r)==5)
Z=[sum(1<<i for i in range(32)if not any(N[i][j]))for j in range(30)]
D={x['id']:x['C'] for x in json.load(open('/tmp/root_right_m7_atlas_prefilter.json'))}
previous=set()
for fn in ('/tmp/root_m7_3banks_*/result.log','/tmp/root_right_m7_lowgap_first28/geometry.log'):
 for p in pathlib.Path('/').glob(fn[1:]):
  previous.update(x['id'] for ln in p.read_text().splitlines() if ln.endswith('}') and (x:=json.loads(ln))['closed'])
A=json.load(open('/tmp/root_m7_zeros_N32.json'))
L=[]
for i,z in A.items():
 i=int(i)
 if z['reason'] or i in previous:continue
 short=sum(1<<k for k,c in enumerate(D[i]) if c.bit_count()<=3)
 L.append((len(z['zeros']),i,(i,short,len(z['zeros']),*z['zeros'])))
L.sort()
n=int(sys.argv[1]);r=int(sys.argv[2])
print(P,*Z)
for _,_,r0 in L[r::n]:print(*r0)
