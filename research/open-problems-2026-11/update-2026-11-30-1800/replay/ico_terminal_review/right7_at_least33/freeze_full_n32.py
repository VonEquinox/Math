import collections,hashlib,json,pathlib
P=pathlib.Path('/tmp/root_m7_N32_full')
A=[x for x in json.load(open('/tmp/root_right_m7_atlas_fast.json'))if len(x['C'])==32]
B={tuple(x['C']):x['id']for x in json.load(open('/tmp/root_right_m7_atlas_prefilter.json'))if len(x['C'])==32}
assert len(A)==8112
def single(f):
 A0={}
 for l in f.read_text().splitlines():
  i,d,s,no,dim=l.split();assert d=='-1' and s=='X'
  A0[int(i)]=int(no),int(dim)
 return A0
prior=json.loads(pathlib.Path('ico_terminal_review/right7_at_least33/n32_terminal_matrix.json').read_text())
old={int(i):d for i,d in prior['idsAndReceipt'].items()};extra=single(pathlib.Path('/tmp/root_m7_extra71.out'))
assert len(old)==5325 and len(extra)==71 and not(old.keys()&extra.keys())
old.update(extra)
assert all(v in old for v in B.values())
N={int(i):j for i,j in json.loads((P/'representatives.json').read_text()).items()}
V={}
for f in P.glob('out[0-9]'):
 r=single(f);assert not(r.keys()&V.keys());V.update(r)
assert len(N)==2699 and len(V)==2680 and V.keys()==set(N.values())
rank3proofSHA=hashlib.sha256(pathlib.Path('/tmp/root_m7_native_audit/expected.json').read_bytes()).hexdigest()
assert len({x['id'] for x in A})==8112
by={x['id']:tuple(x['C'])for x in A}
direct={}
for x in A:
 k=x['id'];K=tuple(x['C'])
 if K in B:
  assert k not in N; direct[k]=['P',B[K]]
 else:
  assert k in N and K==by[N[k]]
  direct[k]=['U',N[k]]
assert collections.Counter(s for s,i in direct.values())=={'P':5413,'U':2699}
out=pathlib.Path('ico_terminal_review/right7_at_least33/full_n32_terminal_matrix.json')
data={'denominator':8112,'alreadyClosedPrefilterMatches':5413,'additionalShapes':2699,'distinctAdditional':2680,'additionalNodes':sum(a[0]for a in V.values()),'chartSources':{'fullAtlas':hashlib.sha256(pathlib.Path('/tmp/root_right_m7_atlas_fast.json').read_bytes()).hexdigest(),'prefilter':hashlib.sha256(pathlib.Path('/tmp/root_right_m7_atlas_prefilter.json').read_bytes()).hexdigest(),'nativeExactRank':rank3proofSHA},'fullRawIdToProof':direct,'postSieveExtra71':extra,'unfilteredCounterparts':V}
out.write_text(json.dumps(data,separators=(',',':'))+'\n')
print('8112 independently closed:',data['additionalNodes'],'extra nodes. SHA-256',hashlib.sha256(out.read_bytes()).hexdigest())
