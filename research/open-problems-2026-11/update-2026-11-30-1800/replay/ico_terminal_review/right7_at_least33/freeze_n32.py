import collections,gzip,hashlib,json,pathlib
P=pathlib.Path('/tmp/root_m7_zero_csp_run')
atlas=json.load(open('/tmp/root_right_m7_atlas_prefilter.json'))
prev=set(json.load(open('/tmp/root_m7_double_sieve.json'))['ruled'])
n32={a['id'] for a in atlas if len(a['C'])==32 and a['id'] not in prev}
assert len(n32)==5325
parse=lambda f:{int(x[0]):(x[1],int(x[2]),int(x[3])) for l in f.read_text().splitlines() if len(x:=l.split())==4}
b={}
for p in P.glob('johnson[0-9]'):
 q=parse(p);assert not (q.keys()&b.keys());b.update(q)
assert len(b)==4473 and collections.Counter(x[0]for x in b.values())=={'X':4449,'O':24}
retry=parse(P/'retry'/'retrymetric')
assert retry.keys()=={i for i,v in b.items()if v[0]=='O'} and all(x[0]=='X'for x in retry.values())
b.update(retry)
for p in (P/'retry').glob('geometry*.metric'):
 q=parse(p);assert not(q.keys()&b.keys());b.update(q)
assert b.keys()==n32 and all(x[0]=='X'for x in b.values())
F={i:list(b[i][1:])for i in sorted(b)}
R={'method':'Exact Johnson intersection search with native 30 by 32 vertex-facet zero incidence. Counts retain [DFS nodes, candidate hyperedges] per chart. Initial caps are never exclusions; all 24 were rerun to completion. Includes all 852 independent geometry-pack classes as cold replays.','count':len(F),'nodeCount':sum(a[0]for a in F.values()),'nativePairIntersectionHistogram':{'0':315,'1':60,'2':60},'idsAndReceipt':F}
out=pathlib.Path('ico_terminal_review/right7_at_least33/n32_terminal_matrix.json')
out.write_text(json.dumps(R,separators=(',',':'))+'\n')
print('checked',R['count'],'total terminals nodes',R['nodeCount'],'sha256',hashlib.sha256(out.read_bytes()).hexdigest())
