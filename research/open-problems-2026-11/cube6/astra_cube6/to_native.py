from hirows import *
def export(k):
 with open(path/'lower-instances.txt','w') as o:
  for id in [0,6,11,12,13,15,16,14]:
   tar=W@target(k,P[id][0])
   for i,line in enumerate(open(path/f'hi-{k}-{id}.jsonl')):
    cols=tuple(json.loads(line));d=(F[:,cols].sum(1)-tar)
    assert np.all(d[P4+P2]%8==0)
    # conventional lexicographic order of 7-point triples instead of lexicographic complements
    val={tuple(sorted(set(I)-set(T[t]))):d[t]//8 for t in P4}
    o.write(' '.join(map(str,[id,i]+[int(val[e]) for e in combinations(I,3)]+list(d[P2]//8)))+'\n')
if __name__=='__main__':export(31)
