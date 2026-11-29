from to_native import *
import subprocess
def test(c,k,id):
 cert=json.loads((path/c).read_text());pairs=[(B.index(tuple(map(int,b))),v) for b,v in cert.items()]
 high=tuple(j for j,v in pairs if typeb[j] in [0,1,2,4] for _ in range(v));allx=np.zeros(462,int)
 for j,v in pairs:allx[j]=v
 y=A@allx;tW=W@y;d=(F[:,high].sum(1)-tW) if high else -tW
 assert np.all(d[P4+P2]%8==0);lo=-F[np.ix_(P4+P2,[j for j,v in pairs if typeb[j] in [3,5,6]])]//8
 assert np.all(lo@np.array([v for j,v in pairs if typeb[j] in [3,5,6]])==d[P4+P2]//8)
 val={tuple(sorted(set(I)-set(T[t]))):d[t]//8 for t in P4};fn=path/f'control-{k}.txt';fn.write_text(' '.join(map(str,[id,1]+[int(val[e]) for e in combinations(I,3)]+list(d[P2]//8)))+'\n')
if __name__=='__main__':
 for c,k in [('cert-51-0.json',51),('cover-20-49-cyclic.json',20),('cover-11-28-cyclic.json',11),('cover-31-77-cyclic.json',31)]:
  test(c,k,0)
