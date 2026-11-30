from pathlib import Path
import json
P=Path(__file__).resolve().parent
Q=json.loads((P/'t10_three_same_sign_W26_abstract.json').read_text())
assert len(Q)==132
X=[]
for t,n,W1,W2,W3,W4,*L in sorted(Q):
    w=(W1,W2,W3,W4)
    aa=tuple(sum(1<<j for j,s in enumerate(w)if s>>i&1)for i in range(10))
    h=[15]*n
    for k,q in enumerate(L):
        for i in range(10):
            if q>>i&1:h[k]&=aa[i]
    s=[sum(bool(z>>i&1)for z in h)for i in range(4)]
    assert (t,n)==(2,25) and s[:2]==[3,3] and s[2]>=1 and s[3]>=2
    X.append((t,n,aa,L,h,s,[26]))
for k in (0,1):
    (P/f't10_three_same_sign_W26_stage{k}.json').write_text(json.dumps(X,separators=(',',':'))+'\n')
