import sys
from pathlib import Path
a=sys.argv[1:]
h,l=a[:2]
j=a.index("--")
def run(data, logs, kind):
    rows=[list(map(int,s.split())) for s in Path(data).read_text().splitlines()]
    size,label,livecol=(204,7753,3) if kind==0 else (1711,108019,5)
    assert len(rows)==size
    seen=set(); total=0
    for f in logs:
        out=Path(f).read_text().splitlines()
        subtotal=0
        for raw in out[:-1]:
            v=list(map(int,raw.split())); i,host,mu=v[:3]
            assert i not in seen and 0<=i<size
            assert (host,mu)==tuple(rows[i][:2])
            assert v[livecol]==0
            seen.add(i)
            subtotal+=mu
        assert out[-1]==f"TOTAL L={subtotal} live=0"
        total+=subtotal
    assert seen==set(range(size)) and total==label
    print(f"{'rank 7' if kind==0 else 'rank 3–6'}: {size} complete representatives, {label} labelled hosts, 0 feasible")
run(h,a[2:j],0)
run(l,a[j+1:],1)
