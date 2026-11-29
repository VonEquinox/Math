"""Verify that the ledger covers every labelled high-cut graph. Optionally replay original 63-point exclusion.
Default: only orbit/dedup proof; --replay runs the complete native proof on selected edge classes.
Dependencies: Python 3.10+, NumPy, C++17. No cached graph or coefficient files are inputs.
"""
import argparse,csv,itertools,math,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
arg=argparse.ArgumentParser()
arg.add_argument("--replay",action="store_true")
arg.add_argument("--edges",type=int,nargs="+",default=list(range(12,22)))
arg.add_argument("--graphs",type=int,nargs="*")
arg.add_argument("--jobs",type=int,default=1)
arg.add_argument("--cap",type=int,default=10000000)
aa=arg.parse_args()
E=list(itertools.combinations(range(7),2))
V=[v for v in range(1,128)if v.bit_count()<=3]
with (p/"highcuts_ledger.tsv").open()as f:ledger=[{k:int(v)for k,v in row.items()}for row in csv.DictReader(f,delimiter="\t")]
assert len(ledger)==146 and len({r["id"]for r in ledger})==146
with (p/"thirteen_ledger.tsv").open()as f:
    for row in csv.DictReader(f,delimiter="\t"):
        order=tuple(map(int,row.pop("order")));assert sorted(order)==list(range(7))
        ledger.append({**{k:int(v)for k,v in row.items()},"order":order})
assert len(ledger)==243 and len({r["id"]for r in ledger})==243
with (p/"twelve_ledger.tsv").open()as f:
    for row in csv.DictReader(f,delimiter="\t"):
        order=tuple(map(int,row.pop("order")));assert sorted(order)==list(range(7))
        ledger.append({**{k:int(v)for k,v in row.items()},"order":order})
assert len(ledger)==374 and len({r["id"]for r in ledger})==374
prm=list(itertools.permutations(range(7)))
maskframes=np.array([[1<<E.index(tuple(sorted((s[i],s[j]))))for i,j in E]for s in prm],dtype=np.uint32)
for e in range(12,22):
    rows=[r for r in ledger if r["edges"]==e];allm=set()
    for r in rows:
        m=r["mask"];assert m.bit_count()==e and r["complete_native_nodes"]>0
        orb=set(map(int,np.bitwise_or.reduce(maskframes[:,[j for j in range(21)if m>>j&1]],axis=1)))
        assert not allm.intersection(orb)
        allm.update(orb)
    assert len(allm)==math.comb(21,e)
    print("PASS distinct graph orbits",e,len(rows),"labelled",len(allm))
if not aa.replay:raise SystemExit
SHAPES=[(60,(-4,1,1,1,1,1,1)),(60,(-3,0,1,1,1,1,1)),(60,(-2,-1,1,1,1,1,1)),
(60,(-2,0,0,1,1,1,1)),(60,(-1,-1,0,1,1,1,1)),(60,(-1,0,0,0,1,1,1)),
(48,(-3,-1,1,1,1,1,2)),(48,(-2,-2,1,1,1,1,2)),(46,(-3,-2,1,1,1,1,3)),
(45,(-2,-1,0,1,1,1,2)),(45,(-1,-1,-1,1,1,1,2))]
A=[]
for w,shape in SHAPES:
    for a in sorted(set(itertools.permutations(shape))):
        h=sum(1<<j for j,v in enumerate(V)if sum(a[i]for i in range(7)if v>>i&1)==1)
        assert sum((10,2,1)[v.bit_count()-1]for j,v in enumerate(V)if h>>j&1)==w
        A.append((len(A),w,*a,h))
assert len(A)==len({t[-1]for t in A})==1946
body="".join(" ".join(map(str,row))+"\n"for row in A)
prefix=[[sum(1<<j for j in s[:i])for i in range(1,7)]for s in prm]
classes=[]
for m in range(128):
    c={}
    for i,v in enumerate(V):c.setdefault((v.bit_count(),v&m),[]).append(i)
    classes.append(list(c.values()))
def verify(row):
    g,e,m=row["id"],row["edges"],row["mask"]
    d=[max(0,10-sum(((v>>i)^(v>>j))&1 for t,(i,j)in enumerate(E)if m>>t&1))for v in V]
    sc=[sum(Fraction(sum(d[i]for i in grup)**2,len(grup))for grup in sets)for sets in classes]
    j=max(range(len(prm)),key=lambda i:tuple(sc[c]for c in prefix[i]))
    o=row.get("order",prm[j]);data=" ".join(map(str,[g,e,25-e,len(A),*o]))+"\n"+" ".join(map(str,d))+"\n"+body
    z=subprocess.run([exe,"/dev/stdin","6",str(aa.cap),"-"],input=data,text=True,capture_output=True,check=True)
    if "WITNESS"in z.stdout:raise AssertionError(("genuine candidate",g,z.stdout[-500:]))
    if "cap-open 0 buckets 0"not in z.stdout:raise AssertionError(("unresolved at limit",g,z.stdout[-500:]))
    print("FULL NATIVE PASS",g,e,z.stdout.splitlines()[-1],flush=True)
with tempfile.TemporaryDirectory()as td:
    exe=Path(td)/"solver"
    subprocess.run(["c++","-std=c++17","-O3",p/"chain.cpp","-o",exe],check=True)
    rs=[r for r in ledger if r["edges"]in aa.edges and (aa.graphs is None or r["id"]in aa.graphs)]
    assert rs
    with ThreadPoolExecutor(aa.jobs)as ex:list(ex.map(verify,rs))
    print("Complete replay: every selected cut graph excluded",len(rs))

