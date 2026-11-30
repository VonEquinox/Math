from pathlib import Path
import argparse
import collections
import hashlib
import json
import subprocess
import tempfile

P = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description="Replay all icosidodecahedron right-rank-7 seven-axis N=32 support exclusions.")
parser.add_argument("atlas", type=Path, help="33,424-chart exact seven-axis atlas JSON before native geometric reductions")
parser.add_argument("exact_slack", type=Path, help="Original 32 by 30 slack matrix over Z[phi], stored as coefficient pairs")
parser.add_argument("--cap", type=int, default=2_000_000, help="A hit is unresolved, never excluded")
args = parser.parse_args()
atlas = json.loads(args.atlas.read_text())
assert len(atlas) == 33424
family = [x for x in atlas if len(x["C"]) == 32]
assert len(family) == 8112
S = json.loads(args.exact_slack.read_text())["S"]
assert len(S) == 32 and all(len(a) == 30 for a in S)
Z = [sum(1 << h for h in range(32) if not any(S[h][j])) for j in range(30)]
assert len(set(Z)) == 30 and all(v.bit_count() == 4 for v in Z)
assert collections.Counter((v&w).bit_count() for i,v in enumerate(Z) for w in Z[:i]) == {0:315,1:60,2:60}
rep = {}
for q in family:
    C = tuple(q["C"])
    assert C == tuple(sorted(set(C))) and all(2 <= s.bit_count() <= 4 for s in C)
    rep.setdefault(C, q["id"])
assert len(rep) == 8073
s = " ".join(map(str, Z)) + "\n"
s += "\n".join(" ".join(map(str,(i,-1,*C))) for C,i in rep.items()) + "\n"
with tempfile.TemporaryDirectory(prefix="native_zero_metric_") as scratch:
    exe = str(Path(scratch)/"zero_metric")
    subprocess.run(["g++","-std=c++17","-O3",str(P/"root_m7_single_mode_metric.cpp"),"-o",exe],check=True)
    run = subprocess.run([exe,str(args.cap)],input=s,text=True,capture_output=True,check=True).stdout
cert = {}
for line in run.splitlines():
    i,d,status,n,sz = line.split()
    i = int(i)
    assert d == "-1" and i not in cert
    cert[i] = status,int(n),int(sz)
assert set(cert) == set(rep.values())
missing = [x["id"] for x in family if cert[rep[tuple(x["C"])]][0] != "X"]
assert not missing, f"{len(missing)} nonterminal charts; first IDs {missing[:10]}"
print("PASS 8112 original charts / 8073 unique signatures; all terminal")
print("Solver text SHA-256",hashlib.sha256(run.encode()).hexdigest())
