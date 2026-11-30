#!/usr/bin/env python3
"""Reconstruct anonymous native face-incidence CNFs and validate each DRAT independently."""
from pathlib import Path
import argparse,hashlib,concurrent.futures as ft,itertools,tempfile,subprocess
from collections import Counter
p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("type",type=int);p.add_argument("rank",type=int)
p.add_argument("--mod",type=int,default=1);p.add_argument("--res",type=int,default=0);p.add_argument("--limit",type=int,default=10);p.add_argument("--workers",type=int,default=3)
p.add_argument("--extra",type=int,default=0);p.add_argument("--from-id",type=int,default=0);p.add_argument("--upto-id",type=int);p.add_argument("--prior",action='append',default=[])
a=p.parse_args();D=Path(__file__).resolve().parent;R=D.parents[3]
ca=R/'ico_mining/external/Cadical/build/cadical';dr=Path('/tmp/euler_ico_triple_drattrim');enc=Path('/tmp/ico_d4_h7_d6_mandatory_nativecnf')
prior={int(s.split()[0]) for f in a.prior for s in Path(f).read_text().splitlines() if s and s[0].isdigit() and s.endswith("VERIFIED")}
L=[(i,p) for i,p in enumerate(Path(a.source).read_text().splitlines()) if i not in prior and i%a.mod==a.res and i>=a.from_id and (a.upto_id is None or i<=a.upto_id)]
def run(X):
 i,s=X
 with tempfile.TemporaryDirectory(prefix="ico_native_cxx_") as dst:
  dst=Path(dst);g=dst/'source';f=dst/'native.cnf';q=dst/'native.drat'
  g.write_text(s+"\n")
  z=subprocess.run([str(enc),str(a.type),str(a.rank),str(a.extra),g,f],capture_output=True,check=True)
  d=hashlib.sha256(f.read_bytes()).hexdigest()
  u=subprocess.run([ca,'-q','-t',str(a.limit),f,q],capture_output=True)
  if u.returncode==20:
   v=subprocess.run([dr,f,q],capture_output=True)
   assert v.returncode==0 and b"s VERIFIED" in v.stdout, v.stdout
   proofhash=hashlib.sha256(q.read_bytes()).hexdigest();status="VERIFIED"
  elif u.returncode==10:proofhash="-";status="RELAXED_SAT"
  else:proofhash="-";status="OPEN"
  return i,int(s.split()[0]),*map(int,z.stdout.split()),d,proofhash,status
if __name__=="__main__":
 c=Counter()
 with ft.ThreadPoolExecutor(a.workers) as exe:
  for f in ft.as_completed([exe.submit(run,t) for t in L]):
   v=f.result();c[v[-1]]+=1;print(*v,flush=True)
 print("TOTAL",len(L),dict(c),flush=True)

