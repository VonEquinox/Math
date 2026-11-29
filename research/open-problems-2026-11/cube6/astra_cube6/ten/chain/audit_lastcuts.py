#!/usr/bin/env python3
"""Audit a partial or complete list of ten- or eleven-cut graph exclusions.
Default verifies interval hypotheses and orbit coverage, not the native enumeration.
--replay regenerates all native columns, rebuilds the solver, first runs genuine planted controls,
then redoes selected full signed 63-row trees. No cached candidate files are required.
"""
import argparse,csv,itertools,math,os,random,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from symmetry_geometry import rawrows
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument("--edges",nargs="+",type=int,default=[10,11]);ap.add_argument("--require-complete",action="store_true")
ap.add_argument("--ledger",type=Path,default=p/"progress_10_11.tsv");ap.add_argument("--replay",action="store_true")
ap.add_argument("--graphs",nargs="+",type=int);ap.add_argument("--jobs",type=int,default=1)
ap.add_argument("--force-raw",action="store_true");ap.add_argument("--cap",type=int,default=15000000)
a=ap.parse_args();assert set(a.edges)<={10,11}
with a.ledger.open()as f:
 rs=[]
 for r in csv.DictReader(f,delimiter="\t"):
  row=(int(r["id"]),int(r["mask"]),int(r["edges"]),int(r["nodes"]),tuple(map(int,r["order"])),r["solver"])
  g,m,e,n,o,sol=row;assert sol in("raw","indexed","fastbox") and sorted(o)==list(range(7)) and m.bit_count()==e and n>0
  rs.append(row)
assert len(rs)==len({r[0]for r in rs})==len({r[1]for r in rs})
V=[v for v in range(1,128)if v.bit_count()<=3];E=list(itertools.combinations(range(7),2));perms=list(itertools.permutations(range(7)))
pf=np.array([[1<<E.index(tuple(sorted((g[i],g[j]))))for i,j in E]for g in perms],dtype=np.uint32)
for k in a.edges:
 Z=set();members=[r for r in rs if r[2]==k]
 for _,m,*_ in members:
  orb=set(map(int,np.bitwise_or.reduce(pf[:,[j for j in range(21)if m>>j&1]],axis=1)));assert not Z.intersection(orb);Z.update(orb)
 print("orbit accounting",k,len(members),"of 148; labelled",len(Z),"of",math.comb(21,k),flush=True)
 if a.require_complete:assert len(members)==148 and len(Z)==math.comb(21,k)
rows=rawrows();body="".join(" ".join(map(str,r))+"\n"for r in rows)
gamma=lambda r:sum(1<<j for j,t in enumerate(r[2:9])if t%2)
directions=set(map(gamma,rows));assert len(directions)==42 and all(v.bit_count() in(4,6)for v in directions)
CH=[sum(1<<j for j,v in enumerate(V)if ((v>>i)^(v>>k))&1)for i,k in E]
for y in directions:
 zero=sum(1<<j for j,v in enumerate(V)if (v&y).bit_count()%2==0);assert zero.bit_count()==31
 assert {(h&zero).bit_count()for h in CH}=={16}
 assert max((r[-1]&zero).bit_count()for r in rows)<=12
 assert all(not(r[-1]&zero)for r in rows if gamma(r)==y)
for k in a.edges:assert 16*k+12*(22-k)<31*10
print("exact geometric check: all 42 odd supports have multiplicity <= 2 for p=10 or 11",flush=True)
if not a.replay:raise SystemExit
sel=[r for r in rs if r[2]in a.edges and (a.graphs is None or r[0]in a.graphs)];assert sel
with tempfile.TemporaryDirectory()as td:
 q=Path(td);ps=q/"par.cpp";ix=q/"index.cpp"
 subprocess.run([sys.executable,p/"make_parity_chain.py",ps],check=True);assert ps.read_bytes()==(p/"pcap.cpp").read_bytes()
 subprocess.run([sys.executable,p/"make_index_chain.py",ix,str(ps)],check=True);assert ix.read_bytes()==(p/"indexed.cpp").read_bytes()
 exes={}
 sources=[("raw",p/"chain.cpp"),("indexed",ix)]
 if any(r[-1]=="fastbox"for r in sel):
  fb=q/"fastbox.cpp";subprocess.run([sys.executable,p/"make_box_chain.py",fb,str(ix)],check=True);assert fb.read_bytes()==(p/"fastbox.cpp").read_bytes()
  sources.append(("fastbox",fb))
 for t,s in sources:
  out=q/t;subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17",s,"-o",out],check=True);exes[t]=out
 def solve(row,d,t):
  g,m,e,n,o,_=row;dat=" ".join(map(str,[g,e,25-e,len(rows),*o]))+"\n"+" ".join(map(str,d))+"\n"+body
  r=subprocess.run([exes[t],"/dev/stdin","6",str(a.cap),"-"],input=dat,text=True,capture_output=True,check=True)
  L=next(x for x in r.stdout.splitlines()if x.startswith("base "));return L,r.stdout
 for k in a.edges:
  row=next(r for r in rs if r[2]==k);rng=random.Random(8813+k);u=[j for j,r in enumerate(rows)if r[1]==60];rng.shuffle(u);group={};h=25-k
  for j in u:
   group.setdefault(gamma(rows[j]),j)
   if len(group)==h:break
  d=[sum(rows[j][-1]>>i&1 for j in group.values()) for i in range(63)]
  for t in exes:
   L,outs=solve(row,d,t);assert "WITNESS"in outs
   ids=list(map(int,outs.split("WITNESS")[-1].split()));assert len(ids)==h
   assert all(sum(rows[j][-1]>>i&1 for j in ids)>=v for i,v in enumerate(d))
   assert sum(rows[j][1]!=60 for j in ids)<=1
   print("planted positive",k,t,"directly verified on 63 rows",flush=True)
 def verify(row):
  g,m,e,n,o,t=row
  d=[max(0,10-sum(bool(CH[j]>>i&1)for j in range(21)if m>>j&1))for i in range(63)]
  mode="raw"if a.force_raw else t
  L,outs=solve(row,d,mode);assert "WITNESS"not in outs and "cap-open 0 buckets 0"in L,(g,L)
  v=int(L.split("visited ")[1].split(";")[0])
  print("full native tree",g,e,mode,"nodes",v,"prior nodes",n,flush=True)
 with ThreadPoolExecutor(a.jobs)as pool:list(pool.map(verify,sel))
 print("PASS full raw geometry replay on",len(sel),"selected graph classes.")

