"""Fresh C++17/Python/NumPy replay; default is odd-order exclusion only, --involutions n also checks n swapped pairs."""
import argparse,os,subprocess,tempfile,sys
from pathlib import Path
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument("--all",action="store_true");ap.add_argument("--jobs",type=int,default=2);ap.add_argument("--involutions",type=int,choices=[1,2,3]);ap.add_argument("--nodes",type=int,default=12000000);a=ap.parse_args()
env=dict(os.environ,OPENBLAS_NUM_THREADS="1")
if a.all:
 assert a.involutions is None
 for k in [None,1,2,3]:
  cmd=[sys.executable,Path(__file__).resolve(),"--jobs",str(a.jobs),"--nodes",str(a.nodes)]
  if k is not None:cmd+=["--involutions",str(k)]
  subprocess.run(cmd,env=env,check=True)
 print("PASS every nonidentity seven-label symmetry excluded; if 25 planes exist their stabilized multiset has orbit 5040.")
 raise SystemExit
with tempfile.TemporaryDirectory()as td:
 d=Path(td);raw=d/"cycgroup.cpp";subprocess.run([sys.executable,p/"make_cyclic_chain.py",raw],check=True)
 assert raw.read_bytes()==(p/"cycgroup.cpp").read_bytes()
 if a.involutions is None:
  exe=d/"cycgroup";driver="cyclic_symmetry.py";arg=3 if a.involutions is None else 2
 else:
  base=d/"swgroup.cpp";subprocess.run([sys.executable,p/"make_swap_chain.py",base],check=True)
  assert base.read_bytes()==(p/"swgroup.cpp").read_bytes();raw=base;exe=d/"swgroup";driver="swap_symmetry.py";arg=a.involutions
  if a.involutions==1:
   f=d/"pairfirst.cpp";subprocess.run([sys.executable,p/"make_pairfirst_chain.py",f],check=True);assert f.read_bytes()==(p/"pairfirst.cpp").read_bytes()
   raw=f;exe=d/"pairfirst"
 subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17",raw,"-o",exe],check=True)
 if a.involutions is None:subprocess.run([sys.executable,p.parent/"c5fixed.py"],env=env,check=True)
 env["CUBESYM_EXE"]=str(exe)
 cmd=[sys.executable,p/driver,str(arg),str(a.nodes),str(a.jobs)]
 z=subprocess.Popen(cmd,env=env,text=True,stdout=subprocess.PIPE);lines=[]
 for line in z.stdout:
  print(line,end="",flush=True);lines.append(line)
 assert z.wait()==0
 rows=[line.split()for line in lines if line.startswith("case ")]
 assert rows and all(row[5]=="empty" and "cap-open 0 buckets 0" in " ".join(row)for row in rows)
 assert len(rows)=={None:30,1:264,2:180,3:82}[a.involutions]
 print("PASS all requested symmetries at n=6,k=10,25 planes were excluded by exhaustive raw replay.")

