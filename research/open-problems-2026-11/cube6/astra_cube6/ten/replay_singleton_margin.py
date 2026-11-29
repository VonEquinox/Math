"""All configurations with concentrated excess on short singleton cuts. Variant simple/strong toggles joint codegree parity.
The normative cutoff is selected by input ns: no label symmetry of the cover is assumed.
"""
import os,sys,subprocess,tempfile,re,argparse
from pathlib import Path
from itertools import permutations
P=Path(__file__).resolve().parent
ROOT=P.parent.parent if (P.parent.parent/"astra_max_plane").exists() else Path.cwd()
p=ROOT/"astra_max_plane"/"k10"
ap=argparse.ArgumentParser();ap.add_argument("family",choices=["pure3","pure2","mixed0","mixed1","mixed2","mixed3","mixed4"]);ap.add_argument("method",choices=["simple","parity"]);ap.add_argument("--dir");a=ap.parse_args()
spec=[(15,(-2,-1,0,1,1,1,2)),(15,(-1,-1,-1,1,1,1,2)),(16,(-3,-2,1,1,1,1,3)),(18,(-3,-1,1,1,1,1,2)),(18,(-2,-2,1,1,1,1,2))]
if a.family.startswith("pure"):ns=int(a.family[4]);B=30;family="30 0\n"
else:
 ns=1;B,shape=spec[int(a.family[5:])];family=" ".join(map(str,[B,1,1,*shape]))+"\n"
src=(p/("fixed_capacity.cpp"if a.method=="simple"else"fixed_parity.cpp")).read_text()
needle="for(int ns=0;10*ns<=budget;ns++)"
assert src.count(needle)==1
src=src.replace(needle,f"for(int ns={ns};ns<={ns}&&10*ns<=budget;ns++)")
src=src.replace('#include "../one_nonunit_high.cpp"',f'#include "{p.parent/"one_nonunit_high.cpp"}"')
def work(d):
 q=d/"high.cpp";q.write_text(src);ex=d/"high";lo=d/"low";infile=d/"single.in";infile.write_text(family)
 subprocess.run(["c++","-std=c++17","-O3",q,"-o",ex],check=True)
 subprocess.run(["c++","-std=c++17","-O3",p.parent/"q22_low_check.cpp","-o",lo],check=True)
 print("SINGLETON",a.family,a.method,"budget",B,"mass-singletons",ns,flush=True)
 pre=d/"cases";z=subprocess.run([ex,infile,pre],check=True,text=True,capture_output=True);print("\n".join(l for l in z.stdout.splitlines()if l.startswith("family=")),flush=True)
 Q=d/"cases-lower";rs=subprocess.run([lo,Q],check=True,text=True,capture_output=True);print(rs.stdout,flush=True,end="");(d/"stats.txt").write_text("\n".join(l for l in z.stdout.splitlines()if l.startswith("family="))+"\n"+rs.stdout)
 assert sum(1 for l in Q.open())==sum(1 for l in (d/"cases-high").open())
 if not rs.stdout.strip().endswith("pass_second_Walsh_mod4=0"):
  exact=d/"complete";subprocess.run(["c++","-std=c++17","-O3",ROOT/"astra_cube6"/"lower_exact.cpp","-o",exact],check=True)
  v=subprocess.run([exact,Q],capture_output=True,text=True,check=True);print(v.stdout,flush=True,end="")
if a.dir:
 d=Path(a.dir);d.mkdir(parents=True,exist_ok=True);work(d)
else:
 with tempfile.TemporaryDirectory()as tmp:work(Path(tmp))

