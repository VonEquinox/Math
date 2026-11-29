"""Fresh end-to-end stages for the n=6,k=10 decision. Never declare the lower value if any graph class is still missing.
Use --stage upper or geometry for short checks; --stage full redoes ALL proof stages and can be expensive.
"""
import argparse,csv,itertools,json,math,os,subprocess,sys,tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path
P=Path(__file__).resolve().parent
R=P.parent.parent;C=P/"chain";A=R/"astra_max_plane";S=P.parent/"small"
ap=argparse.ArgumentParser();ap.add_argument("--stage",choices=["upper","geometry","nonunit","simple","smallcuts","highcuts","lastcuts","full"],default="upper")
ap.add_argument("--jobs",type=int,default=2);ap.add_argument("--work",type=Path);x=ap.parse_args()
env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
def cmd(args,wd=None,summary=False):
 p=subprocess.run(list(map(str,args)),cwd=wd,env=env,text=True,capture_output=summary,check=True)
 return p
def build(src,out):cmd([os.environ.get("CXX","c++"),"-O3","-std=c++17",src,"-o",out])
V=[v for v in range(1,128)if v.bit_count()<=3];w={v:(10,2,1)[v.bit_count()-1]for v in V};assert len(V)==63 and sum(w.values())==147
def upper():
 f=S/"upper-10-26-weight1.json";cc=json.loads(f.read_text());assert sum(cc.values())==26
 rows={v:sum(q for b,q in cc.items()if sum(1-int(b[k])for k in range(7)if v>>k&1)==1)for v in [0]+V}
 assert rows[0]==0 and min(rows[v]for v in V)>=10
 print("26-plane real upper witness PASS all 63 rows",dict(sorted(Counter(rows[v]for v in V).items())),flush=True)
def geometry(d):
 exe=d/"enumerate";build(S/"enumerate_maximal.cpp",exe);r=cmd([exe,6],summary=True);assert "traces=223559"in r.stderr
 shapes={}
 for l in r.stdout.splitlines():
  rhs,*a,old=map(int,l.split());a=tuple(sorted(a+[2*rhs-sum(a)]));assert math.gcd(rhs,*a)==1 and rhs>0
  shapes[rhs,a]=sum(w[v]for v in V if sum(a[i]for i in range(7)if v>>i&1)==rhs)
 assert len(shapes)==243 and max(shapes.values())==60 and max(z for z in shapes.values()if z<60)==48
 other={}
 for t in csv.DictReader((A/"orbits_n6.csv").open()):
  rhs=int(t["positive_denominator"]);aa=list(map(int,t["sorted_numerators"].split()));a=tuple(sorted(aa+[2*rhs-sum(aa)]));weight=60*Fraction(int(t["weight_num"]),int(t["weight_den"]));assert weight.denominator==1;other[rhs,a]=int(weight)
 assert shapes==other
 sys.path.insert(0,str(C));from symmetry_geometry import SHAPES
 listed={(1,shape):w for w,shape in SHAPES}
 listed[(1,(0,0,0,0,0,1,1))]=60
 assert {k:w for k,w in shapes.items()if w>44}==listed

 assert 24*60<10*sum(w.values()) and 30==25*60-10*147 and 3*(60-48)>30
 print("223559 maximal real traces, 243 S7 types; independently reconstructed all external type/weight data; at least 25 planes and <=2 nonunit members at 25",flush=True)
 return shapes
def nonunit(d):
 geometry(d)
 hi=d/"filter";lo=d/"low";build(A/"k10/fixed_parity.cpp",hi);build(A/"q22_low_check.cpp",lo)
 for count,bmin,bmax in [(2,0,30),(1,0,14)]:
  # For a single nonunit of weight w the residual excess budget is w-30; hence the second call removes every w <=44.
  inc=cmd([sys.executable,A/"k10/fixed_lists.py",count,bmin,bmax],summary=True).stdout
  if count==2:assert len(inc.splitlines())==778
  else:assert inc.strip()
  ip=d/("in"+str(count));ip.write_text(inc);out=d/("type"+str(count))
  h=cmd([hi,ip,out],summary=True)
  hs=[l for l in h.stdout.splitlines()if l.startswith("family=")];assert len(hs)==len(inc.splitlines())
  ins=d/(out.name+"-lower");n=sum(1 for _ in ins.open())
  r=cmd([lo,ins],summary=True).stdout
  assert f"instances={n} "in r and r.strip().endswith("pass_second_Walsh_mod4=0")
  print("complete nonunit exclusion",count,"families",len(hs),"upper configs",n,"=>",r.strip(),flush=True)
 print("remaining possibilities: all unit, or one of five special augmented shapes of weights 45,46,48",flush=True)
def smallcuts(d):
 d2=d/"rawsmall";cmd([sys.executable,P/"replay_sparse10.py","--work",d2])
 # The previous stage constructs the full original real catalogue and exact labelled terminal solver in d2.
 exe=d2/"s9";build(P/"sparse_narrow.cpp",exe);r=cmd([exe,9,"nine-strata"],d2,True).stdout
 assert "moment-admissible strata 7417 "in r and sum(1 for _ in (d2/"nine-strata").open())==7417
 z=cmd([d2/"ten_excess","nine-strata","nine-terminal",9],d2,True).stdout
 assert "TOTAL 7417 strata with exact nonnegative excess 0, labeled spectra 0"in z and not(d2/"nine-terminal").read_text()
 print("9 cut layer PASS",z.splitlines()[-2:],flush=True)
def main(d):
 stage=x.stage
 if stage in ("upper","full"):upper()
 if stage=="geometry":geometry(d)
 if stage in ("nonunit","full"):nonunit(d)
 if stage in ("simple","full"):cmd([sys.executable,S/"replay5.py"]) # includes f(5,10)>=24, proving no repeated true cut by contraction
 if stage in ("smallcuts","full"):smallcuts(d)
 if stage in ("highcuts","full"):cmd([sys.executable,C/"audit_highcuts.py","--replay","--jobs",x.jobs])
 if stage in ("lastcuts","full"):cmd([sys.executable,C/"audit_lastcuts.py","--require-complete","--replay","--jobs",x.jobs])
 if stage=="full":print("PASS full computation: <=24 impossible by weight; all 25-plane families and cut graphs excluded; explicit 26-plane ten-cover.",flush=True)
if x.work:
 d=x.work.resolve();d.mkdir(exist_ok=True,parents=True);assert not any(d.iterdir());main(d)
else:
 with tempfile.TemporaryDirectory()as q:main(Path(q))

