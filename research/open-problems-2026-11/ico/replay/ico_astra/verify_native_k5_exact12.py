"""One command for the completed terminal K5 theorem. Its earlier source
lemmas/certificates are explicitly itemized in NATIVE_K5_EXACT_TWELVE.md."""
from pathlib import Path
import sys,os,subprocess,tempfile
p=Path(__file__).resolve().parent;t=p/'nativeGraph';d=t/'cal2';w=Path('/tmp/ico9sixpure');w.mkdir(exist_ok=True);e=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONPATH=str(p)+':'+str(p.parent/'ico_mining'))
def act(*v):subprocess.run(list(map(str,v)),cwd=p,env=e,check=True)
def py(s):act(sys.executable,s)
py('verify_native_k5_rank8_excluded.py');py('native_graph_k5_true21_models.py');py('native_graph_k5_true21_inputs.py');py('verify_native_k5_true21_inputs.py')
for s,exe,data in [('native_graph_k5_true21_joint.cpp','fullK5joint','true21Geometry.dat'),('verify_native_k5_true21_intervals.cpp','fullK5interval','true21ColdGeometry.dat')]:
 act('c++','-std=c++17','-O3',s,'-o',w/exe);args=[w/exe,d/data,d/'true21Cases.dat','0','1','180000'];args+=['0']if 'joint' in exe else[];q=subprocess.run(args,check=True,env=e,cwd=p,capture_output=True,text=True).stdout.splitlines();out={int(l.split()[0]) for l in q if l.split()[-1]=='NONE'};assert len(q)==2086 and out==set(range(2086));print('PASS independent terminal solver',exe,len(q),'actual marked binding states, unrestricted real angular slopes covered.',flush=True)
py('verify_native_k5_true12_upper.py');py('verify_native_universal_balanced_upper12.py')
print('PASS the actual 24x30 X5 has rank 5 and exact nonnegative rank TWELVE. Every prospective original width eleven has failures meeting all six K6 nodes. Original extension complexity remains 11--12.',flush=True)
