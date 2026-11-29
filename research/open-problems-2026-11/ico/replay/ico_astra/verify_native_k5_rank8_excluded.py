"""Replay the conditional ranks (7,7) theorem and the no-global-calibration
consequence from two independent source graph census / closure implementations.
The original K5 reduction, puncture bounds and ranks of its fixed and single
affine members are the previous separately checkable lemmas cited in the proof."""
import sys,subprocess,os
from pathlib import Path
p=Path(__file__).resolve().parent;src=p/'nativeGraph/cal2';d=Path('/tmp/ico9sixpure');d.mkdir(exist_ok=True);env=dict(os.environ,PYTHONPATH=str(p)+':'+str(p.parent/'ico_mining'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def call(*args):subprocess.run([*map(str,args)],env=env,cwd=p,check=True)
def run(*args):call(sys.executable,*args)
call('c++','-O3','-std=c++17','native_graph_k5_leftcore_cold_chart.cpp','-o',d/'coldLeft')
run('native_graph_k5_leftcore_contacts.py');run('native_graph_k5_leftcore_markdata.py');run('verify_native_k5_leftcore_tightgrids.py');run('verify_native_k5_leftcore_small_all.py')
for n,m in[(3,5),(4,4),(3,6),(4,5)]:
 run('native_graph_k5_leftcore_cold_rgs.py',n,m);run('verify_native_k5_projected_left_coldclosure.py',n,m)
run('verify_native_k5_leftcore_fourmissing.py');run('verify_native_k5_projected_left_endweights.py');run('verify_native_k5_no_coloop.py');run('native_graph_k5_polarpair_eight.py','coldverify')
run('native_graph_k5_planar_truecircuits.py');call('c++','-O3','-std=c++17','verify_native_k5_21circuits.cpp','-o',d/'K5True21');call(d/'K5True21')
print('PASS every true candidate in K5 has fixed-left/right/full-left ranks 6/7/7, all NINE real profiles noncalibrated, only 2 or 3 genuine disturbed fixed faces, original xc not decided.',flush=True)
