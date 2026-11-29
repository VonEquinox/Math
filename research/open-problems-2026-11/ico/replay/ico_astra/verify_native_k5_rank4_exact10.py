"""One-command full rank_+=10 theorem. (From ico_astra PYTHONPATH=.:../ico_mining python verify_native_k5_rank4_exact10.py.) Regenerates either-side true span directions and the signed rank DD; redoes all 421 exception placements and every proper two-dimensional-quotient high-short dictionary, and checks the independent exact width-ten construction."""
import subprocess,sys,os
from pathlib import Path
p=Path(__file__).resolve().parent
env=dict(os.environ,PYTHONPATH=str(p)+':'+str(p.parent/'ico_mining'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(*a):subprocess.run([sys.executable,*map(str,a)],cwd=p,env=env,check=True)
for a in('verify_native_k5_rank4_polytope.py','verify_native_k5_rank4_four.py','native_graph_k5_rank4_rankDDbuild.py','verify_native_k5_rank4_missing.py','native_graph_k5_rank4_5d_inputs.py','native_graph_k5_rank4_cold_geometry.py','verify_native_k5_rank4_angles.py','verify_euler_k5_rank4_width10.py'):run(a)
print('PASS exact nonnegative rank TEN of the unique ordinary-rank-four residual on the K5 pencil. Original regular icosidodecahedron unrestricted xc remains 11–12, and its non-affine K5 pencils are not excluded.',flush=True)
