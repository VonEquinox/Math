from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from fractions import Fraction as F
from math import lcm
import json,subprocess,tempfile,sys
D=json.loads((P/'t11_grid33_exact_pure_nine_witness.json').read_text());JT=sorted(sum(D['columns'],[]));C=json.loads((P/'t11_grid33_all_projective_direct.json').read_text());V={tuple(x)for x,b,_ in C if not b};assert V=={tuple(sorted(p[j]for j in JT))for p,r in Gp} and len(V)==30
Y=[[tuple(map(F,t))for t in a]for a in D['Y']];S=[i for i in range(32)if all(sign(y[i])>0 for y in Y)];assert len(S)==8
U=[tuple(map(F,t))for t in D['residual']];n=lcm(*(z.denominator for t in U for z in t));K=[i for a,c in zip(A,U)for i in [*(a[r]for r in S),*(int(x*n)for x in c)]]
with tempfile.TemporaryDirectory(prefix='ico_qgrid_gauge_hamming_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'verify_grid33_pure_gauge_hamming.cpp','-o',ex],check=True)
 subprocess.run([ex,*sys.argv[1:]],input=' '.join(map(str,K))+'\n',text=True,check=True)
