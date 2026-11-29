from verify_original19_standalone import *
import argparse,subprocess,sys
def upper():
 S=[[conv(x)for x in r]for r in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['S']];Z=json.loads((h/'original_transverse_twenty_witness.json').read_text());C=[[conv(x)for x in r]for r in Z['source_columns']];V=[[conv(x)for x in r]for r in Z['target_coefficients']];T=list(zip(*S));assert len(C)==len(V)==20 and len(C[0])==32 and len(V[0])==30 and all(sgn(x)>=0 for a in C+V for x in a)
 assert all(dot([r[i]for r in C],[r[j]for r in V])==S[i][j]for i in range(32)for j in range(30))
 assert all(reduce(plus,q,(0,0))==conv([128,128])for q in T);_,ix=rref(C);assert len(ix)==5 and len(rref(C+T)[1])==5 and len(rref(T)[1])==4
 H,J=rref([[r[i]for i in ix]for r in T]);t=next(i for i in range(5)if i not in J);p=[(0,0)]*5;p[t]=ONE
 for j,r in zip(J,H):p[j]=minus((0,0),r[t])
 s=[sgn(dot([r[i]for i in ix],p))for r in C];assert s.count(-1)==s.count(1)==10
 print('PASS independent positive 20-column transverse witness: all 960 original sums, span dimension 5, physical hyperplane 10+10, no vertex on section.',flush=True)
def main():
 run();upper()
 if '--full'in sys.argv:
  for name in ['verify_original_balanced20.py','verify_ten_six.py','verify_original_three_defect.py']:subprocess.run([sys.executable,h/name],check=True)
 print('PASS both physical witnesses. Full lower-bound replay: add --full.',flush=True)
if __name__=='__main__':main()
