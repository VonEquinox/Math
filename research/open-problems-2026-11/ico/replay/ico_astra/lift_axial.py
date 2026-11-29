"""Lift the exact nine-component half factor to the full slack matrix minus antipodal axial vertex pair. Exact checks."""
import sys,json
from fractions import Fraction
from pathlib import Path
from itertools import product
from check_half_upper import fold_chain,roots,SL,NT,vs,F,fs,P,div,sign,mul,dot,add,U,O,sub
from residual_screen import matrix_rank
from refined_cnf import load,here

def run():
 B,C=393967375,72931325;RR=[i for i in range(32)if B>>i&1];CC=[j for j in range(30)if C>>j&1];iv=CC[0];CC=CC[1:];half=json.loads((here/'axial_exact_factors9.json').read_text());fld=lambda v:tuple(Fraction(t) for t in v);half=[([fld(z) for z in a],[fld(z) for z in b]) for a,b in half];
 for k,(p,rs,cs) in enumerate(P):
  for sg in (1,-1):
   if RR==[i for i in range(32)if rs[i]*sg>=0] and sorted([iv]+CC)==[j for j in range(30)if cs[j]*sg>=0]:break
  else:continue
  break
 else:raise RuntimeError('not an oriented mirror')
 ri=[i if rs[i]*sg>=0 else p[i] for i in range(32)];cj=[j if cs[j]*sg>=0 else p[32+j] for j in range(30)];J=[j for j in range(30) if cj[j]!=iv];miss=[j for j in range(30) if j not in J];assert len(miss)==2
 h=[F[f][1] for f in fs];r=roots[k];norm=dot(r,r);pp=[]
 for a,b in half:
  u=[div(mul(h[i],a[RR.index(ri[i])]),h[ri[i]]) for i in range(32)];v=[b[CC.index(cj[j])] for j in J];pp.append((u,v))
 for s in (1,-1):
  u=[div(mul((2*s,0),mul(h[i],dot(NT[i],r))),norm) if rs[i]==s else O for i in range(32)];v=[mul((-s,0),dot(vs[j],r)) if cs[j]==-s else O for j in J];pp.append((u,v))
 S=load(False);assert all(sign(z)>=0 for a,b in pp for z in a+b) and len(pp)==11
 for i,t in product(range(32),range(28)):
  z=O
  for a,b in pp:z=add(z,mul(a[i],b[t]))
  assert z==S[i][J[t]]
 vals=lambda ns:[[str(x[0]),str(x[1])] for x in ns];out={'retained_original_columns':J,'missing_original_columns':miss,'components':[(vals(a),vals(b))for a,b in pp]};(here/'full_minus_antipodes_11.json').write_text(json.dumps(out,separators=(',',':'))+'\n');ua=[list(r) for r in zip(*[a for a,b in pp])];vb=[b for a,b in pp];print('VERIFIED: 32x28, all 896 Q(phi) entries, exactly 11 available summands. Missing antipodes:',miss,'ordinary factor ranks',matrix_rank(ua),matrix_rank(vb),flush=True)
 for j in miss:
  aa=[a for a,b in pp if all(x==O or S[i][j]!=O for i,x in enumerate(a))];M=[list(r) for r in zip(*aa)];mp=[r+[S[i][j]]for i,r in enumerate(M)];print('fixed left, missing',j,'allowed',len(aa),'rank allowed/augmented',matrix_rank(M),matrix_rank(mp),flush=True)
 return S,J,pp
if __name__=='__main__':run()
