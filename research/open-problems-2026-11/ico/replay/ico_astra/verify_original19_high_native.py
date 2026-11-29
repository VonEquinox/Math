"""Validate the complete catalogue of 19-vertex sections with >=8 sources in E and each obstruction to containment inside an eleven-vertex outer. --replay reruns all intrinsic half-capacity proof checks; --deep additionally reruns alternative chart census and GMP geometry."""
from pathlib import Path
from collections import Counter
import subprocess,sys,json
h=Path(__file__).resolve().parent;d=h/'original19_many_native'
def run(rep=False,deep=False):
 assert(d/'reverse.log').read_text().count('physical survivor sets identical')==7
 assert '411440 affirmative fully or partly placed 240'in(d/'exact4.log').read_text()
 s=(h/'original19_contact_models_final.log').read_text();assert 'partly placed remain 0'in s and 'source and H3 only 4'in s
 if deep:subprocess.run([sys.executable,h/'verify_original19_high_native_stream_full.py'],check=True)
 from original19_contact_models import num,cov,SS,P,O,mulv
 from original16_exact_finish import sign,mul,add,sumq,sub,neg
 for j in range(4):
  o=json.loads((h/f'original19_contact_witnesses/{j:04d}.json').read_text());A=num(o['H']);B=num(o['V']);V=num(o['vertices']);assert len(V)==19 and len(A)==32 and len(B)==19
  assert all(sign(x)>=0 for L in (*A,*B)for x in L)
  assert [[sumq(mul(x,B[k][c]) for k,x in enumerate(r)) for c in range(30)] for r in A]==SS
  side=[sign(v[3])for v in V];assert side.count(0)==8;ok=0
  for i,s in enumerate(side):
   for k,t in enumerate(side):
    if not(s<0<t):continue
    w=tuple(sub(mul(V[k][3],V[i][j]),mul(V[i][3],V[k][j]))for j in range(3))+(sub(V[k][3],V[i][3]),)
    assert all(sign(mulv(L,w))>=0 for L in cov());ok+=1
  assert ok in(28,30)
  f=json.loads((h/f'original19_contact_witnesses/{j:04d}_facets.json').read_text());assert len(f['S'])==36 and len(f['S'][0])==19
  if rep:subprocess.run([sys.executable,h/'original19_contact_complexity.py',str(j),'1','--replay'],check=True)
  assert 's VERIFIED'in(h/f'original19_contact_{j}_intrinsic.log').read_text()
 print('PASS all four actual 19-source height bodies (>=8 sources in E) verified, signed physical cross grids and all intrinsic 36 x 19 width-11 proofs. Such a body cannot be a four-section of a true eleven-vertex outer. Combined with the earlier sub19 results, every actual 4D intermediate inside eleven sources with >=8 true vertices in E has >=20 vertices. General eleven-source feasibility remains open.',flush=True)
if __name__=='__main__':run('--replay'in sys.argv,'--deep'in sys.argv)
