"""Construct one extremal 4D balanced model's homogeneous exact slack rows from every independent four-set, prove its intrinsic xc>=12 by regenerated private-pair CNF + standalone DRAT checking. All ten are one H3 orbit. Optional --full also verifies that premise."""
from polar_balanced15_polytope import target,menus,O,Q,h
from refined_cnf import encode
from pathlib import Path
from collections import Counter
from itertools import combinations
import gzip,subprocess,tempfile,sys,hashlib,json

def main():
 if '--full' in sys.argv:subprocess.run([sys.executable,str(h/'verify_polar_balanced15_classification.py'),'--full'],cwd=h,check=True)
 X,S=target('012');stored=json.loads((h/'polar_balanced15_target_slack.json').read_text());assert S==[[tuple(map(Q,v))for v in row]for row in stored['S']];assert (len(X),len(X[0]),len(S),sum(v!=O for v0 in S for v in v0),len(menus(S)))==(15,5,31,325,2012)
 z=[{j for j,v in enumerate(row)if v==O}for row in S];assert Counter(map(len,z))=={4:18,5:12,8:1};assert all(set.intersection(*(s for s in z if j in s))=={j}for j in range(15));print('PASS exact refaceting all 1365 four-sets of fifteen golden homogeneous rays, 31 facets and each of 15 distinctly extreme, 325 positive cells and 2012 maximal rectangles.',flush=True)
 A=[(22,14),(15,3),(27,2),(8,13),(29,12),(25,10),(6,11),(30,4)];assert all(S[i][j]!=O for i,j in A)and all(S[i][b]==O or S[a][j]==O for(i,j),(a,b)in combinations(A,2))
 with tempfile.TemporaryDirectory(prefix='ico_bal15_xc_')as t:
  t=Path(t);cn=t/'rebuilt.cnf';pf=t/'drat';encode(S,11,cn,A,private=True,close=True,extras=False);assert hashlib.sha256(cn.read_bytes()).hexdigest()=='07da6abac210e93abf3f9f3c612f6421fc6300a8ec24bee4c5be4a66fb1a0047';pf.write_bytes(gzip.decompress((h/'polar_balanced15_target11.drat.gz').read_bytes()));dt='/tmp/ico_drattrim';assert Path(dt).is_file();o=subprocess.run([dt,cn,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in o;print(o[o.index('c detected empty'):].strip(),flush=True)
 print('PASS intrinsic xc(T)>=12, for all classified optimal fifteen-vertex 4D fully balanced models. An actual common-kernel 4D intermediate section in a polar width11 6D rank-two outer must thus have >=16 vertices, not just >=15. Original xc(P) still between 11 and 12.',flush=True)
if __name__=='__main__':main()
