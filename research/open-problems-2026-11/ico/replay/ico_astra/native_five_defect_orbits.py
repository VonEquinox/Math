"""Complete physical H3 orbit census of support-exact size-five local relation failures from 30 native four-facet rows and their left codim-five nullspace. Checks actual characteristic-zero coordinate nonzero feasibility, not merely rank deficiency."""
from native_three_defect_orbits import Krows,group,Counter,Matrix,combinations
from pathlib import Path
import json
h=Path(__file__).resolve().parent
def get():
 K=Krows();G=group();U=set(combinations(range(30),5));out=[];H=Counter()
 while U:
  D=min(U);orb={tuple(sorted(g[j]for j in D))for g in G};assert orb<=U;U-=orb;F=Matrix([K[j]for j in D]).T.nullspace();n=len(F);ok=all(any(x[j]!=0 for x in F)for j in range(5));H[n,ok]+=len(orb)
  if ok:out.append((D,len(orb),n))
 print('PASS all 142506 native five-row supports, exact defect dimension',H,'genuine orbit count/physical sizes',Counter(n for d0,m,n in out),sum(m for d,m,n in out),flush=True);(h/'original18_five_defect_supports.json').write_text(json.dumps(out,separators=(',',':'))+'\n');return out
if __name__=='__main__':get()
