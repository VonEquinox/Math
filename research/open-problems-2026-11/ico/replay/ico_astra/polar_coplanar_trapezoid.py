"""Independent short sector proof on the sixty non-square coplanar placements, supplementing the all-dimensional proof. After authentic occupancies and five-slot cap, every marking is a signed-line tree of five slots; no metric trapezoid assumption is necessary."""
from polar_rankone_four_line_cones import *
def run():
 D=(0,2,8,12);_,_,m,U=pre([]);kk=ref(list(zip(*U)))[0];B=[U[i]for i in kk];P=prlist(D);out=[]
 for i,pr in enumerate(P):
  if len(pr)>5:continue
  assert len(pr)==5 and all(sum(t>>j&1 for t in pr)<=2 for j in D);r=calc(D,i,pr,B);assert r is not None;out.append(r);print('trapezoid',i,'true plane slots',len(pr),'possible',r['possible'],'joint tuples',len(r.get('face_tuples',[])),flush=True)
 assert [r['p']for r in out]==[40,48,52,61,73];Path('polar_four_tree_0_2_8_12.json').write_text(json.dumps({'D':D,'profiles':out},separators=(',',':'))+'\n')
 from polar_four_tree_external import run as exterior
 exterior(D)
if __name__=='__main__':run()
