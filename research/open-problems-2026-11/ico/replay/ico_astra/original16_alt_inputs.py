from original16_oriented_finish import maps,h,combinations
from nine_four_split_stress import group
from itertools import permutations
import json
def go():
 D,idx=maps();G=group();V=json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices'];F=set()
 for f in D:F.update(combinations(sorted(f.items()),4))
 print('independently from native chord pairs true unoriented-context 2x4 sets',len(F),flush=True);R=[]
 while F:
  x=max(F);orb={tuple(sorted((p[i],p[j])for i,j in x))for p in G};assert orb<=F;F-=orb;R.extend(permutations(x))
 (h/'original16b_seeds.dat').write_text(' '.join(str(a)for p in V for k in p for a in k)+'\n'+str(len(R))+'\n'+'\n'.join(' '.join(str(c)for t in w for c in t)for w in R)+'\n')
 (h/'original16_native_maps.dat').write_text(str(len(D))+'\n'+'\n'.join(' '.join(str(d.get(i,-1))for i in range(30))for d in D)+'\n');print('independent native oriented exterior and ideal maps',len(D),'H3 orbit rooted orderings',len(R),flush=True)
if __name__=='__main__':go()
