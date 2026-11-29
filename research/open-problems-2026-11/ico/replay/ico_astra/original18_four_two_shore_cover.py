"""Independent 18-point-four-native slope search: separate quotas 26-3p and 26-3q on true sides, enforce disjoint marks WITHIN a side and <=1 mark ACROSS sides. Unlike the first search, no merged surplus and independently a different reduction F241. Exact terminal linear equations; evaluate all slopes separately."""
from classify_original18_four import *
from functools import lru_cache
import original17_highface_matching as mm
def run(D):
 m='_'.join(map(str,D));S=h/('original17_fourdef_'+m)if D!=(0,1,2,3)else h;d=h/'original18_four_independent';d.mkdir(exist_ok=True);z=json.loads((S/'original17_true_highface_masks.json').read_text());L=sorted([(v['mask'],tuple(tuple(u)for u in v['h']))for v in z],key=lambda z:(z[0].bit_count(),z),reverse=True);dim=(5 if D==(0,1,2,3)else len((S/'native.dat').read_text().splitlines()[1].split())//2)
 p=241;phi=next(t for t in range(p)if(t*t-t-1)%p==0);mm.P=p
 Hm=[[[((a+phi*b)%p)for a,b in zip(v[::2],v[1::2])]for v in hs]for m0,hs in L];W=[a.bit_count()-3 for a,s in L];ln=len(W);all0=(1<<ln)-1;D0=[sum(1<<j for j,(b,v)in enumerate(L)if not a&b)for a,u in L];C=[sum(1<<j for j,(b,v)in enumerate(L)if(a&b).bit_count()<=1)for a,u in L]
 @lru_cache(None)
 def more(H,i):
  for v in Hm[i]:
   H=mm.plus(H,v)
   if len(H)>=dim:break
  return H
 @lru_cache(None)
 def wsum(t):return sum(W[i]for i in range(ln)if t>>i&1)
 T=set()
 def walk(A,B,l,r,H,Z):
  if l<=0 and r<=0:T.add(tuple(sorted(set(v for i in Z for v in L[i][1]))));return
  if l<=0:walk(B,0,r,0,H,Z);return
  if wsum(A)<l or r>0 and wsum(B)<r:return
  while A:
   e=A&-A;A^=e;i=e.bit_length()-1;H1=more(H,i)
   if len(H1)<dim:walk(A&D0[i],B&C[i],l-W[i],r,H1,Z+(i,))
 for a in range(4,8):walk(all0,all0,26-3*a,26-3*(14-a),(),())
 G=set()
 for t in T:
  rr=[tuple(zip(v[::2],v[1::2]))for v in t];ii,q=ref(rr);r=len(ii)
  if r<dim:G.add(tuple(tuple(z)for z in q[:r]))
 print('independent split true marks',D,'distinct stacked equations',len(T),'exact real parameter subspaces',Counter(dim-len(v)for v in G),flush=True)
 out=[[[[str(a),str(b)]for a,b in v]for v in u]for u in sorted(G)];(d/(m+'_flats.json')).write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
 D=[tuple(map(int,f.stem.split('_')[:4]))for f in sorted((h/'original18_fourdef').glob('*_flats.json'))];i=int(sys.argv[1]);s=int(sys.argv[2]);[run(d)for d in D[i::s]]
