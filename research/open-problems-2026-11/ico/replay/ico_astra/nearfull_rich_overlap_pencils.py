"""Completely independent alternative to a real normal-fan RP2 decomposition: outside all intersections of distinct 3-dimensional rich-row slope spaces, all rich rows come from one and the same 3-space. All other rows have fewer than t stars. Count coverable vertices simply by union over subsets of this one family's true star blocks; if insufficient, only real projective pencils need evaluation."""
from nearfull_grid_extremal_planes import *
def run(D=(0,1),k=4,p=7):
 R,I,P,G=generate(D,k);n=30-len(D);big=[(b,L)for b,L in G.items()if len(b)==3];gen={k for k in G if len(k)<=2};upper=0;hx=Counter()
 for j,(b,L) in enumerate(big):
  states={(0,0)}
  for a in L:states|={(i+1,r|a)for i,r in states if i<p}
  mx=max((k-1)*(p-i)+r.bit_count()for i,r in states);hx[mx]+=1;upper=max(upper,mx)
  for bb,_ in big[:j]:
   normals=ker(b)+ker(bb);r=ker(normals);pv,vv=ref(r);assert len(pv)==2;gen.add(tuple(tuple(x)for x in vv[:2]))
 print('Generic 3-space raw source-star availability upper',sorted(hx.items()),'native target',n,'distinct beta rays/pencils after all pairwise intersections',Counter(map(len,gen)),flush=True)
 return G,gen,upper
if __name__=='__main__':run()
