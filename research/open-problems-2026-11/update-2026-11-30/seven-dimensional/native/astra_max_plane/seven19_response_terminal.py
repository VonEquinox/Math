"""Given specific actual seven-dimensional supporting H rows, certify that the SAME k remaining original sheets cannot meet native point and double-fold cut supplies. For safety all generic rows may become singles or doubles on enlargement; this stronger problem does not assume the original solution was maximized or had exactly the nominated H responders."""
from pathlib import Path
import numpy as np,sys,json
from seven19_response_hull import Native
from seven19_eight_native import setup
from seven19_warm import Primal
from seven19_trigger_sources import gen,E

def run(rd,g,dr,L,base,check=False):
 S2=setup(rd,g,base);H=sorted(gen([q for j,q in enumerate(E)if g>>j&1])[1]);pf=str(g) if(rd==dr)else'x';K=14-L;x=np.fromfile(dr/f'{pf}.need','i1').reshape(-1,127);key=np.fromfile(dr/f'{pf}.key','<i4').reshape(-1,K);a=np.fromfile(dr/f'{pf}.keep','<i4');name=dr/f'{pf}.warm-certificate.json';prices=list(json.loads(name.read_text())) if name.exists()else[];N=Native(rd,g,rd/'native.so');Q=[]
 for i in a:
  hs=[H[j]for j in key[i]]
  Q.append(np.r_[x[i],[max(0,4-sum((v&s).bit_count()==16 for v in hs))for s in S2]].astype('i4'))
 Q=np.array(Q);live=np.ones(len(Q),bool);gaps=[];mins=2**31
 def sup(y,save):
  nonlocal mins
  v=N.call(y);gap=Q@y-L*v;good=live&(gap>0);num=good.sum()
  if num:
   mins=min(mins,int(gap[good].min()));gaps.extend(zip(a[good].tolist(),gap[good].tolist()));live[good]=False
   if save:prices.append(y.tolist());name.write_text(json.dumps(prices,separators=(',',':')))
  return num
 for p in prices:sup(np.array(p,'i4'),False)
 print('INTEGER native cached',sum(~live),'of',len(a),'at',len(prices),'prices; atlas',N.nn,flush=True)
 if check:print('native physical remaining',a[live].tolist(),'smallest strict gap',mins,flush=True);return
 mdl=Primal(1);I=np.arange(0,N.nn,max(1,N.nn//1800),dtype=np.int32);used=set(I.tolist());mdl.cols(N.get(I))
 for k in np.flatnonzero(live):
  if not live[k]:continue
  mdl.change(Q[k],[L]);stopped='';nadd=0
  for j in range(450):
   v,z=mdl.solve()
   if v<=1e-8:stopped='positive fractionally';break
   y=np.maximum(0,np.rint(z[:137]*500000)).astype('i4');nadd+=sup(y,True)
   if not live[k]:stopped='strict integer';break
   add=np.array([int(u)for u,t in zip(N.ids,N.val)if t>z[-1]*500000-70 and u not in used],dtype='i4')
   if not len(add):stopped='no new row';break
   mdl.cols(N.get(add));used.update(add)
  print('target',int(a[k]),stopped,'iterations',j,'integer NO newly',nadd,'open remaining',int(sum(live)),'active',len(used),flush=True)
 print('original physical comprehensive endpoints',len(a),'integer NO',len(a)-int(sum(live)),'open',a[live].tolist(),'smallest strict gap',mins,'prices',len(prices),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]),sys.argv[5],len(sys.argv)>6)
