"""True row restricted to the native 3D plane: its zero set on all 32 native points is one *complete actual face*, or empty. The all-zero restriction is impossible, since the native section meets the interior of the four-body. Nonaffected native p has positivity precisely OR of its two retained endpoint signs."""
from polar_b20_latent_slope_link import *
from polar_b19_intrinsic_mother import SS
from polar_b20_true_moving_endpoints import payload
def go(k,r,secs,orient,full,rep=False):
 V,E,_,_=inf(k);a,X=payload(k,r);kept=[i for i in range(len(V))if not r>>i&1];idx={v:j for j,v in enumerate(kept)};old=[];j0=0
 for j,e in enumerate(E):
  if any(r>>v&1 for v in e):old.append((20+j0,));j0+=1
  else:old.append(tuple(idx[v]for v in e))
 assert len(old)==32 and 20+j0==40-a
 ALL=(1<<32)-1;F={ALL}
 for row in SS:
  m=sum(1<<j for j,v in enumerate(row)if v==(0,0));assert m.bit_count()==4;F|={v&m for v in F}
 F.remove(ALL);assert len(F)==123
 inc=inspect.getsource(linked);pos=inc.index("s=s.replace('SMAP=seps");inc=inc[:pos]+"""s=s.replace("  choices=[]",MORE+"  choices=[]");s=s.replace("SMAP=seps,SCOL=cols","SMAP=seps,OLD=OLD0,NFACE=F0,SCOL=cols");s=s.replace("polar_b20_linked_cnf_","polar_b20_nativeface_cnf_");"""+inc[pos:];inc=inc.replace("SMAP=seps,SCOL=cols,TRI=tri0","SMAP=seps,SCOL=cols,TRI=tri0") # after extra insertion still need TRI in context
 inc=inc.replace("research=rr", "research=rr");inc=inc.replace("dict(use.__globals__,tri0=tri)","dict(use.__globals__,tri0=tri,OLD0=OLD0,F0=F0)");inc=inc.replace('SMAP=seps,OLD=OLD0,NFACE=F0,SCOL=cols','SMAP=seps,OLD=OLD0,NFACE=F0,SCOL=cols,TRI=tri0')
 more="""  old=[]
  for j,associated in enumerate(OLD):
   if len(associated)==1:old.append(marks[associated[0]])
   else:
    cp=V('nativerow',g,j);old.append(cp);xx,yy=[marks[i]for i in associated];add(-xx,cp);add(-yy,cp);add(-cp,xx,yy)
  faces=[]
  for nn,ff in enumerate(NFACE):
   fv=V('which_native_face',g,nn);faces.append(fv)
   for j,tt in enumerate(old):add(-fv,-tt if ff>>j&1 else tt)
  add(*faces)
"""
 env=dict(linked.__globals__,OLD0=old,F0=sorted(F),MORE=more);o={};exec(inc,env,o);o['linked'](k,r,secs,orient,full,rep)
if __name__=='__main__':go(*map(int,sys.argv[1:6]),'--replay'in sys.argv)
