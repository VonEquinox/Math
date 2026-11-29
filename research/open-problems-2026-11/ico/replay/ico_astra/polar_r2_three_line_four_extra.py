"""The three-L two-twin quotient may have *two* virtual/real physical singleton slots: the old plane-source catalogue must NOT be reused for these without regeneration. Precisely 57 colored four-target templates are missing from that old catalogue. Build their complete exact joint 3-slot path plus two independent singleton height faces (the two singletons are Q>0 multiples of their own physical columns)."""
from polar_r2_three_line_four import *
from polar_rankone_four_line_cones import calc,pre,ref
if __name__=='__main__':
 _,_,m,V=pre([]);ii=ref(list(zip(*V)))[0];B=[V[i]for i in ii];assert len(B)==9
 for K,n,counts,raw in json.loads((h/'polar_r2_3line_cores4.json').read_text()):
  K=tuple(K);F=old(K);P=sorted({p for val,ct in raw for p,virt in [form(K,val)]if p not in F});out=[]
  for pr in P:
   assert len(pr)==5 and sum(sum(p>>j&1 for p in pr)==1 for j in K)==2
   z=calc(K,0,pr,B);assert z is not None;out.append([pr,z]);print('K',K,'uncolored two-singleton path',pr,'rays',z.get('rays',0),'compatible joint height faces',len(z.get('face_tuples',[])),flush=True)
  (h/('polar_r2_3line_extra_'+'_'.join(map(str,K))+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n')
