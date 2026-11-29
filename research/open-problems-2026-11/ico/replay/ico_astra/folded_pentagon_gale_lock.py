"""The five active coordinate labels of an injectively carried full pentagon must have its actual rank-two normal Gale configuration (up to GL2 and individual positive scales); compare four-tuples on common source direction sets without naming a particular extension. Four original folded pentagons are independently reconstructed from their actual Golden slack values."""
from folded_nine_native_data import *
from functools import cmp_to_key
from itertools import combinations
from fractions import Fraction
def cr(v):
 a,b,c,d=v;return div(mul(sub(c,a),sub(d,b)),mul(sub(d,a),sub(c,b)))
def go():
 S=load(True);D=json.loads((h/'folded_native_polar_cones.json').read_text())[0];G={};tables=[];ori=[]
 for f,row in enumerate(S):
  J=[i for i,x in enumerate(row)if x==O];
  if len(J)!=5:continue
  edge={}
  for g,R in enumerate(S):
   Z=tuple(i for i in J if R[i]==O)
   if len(Z)==2:edge.setdefault(Z,g)
  assert len(edge)==5;A=[[S[g][j]for j in J]for _,g in sorted(edge.items())];pv=ref(A)[0];assert len(pv)==3;H=[[r[j]for j in pv]for r in A];L=ker(list(zip(*H)));assert len(L)==2;U=list(zip(*L));t=next(i for i in range(10)if all(add(a,mul((i,0),b))!=O for a,b in U));Z=[div(b,add(a,mul((t,0),b)))for a,b in U];V=sorted(Z,key=cmp_to_key(lambda x,y:sign(sub(x,y))));assert len(set(V))==5
  W=[cr(V[:i]+V[i+1:])for i in range(5)];assert all(z in[(0,1),(1,1)]for z in W);tables.append(tuple(W));G[f]=[J,[[str(i),str(j)]for i,j in V],[[str(i),str(j)]for i,j in W]];print('physical true folded regular pentagon',f,'five vertices',J,'native active edge rows',list(edge.values()),'cross ratios after deleting cyclic ordered position 0..4',W,flush=True)
 assert len(G)==4 and len(set(tables))==1
 # Changing an unexplained relation between the angular order of source lines and the pentagon's cyclic order, including reversing it, must not add false restrictions. Reorder the original five positions by every cyclic shift and reversal and evaluate the projective cross ratio on each ordered quadruple (possibly across infinity).
 W=tables[0]
 for sign0 in (-1,1):
  for k in range(5):
   Z=[V[(k+sign0*b)%5]for b in range(5)];assert [cr(Z[:i]+Z[i+1:])for i in range(5)]==list(W)
 print('PASS exact native normal Gale lock in Q(phi), common to four real folded pentagons and all ten cyclic/reversed identifications. Any 5-slot actual saturated face demands five distinct unoriented quotient lines with these exact four-subset cross ratios.',flush=True)
 (h/'folded_pentagon_gale_lock.json').write_text(json.dumps(G,separators=(',',':'))+'\n')
if __name__=='__main__':go()
