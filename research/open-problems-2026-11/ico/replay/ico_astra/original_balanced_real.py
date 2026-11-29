"""The original (not polar) Γ_0/physical slope space has dimension three. Parametrize all of RP² directly. For each native vertex remove its three affine-gauge values from each basis direction to obtain its unique projective line in every balanced rank-five height space. Omitting none of the four parity orthants nor their boundaries."""
from gale_full_vertex_space import prep,ref,ker,U,O,neg
from polar_threelevel_pencils import div,mul,add,sub,sumq
from math import lcm
from pathlib import Path
def data0():
 S,B,H=prep(30);j0=ref(S)[0];assert len(j0)==4;P=[[row[i]for i in j0]for row in S];K=ref([a+list(h)for a,h in zip(P,H)])[0];assert K[:4]==list(range(4))and len(K)==7;M=[[row[i-4]for i in K[4:]]for row in H]
 G=[]
 for j in range(30):
  J=[i for i in range(32) if S[i][j]==O];assert len(J)==4
  G0=[]
  for t in range(3):
   p,R=ref([P[i]+[M[i][t]]for i in J]);assert len(p)==3 and 4 not in p;z=[O]*4
   for k,q in enumerate(p):z[q]=R[k][4]
   g=[sub(M[i][t],sumq(mul(x,y)for x,y in zip(z,P[i])))for i in range(32)];assert all(g[i]==O for i in J);G0.append(g)
  G.append(G0)
 return S,G
def go():
 h=Path(__file__).resolve().parent;S,G=data0();arr=[]
 for j in range(30):
  z=[S[i][j]for i in range(32)];d=lcm(*(q.denominator for v in z for q in v));arr.extend(str(int(v*d))for q in z for v in q)
 (h/'original_balanced_all_slacks.dat').write_text(' '.join(arr)+'\n')
 for idx,(p,q) in enumerate([(1,1),(1,-1),(-1,1),(-1,-1)]):
  # beta=(1-y,p(y-x),q*x), open triangle plus boundary covers the projective octant.
  out=[];mx=0
  for j in range(30):
   dic={};mu=0
   for i in range(32):
    if S[i][j]==O:mu|=1<<i;continue
    a,b,c=[div(t[i],S[i][j])for t in G[j]];bp=b if p==1 else neg(b);cq=c if q==1 else neg(c);v=(a,sub(cq,bp),sub(bp,a));dic[v]=dic.get(v,0)|(1<<i)
   den=lcm(*(v.denominator for a in dic for z in a for v in z));out.append([len(dic),mu])
   for a,m in dic.items():
    ns=[int(v*den)for z in a for v in z];out.append([m,*ns]);mx=max(mx,*map(abs,ns))
  (h/f'original_balanced_all_data_{idx}.dat').write_text(' '.join(map(str,[idx,1,0,0,0,0]))+'\n'+''.join(' '.join(map(str,z))+'\n'for z in out));print('native original all slope orthant',idx,'coeff size',mx,flush=True)
if __name__=='__main__':go()
