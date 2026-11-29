"""Independent interval-by-interval exact proof of the sharp twenty for all precisely-three-level projected directions. Unlike the discovery pass, solve each row's univariate system of inequalities for its entire interval of minimum/maximum activity; use only true envelope changepoints. At every event or open cell, form actual 30-component exact endpoint vectors and group by full vector equality, rather than reading compatibility sets off zero masks."""
from polar_threelevel_pencils import *
from collections import Counter
def endpoint_check(blocks,R,U,L,orb):
 a,b,c=blocks;g0=[];g1=[];events=set()
 def cmp(v,w):return sign(sub(v,w))
 for j,e in enumerate(L):
  z=[tuple(sumq(U[e[k]][i]for k in range(6)if z>>k&1)for z in(a,b))for i in range(30)];g0.append(z);jv={tuple(div(x,S[i][j])for x in z[i])for i in range(30)if S[i][j]!=O};g1.append(jv)
  for s in (-1,1):
   for A,B in jv:
    lo,hi,ok=None,None,True
    for C,D in jv:
     dc=cmp(B,D)*s;da=cmp(A,C)*s
     if not dc:
      if da>0:ok=False;break
     else:
      t=div(sub(C,A),sub(B,D))
      if dc>0:hi=t if hi is None or cmp(t,hi)<0 else hi
      else:lo=t if lo is None or cmp(lo,t)<0 else lo
    if ok and(lo is None or hi is None or cmp(lo,hi)<=0):events.update(x for x in(lo,hi)if x is not None)
 mm=sorted(events,key=keyq);assert mm;points=[(None,'inf'),(sub(mm[0],ONE),'ch'),(add(mm[-1],ONE),'ch')]+[(t,'pt')for t in mm]+[(div(add(x,y),TWO),'ch')for x,y in zip(mm,mm[1:])]
 ds={}
 for t,kind in points:
  p={};n={};edges=[]
  for j in range(32):
   line=lambda a,b:b if t is None else add(a,mul(t,b));v=[line(*q)for q in g0[j]];q=[line(*w)for w in g1[j]];mi=min(q,key=keyq);ma=max(q,key=keyq);a0=tuple(sub(h,mul(mi,S[i][j]))for i,h in enumerate(v));a1=tuple(sub(mul(ma,S[i][j]),h)for i,h in enumerate(v));assert all(sign(x)>=0 for x in a0+a1)and sign(sub(ma,mi))>0;p.setdefault(a0,len(p));n.setdefault(a1,len(n));edges.append((p[a0],n[a1]))
  nc=len(p)+len(n);edge=[(a,b+len(p))for a,b in edges];assert len(set(edge))==32;adj=[{v for u,v in edge if u==i}|{u for u,v in edge if v==i}for i in range(nc)];remaining=set(range(nc));vv=0;components=[]
  while remaining:
   y=next(iter(remaining));st={y};seen={y}
   while st:
    z=st.pop();add0=adj[z]-seen;st|=add0;seen|=add0
   mmE=sum(len(adj[z])for z in seen)//2;components.append((len(seen),mmE));vv+=min(len(seen),mmE);remaining-=seen
  ds[t]=vv
  if vv==20 and t==(Q(1),Q(1)):print('explicit exact sharp three-level witness: blocks',blocks,'t=phi^2 exact sizes',len(p),len(n),'connected components (vertices/edges)',sorted(components),flush=True)
 val=min(v for t,v in ds.items()if t not in(O,ONE,None));expected=R['Z'];ref={None if t is None else tuple(map(Q,t)):w for st,t,w,_,_,_ in expected}
 # Random-free, exact containment of every tested discovery point in a unique envelope cell.
 for t,w in ref.items():
  if t in ds:assert ds[t]==w
  else:
   i=next((k for k,v in enumerate(mm)if cmp(t,v)<0),len(mm));j=sub(mm[0],ONE)if i==0 else add(mm[-1],ONE)if i==len(mm)else div(add(mm[i-1],mm[i]),TWO);assert ds[j]==w
 print('PASS exact min/max linear-feasibility intervals and direct-vector endpoint regrouping, blocks',blocks,'orbit',orb,'true breakpoints',len(events),'minimum noncut',val,flush=True);return val
def main():
 A,U,L=data();G=axes(A,U);ps=partitions(G);Z=json.loads(Path('polar_threelevel_pencils.json').read_text());z=[]
 for (b,n),d in zip(ps,Z):assert list(b)==d['blocks']and n==d['orbit'];z.append(endpoint_check(b,d,U,L,n))
 assert z==[24,22,20,24,28]and sum(n for b,n in ps)==90;print('PASS sharp balanced rank-five minimum TWENTY over every real three-distinct-level coefficient direction among all 90 projective pencils. Exact lower+upper for the fixed-slope factorization problem only.',flush=True)
if __name__=='__main__':main()
