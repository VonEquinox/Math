from t10_rank3_m7_axis_flow import *
O=json.loads((P/'t10_rank3_w28_m9_flow.json').read_text())
Q=Counter();out=[];heavy=[]
for E,X,Y,b,J,og in O:
 E=tuple(map(tuple,E));X=tuple(X);Y=tuple(Y);J=tuple(J)
 K=set(X)-set(J)-{b}
 if not any(set(E[e])&set(J) and set(E[e])&K for e in Y):
  heavy.append((E,X,Y,b,J,og))
 c,t,L=aud(E,X,Y,b,J)
 if t:
  for k,n in t.items():Q[len(J),k]+=n
 if L:out.extend((E,X,Y,b,J,z)for z in L)
print('width28 M9 after planes',dict(Q),'heavy',len(heavy),'norm',len(out),flush=True)
(P/'t10_rank3_w28_m9_ax.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
(P/'t10_rank3_w28_m9_heavy.json').write_text(json.dumps(heavy,separators=(',',':'))+'\n')
