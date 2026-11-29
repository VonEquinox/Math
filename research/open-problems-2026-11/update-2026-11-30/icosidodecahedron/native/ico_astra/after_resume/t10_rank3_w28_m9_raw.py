from t10_rank3_m7_raw import *
ZB28={}
for E,Z,inf in GS:
 if inf[0][-1]==28:ZB28.setdefault(tuple(map(tuple,E)),[]).append(tuple(Z))
assert len(ZB28)==33
Q=json.loads((P/'t10_rank3_w28_m9_ax.json').read_text())
T=Counter();QO=[]
for E,X,Y,b,J,z in Q:
 a,p,gr,ax=z;E=tuple(map(tuple,E));J=tuple(J);K=tuple(x for x in X if x!=b and x not in J)
 fail=sum(1<<j for j in Y);M=ALL^fail
 for Z in ZB28[E]:
  d={};r={}
  for v in X:
   r[v]=RALL^Z[v];d[v]=M|sum(1<<j for j in Y if v in E[j])
  v=next((v for v in J if rk(r[v],ALL)-rk(r[v],d[v])<1),None)
  if v is not None:T[len(J),'pair image deficient']+=1;continue
  v=next((v for v in K if rk(r[v],ALL)-rk(r[v],d[v])<2),None)
  if v is not None:T[len(J),'triple image deficient']+=1;continue
  for aa in a:
   I=[J[j]for j in aa];D=r[I[0]];F0=d[I[0]]
   for v in I[1:]:D&=r[v];F0|=d[v]
   if rk(D,ALL)==rk(D,F0):T[len(J),'actual shared source no residual']+=1;break
  else:
   T[len(J),'stay']+=1
   QO.append((28,E,X,Y,b,J,z,Z))
print('width28 M=9 physical individual span gates',dict(T),flush=True)
(P/'t10_rank3_w28_m9_raw.json').write_text(json.dumps(QO,separators=(',',':'))+'\n')
