"""Forbidden ray support is stronger than setting its coefficient to zero in one chosen lift: if the REAL target shape u were positive on a dead ray's entire support, u-epsilon r remains in Gamma, so a different factor-wise decomposition of u would put positive weight on r, a contradiction. Enumerate rectangles under one missing original coordinate per forbidden ray."""
from native_graph_unique_k4 import *
def calc():
 X=json.load((T/'K4forced18.json').open());S=[[tuple(q)for q in row]for row in X['S']];I=X['sel'];d=X['dead'];R,*_=build(X['D']);U=[{i for i in range(32)if R[i,j]}for j in range(R.cols)];J,_=bool_rect(S);jrs=[sum(1<<j for j,q in enumerate(row)if q!=(0,0))for row in S];B=set()
 for no in itertools.product(*(U[k]for k in d)):
  avail=[t for t,i in enumerate(I)if not U[i]&set(no)];fc={(1<<30)-1}
  for i in avail:fc|={u&jrs[i] for u in fc}
  for c in fc:
   if c.bit_count()<2:continue
   r=sum(1<<i for i in avail if c&~jrs[i]==0)
   if r:B.add((r,c))
 ob=sorted(B,key=lambda a:-a[0].bit_count()*a[1].bit_count());mx=[]
 for r,c in ob:
  if not any(r&~a==c&~b==0 for a,b in mx):mx.append((r,c))
 print('dead rays supports',[(d[i],len(U[d[i]]))for i in range(len(d))],'compatible maximal relifted rectangles',len(mx),flush=True)
 A0=np.array([[int(r>>i&1 and c>>j&1)for i,j in J]for r,c in mx]);res=linprog(-np.ones(len(J)),A_ub=csc_matrix(A0),b_ub=np.ones(len(mx)),bounds=(0,1),method='highs');w=np.rint(res.x*10**7).astype(np.int64);a=int(max(A0@w));b=int(np.sum(w));print('exact dual weighted',b,a,b/a,'strict',b>11*a,flush=True);P0=[(i,j,int(w[k]))for k,(i,j)in enumerate(J)if w[k]];(T/'K4restricted.json').write_text(json.dumps(dict(w=P0,mx=mx,E=J,tot=b,cap=a),separators=(',',':')))
if __name__=='__main__':calc()
