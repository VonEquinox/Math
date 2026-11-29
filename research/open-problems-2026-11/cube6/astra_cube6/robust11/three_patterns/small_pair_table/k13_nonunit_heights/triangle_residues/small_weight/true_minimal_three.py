from collections import Counter
G=[2 if x.bit_count()==1 else 0 if x in(0,14)else 1 for x in range(16)]
R1=[[-1,-1,1,2],[-1,1,1,1],[1,0,-1,-1],[1,1,0,1]]
R2=[[-2,1,1,1,1],[1,0,1,1,-1],[1,1,0,1,-1],[1,1,1,0,-1],[-1,1,1,1,0],[1,0,0,0,1]]
R3=[[1,0,1,-1,1],[1,0,1,1,-1],[1,-1,0,1,1],[1,1,0,1,-1],[1,1,-1,0,1],[1,1,1,0,-1],[-1,1,1,1,0],[-1,1,1,1,0],[0,1,1,1,-1]]
for m,rows in enumerate((R1,R2,R3),1):
 rows=[r if len(r)==5 else r+[2-sum(r)]for r in rows]
 assert len(rows)==(4,6,9)[m-1]and all(sum(r)==2 for r in rows)
 if m>=2:assert all(max(r)<=1 for r in rows)
 for s in range(32):
  t=G[min(s,31^s)];c=sum(sum(x for j,x in enumerate(r)if s>>j&1)==1 for r in rows);assert c==m*t
 print('PASS true original',m,len(rows),'all 32 augmented masks')
q=[];D=[G[min(s,31^s)]for s in range(32)]
for j in range(5):
 w=sum(v*(1-2*((s&(31^(1<<j))).bit_count()%2))for s,v in enumerate(D));assert w%4==0;q.append(-w//4)
assert q==[1,2,2,2,2];print('PASS normalized quartics',q)
