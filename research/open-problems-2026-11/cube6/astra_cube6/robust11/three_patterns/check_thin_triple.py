from collections import Counter
for n in (3,4,5):
 N=n-1;K=tuple(range(N));RR=((1,-1,0),(0,1,-1),(-1,0,1))
 if n==3:rows=[(1,1,0),(1,1,0),(-1,1,1),(1,-1,1),(0,0,1)]
 else:
  pos=[tuple(int(j in ((i,(i+1)%3) if n==4 else(3,i)))for j in K)for i in range(3)]
  if n==5:pos.append((1,1,1,-1))
  neg=[tuple(RR[j][i]if j<3 else 0 for j in K)for i in range(3)]
  cc=[(0,0)+r for r in pos]+[(1,1)+r for r in neg];assert all(sum(r)==2 for r in cc);rows=[r[:-1]for r in cc]
 h=[sum(sum(c[i]for i in range(n)if s>>i&1)==1 for c in rows)for s in range(1<<n)];assert len(rows)==n+2 and h[0]==h[3]==0 and min(h[s]for s in range(1,1<<n)if s!=3)>=3;print('PASS',n,len(rows),dict(sorted(Counter(h[s]for s in range(1,1<<n)if s!=3).items())))
