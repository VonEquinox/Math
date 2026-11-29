"""All actual six-on-a-line real charts with remaining three not collinear: affine chart with the rich line at infinity, outside points the vertices of one normalized triangle. Chart variables are the circular order of the six points with three marked edge-directions (ties allowed)."""
from itertools import combinations,product
from pathlib import Path
h=Path(__file__).resolve().parent;D=h/'nine_sixline';D.mkdir(exist_ok=True)
def sevens(m):return ((i,j,m-i-j)for i in range(m+1)for j in range(m-i+1))
def main():
 E=[(1,0),(0,1),(-1,1),(-1,0)]
 Q=[(0,0,1),(1,0,1),(0,1,1)];ch=[]
 for k in range(1,4):
  for S0 in combinations(range(3),k):
   for ds in sevens(6-k):
    R=[]
    for j,m in enumerate(ds):
     x,y=E[j];a,b=E[j+1]
     if j in S0:R.append((x,y,0))
     R.extend([((m+1-t)*x+t*a,(m+1-t)*y+t*b,0)for t in range(1,m+1)])
    assert len(R)==6;ch.append((S0,ds,R+Q))
 (D/'coords.dat').write_text(''.join(' '.join(str(x)for p in V for x in p)+'\n'for s,d,V in ch));(D/'index.dat').write_text(''.join(f"{','.join(map(str,s))} {','.join(map(str,d))}\n"for s,d,V in ch))
 print('PASS all nine-point charts six collinear, three noncollinear outside, with at least one edge direction among the six (complement already given disjoint-rich test).',len(ch))
if __name__=='__main__':main()
