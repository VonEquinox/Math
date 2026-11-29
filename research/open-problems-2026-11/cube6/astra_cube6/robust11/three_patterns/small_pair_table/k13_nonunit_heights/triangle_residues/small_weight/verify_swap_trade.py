from itertools import product
from math import comb
for r in range(7):
    n=3+2*r;N=n+1;L=2*r+3
    def row(i,j):
        a=[1]*N;a[i]=a[2+j]=-r;return a
    H=[row(i,j)for i,j in product(range(2),repeat=2)]
    X=[int(k in (2,3))for k in range(N)]
    def mix(v,w):return [L*a+(1-L)*b for a,b in zip(v,w)]
    A=[mix(H[0],H[1]),H[2],mix(H[3],X)]
    assert all(sum(v)==2 for v in H+A)
    dense=[0,0,0]
    for s in range(1<<n):
        def hit(q):return sum(v for i,v in enumerate(q)if (s>>i)&1)==1
        m=sum(map(hit,H));assert m in (0,2,4) and 2*sum(map(hit,A))==m
        dense[m//2]+=1
    print('native true three-row swap',r,'dimension',n,'points',sum(dense),'histogram',dense)
for N,z in zip(range(4,9),[3,15,90,420,1680]):
    elementary=3*comb(N,4)*sum(comb(N-4,2*j)for j in range(1+(N-4)//2))
    assert z==elementary
print('finite xor census exactly exhausted by distinct explicit family')
