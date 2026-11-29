from math import comb

def cap(r, d):
    j=d//2
    return (2*comb(r-j-1,j) if d%2 else comb(r-j,j)+comb(r-j-1,j-1))

def distance(i,j):
    return (i-j)**2

def seed(n):
    return ([[distance(i,j) for j in range(n)] for i in range(n)],
            [[int(i==j) for j in range(n)] for i in range(n)])

def double(U,V):
    m,r=len(U),len(V)
    x=[2*i-(2*m-1) for i in range(2*m)]
    f=[(abs(z)-1)//2 for z in x]
    A=[U[k]+[max(0,z),max(0,-z)] for k,z in zip(f,x)]
    B=[[V[k][j] for j in f] for k in range(r)] + [
        [max(0,-z) for z in x], [max(0,z) for z in x]]
    return A,B

def main():
    for r, want in zip(range(6,11),[8,14,20,30,42]):
        caps=[cap(r,d) for d in range(2,(r+1)//2+1)]
        assert max(caps)==want
        print(f"width {r}: admissible vertex bounds {caps}, max {want}")
    for m,h,n,r,target_lo in [(3,2,12,7,9),(4,2,16,8,15),(3,3,24,9,21),
                             (4,3,32,10,31),(3,4,48,11,43)]:
        U,V=seed(m)
        for _ in range(h):
            U,V=double(U,V)
        assert len(U)==len(V[0])==n and len(V)==r
        assert all(x>=0 for a in U+V for x in a)
        assert all(sum(U[i][k]*V[k][j] for k in range(r))==distance(i,j)
                   for i in range(n) for j in range(n))
        assert max(cap(r-1,d) for d in range(2,r//2+1))==target_lo-1
        print(f"D_{n} exact width-{r} factor checked; geometry closes [{target_lo},{n}].")

if __name__=="__main__":
    main()

