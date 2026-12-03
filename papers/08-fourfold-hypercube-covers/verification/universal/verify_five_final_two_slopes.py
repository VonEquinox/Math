"""Eight short-slope triples modulo 4, after a true long pivot with all four C_i=1."""
from itertools import combinations,product
def q(X,Y,j=-1):
    return sum(X[i]*Y[k] for i,k in combinations(range(5),2) if i!=j and k!=j)
def e3(X):
    return sum(X[i]*X[j]*X[k] for i,j,k in combinations(range(5),3))
def e3bin(X,Y):
    return e3(X),sum(q(X,X,j)*Y[j] for j in range(5)),sum(q(Y,Y,j)*X[j] for j in range(5)),e3(Y)
X=[1,1,1,1,2]; ids=(1,3,4); out=[]
for y,s,l in product((0,2),(1,3),(0,2)):
    Z=[0,y,1,s,l]
    if any(t%4 for t in e3bin(X,Z)) or (q(X,Z)+q(Z,X))%4:continue
    (F,G,H),(D,E,J)=[[q(W,W,j) for j in ids] for W in (X,Z)]
    iv=pow(F*E-G*D,-1,4); xx=q(X,X); zz=q(Z,Z)
    b=(G*J-E*H)*iv%4;p=(H*D-F*J)*iv%4
    beta=(xx*E-zz*G)*iv%4; pi=(F*zz-D*xx)*iv%4
    def lin(W):
        n=sum(W);B,P,V=ids
        h=lambda i,j:n-W[i]-W[j]
        rho=(n-W[B])*b+(n-W[P])*p+n-W[V]
        gamma=h(B,P)*b*p+h(B,V)*b+h(P,V)*p
        L=rho-h(B,P)*(b*pi+p*beta)-h(B,V)*beta-h(P,V)*pi
        return rho%4,gamma%4,L%4
    vals=lin(X),lin(Z)
    print((y,s,l),(b,p,beta,pi),vals)
    assert vals[0][0]==2 and vals[1][0]%2==1 and vals[0][-1]==vals[1][-1]==0
    out.append((y,s,l))
assert out==[(0,3,0),(2,1,2)]
