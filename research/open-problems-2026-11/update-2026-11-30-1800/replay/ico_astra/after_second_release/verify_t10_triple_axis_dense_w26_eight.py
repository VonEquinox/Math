"""Uniform in all real W26 parameters: seven locals reaching eight actual
targets require all shared and entire eight-edge physical population pure."""
from replay_common import *
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
K=[(1<<x)^(1<<y)for x,y in K]
def rank(A):
    B=[0]*6
    for x in A:
        while x:
            k=x.bit_length()-1
            if B[k]:x^=B[k]
            else:B[k]=x;break
    return sum(bool(x)for x in B)
def pure(L):
    A=[K[i]for i in L]
    r=rank(A)
    return all(rank(A[:i]+A[i+1:])==r for i in range(len(A)))
cnt=Counter();out=[]
for E,Z,p in json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text()):
    if p[0][-1]!=26:continue
    cnt['literal profiles']+=1
    S0=tuple(k for k,v in Counter(k for e in E for k in e).items()if v>=2)
    M=tuple(mask(x)for x in E)
    for k in range(min(7,len(S0))+1):
        for J in combinations(S0,k):
            u=mask(J);F=[i for i,x in enumerate(M)if x&u==x]
            n=len(F)+7-k
            assert n<=8
            if n<8:continue
            assert k==7 and len(F)==8
            cnt['8 saturation']+=1
            if not pure(F):continue
            cnt['pure ground union']+=1;out.append((E,J,F))
print('true W26 transfer eight target dense groups',dict(cnt),'remaining',len(out))
(R/'t10_triple_axis_dense_w26_eight_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
