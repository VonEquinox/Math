from fourier import *
from symsearch import *
def top(k,p):
 d=sum(len(S[i])==2 for i in p)
 pair=np.array([sum(len(S[s])==2 and i in S[s] for s in p) for i in range(7)],int);tri=np.array([sum(len(S[s])==3 and i in S[s] for s in p) for i in range(7)],int)
 neg=7*k+3-5*d;cap=neg//30
 allowed=[]
 for s in range(cap+1):
  for a in weak_comps(s,7):
   b=(np.array(a)+tri-pair)%5
   if any(b!=b[0]):continue
   for n32 in range((neg-30*s)//35+1):
    val=(-k+3*d-3+2*tri-2*pair+4*s+2*np.array(a)+5*n32)
    if any(val%10):continue
    u=val//10
    for n221 in range((neg-30*s-35*n32)//20+1):
     n41=(neg-30*s-35*n32-20*n221)//10
     if 30*s+35*n32+20*n221+10*n41!=neg:continue
     if np.maximum(u,0).sum()>n32:continue
     # b32 local edge flow indegree-outdegree; at least -u from 41,221 total and each lower bound if zero n32
     n=(49*k+19)//20
     # Singleton total 6s+5n41+5n32+4n311+4n221+3n2111+2n11111=7k.
     # subtract 2n: 4s+3n41+3n32+2n311+2n221+n2111 = 7k-2n
     for n311 in range(n+1):
      n2111=7*k-2*n-4*s-3*n41-3*n32-2*n311-2*n221
      n11111=n-s-n41-n32-n221-n311-n2111
      if n2111<0 or n11111<0:continue
      allowed.append((a,(s,n41,n32,n311,n221,n2111,n11111),tuple(u)))
 return allowed
if __name__=='__main__':
 for k in [11,31,51]:
  for i,(p,mu) in enumerate(P):
   z=top(k,p);print(k,i,len(z),len(set(a for a,N,u in z)),list(set(a for a,N,u in z))[:4])
