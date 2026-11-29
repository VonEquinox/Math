from native_graph_k5_two_exclusive import *
from itertools import combinations
from residual_screen import sign,sub,mul
F,ri=data()
def clique(V,k,num,den):
 L=[(i,j)for i in range(len(V))for j in range(30)if all(S[j]!=O for S in V[i])];g=[[]for a in L]
 for b,(i,j)in enumerate(L):
  for a,(r,s)in enumerate(L[:b]):
   if i==r or j==s:continue
   if all(sign(sub(mul((num,0),mul(u[j],v[s])),mul((den,0),mul(u[s],v[j]))))>0 for u in V[i]for v in V[r]):g[b].append(a)
 d='\n'.join([str(len(L)),*[' '.join(map(str,[j,len(c),*c]))for j,c in enumerate(g)]]);o=subprocess.run(['/tmp/ico9sixpure/nativeGF',str(k),str(15000000)],input=d,text=True,capture_output=True,check=True).stdout.split();A=[L[int(t)]for t in o[3:]];print('width',k-1,'rho',num,den,'guaranteed-clique',len(A),'out of',len(L),len(sum(g,[])),'edges',A,'solver',o[:3],flush=True);return A
if __name__=='__main__':
 for r in (9,):clique(F,r+1,1,r)
