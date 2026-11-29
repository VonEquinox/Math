from native_global_balance_capacity import *
S,X,A0=ge();p=T/'globalBalancedExponent.dat'
with p.open('w')as f:
 for j,row in enumerate(X):
  e=[-1]*12
  for i,a,b,c,d in row:
   assert b==d==1 and (a,c)in ((4,0),(0,4));e[i]=int(bool(c))
  print(S[j],*e,file=f)
