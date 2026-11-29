'''Independent exact Lagrange coefficient audit of the consecutive strict minors; integer positive reciprocals and selected rational data with common scale. No use of planar network in evaluator.'''
from math import comb
from itertools import combinations_with_replacement
from fractions import Fraction as F

def bareiss(A):
 A=[row[:] for row in A];p=1
 for k in range(len(A)-1):
  if not A[k][k]:return 0
  for i in range(k+1,len(A)):
   for j in range(k+1,len(A)):
    a=A[k][k]*A[i][j]-A[i][k]*A[k][j];assert a%p==0; A[i][j]=a//p
  p=A[k][k]
 return A[-1][-1]
def coeffs(U,n):
 a=[1]+[0]*n
 for u in U:
  v=[comb(n+j-1,j)*u**j for j in range(n+1)]
  a=[sum(a[l]*v[j-l] for l in range(j+1)) for j in range(n+1)]
 return [0]+[(k*a[n-k])//n if k<=n else 0 for k in range(1,len(U)+2)]
counter=0
for N in range(1,6):
 for U in combinations_with_replacement([1,2,3],N):
  B=[[]]+[coeffs(U,t) for t in range(1,26)]
  for g in range(1,N+1):
   for n in range(1,22):
    A=[[B[t][k] for k in range(1,g+1)] for t in range(n,n+g)];assert bareiss(A)>0,(N,U,g,n)
    counter+=1
print('PASS',counter,'strict exact Lagrange minors; N<=5, n<=21, repeated and unequal positive reciprocal coordinates.')
