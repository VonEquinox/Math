'''True target homogeneous coordinates in a split good prime, for rigorous one-sided Q(phi) rank certificates.'''
from gale_sign_planes import vs,fs,F,div
from gale_cyclic_control import make
from fractions import Fraction
from pathlib import Path
from math import isqrt
p=65521;assert all(p%i for i in range(2,isqrt(p)+1));phi=next(v for v in range(p)if(v*v-v-1)%p==0)
def ev(x):
 a,b=map(Fraction,x);return (a.numerator*pow(a.denominator,-1,p)+phi*b.numerator*pow(b.denominator,-1,p))%p
def write(P):
 n=len(P);Path(f'/tmp/ico_modpoints{n}.dat').write_text(f'{n} {p} {phi}\n'+'\n'.join(' '.join(str(ev(x))for x in q)for q in P)+'\n');print('field',p,'phi maps to',phi,'target',n)
if __name__=='__main__':
 write(vs);write([tuple(div(x,F[f][1])for x in F[f][0])for f in fs]);P,C,J=make(0,A=[(i,i*i)for i in range(3)],B=[(i,i*i)for i in range(6)],extra=2);write([tuple((x,0)for x in q)for q in P])
