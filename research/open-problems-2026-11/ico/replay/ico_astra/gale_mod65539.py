from gale_sign_planes import vs,fs,F,div,ctrl
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
P=65539;assert all(P%i for i in range(2,isqrt(P)+1));phi=next(x for x in range(P)if (x*x-x-1)%P==0)
def calc(q):
 a,b=map(Q,q);return (a.numerator*pow(a.denominator,-1,P)+phi*b.numerator*pow(b.denominator,-1,P))%P
for v in [vs,[tuple(div(q,F[f][1])for q in F[f][0])for f in fs]]+[ctrl(i)for i in range(3)]:
 n=len(v);Path(f'/tmp/ico_modlarge{n}.dat').write_text(f'{n} {P} {phi}\n'+''.join(' '.join(str(calc(q))for q in t)+'\n'for t in v))
