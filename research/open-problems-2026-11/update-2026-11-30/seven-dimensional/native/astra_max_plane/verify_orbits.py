"""Build or verify a complete exact orbit/witness CSV (n<=6). Python standard library."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from math import comb, factorial, gcd, prod
from pathlib import Path
import csv

def det(a):
    a=[list(map(Q,row)) for row in a]; d=Q(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return 0
        if i!=j:a[i],a[j]=a[j],a[i];d=-d
        d*=a[i][i]
        for j in range(i+1,len(a)):
            q=a[j][i]/a[i][i];a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    assert d.denominator==1
    return int(d)

def row_record(normal):
    b,*a=normal;n=len(a)
    assert b>0 and sorted(a)==a and reduce(gcd,normal)==1
    occ=[];piv={};rows=[];witness=[]
    for x in range(1,1<<n):
        v=[(x>>j)&1 for j in range(n)]
        if sum(el*val for el,val in zip(v,a))!=b:continue
        occ.append(x)
        if len(witness)==n:continue
        r=list(map(Q,v))
        for j in range(n):
            if not r[j]:continue
            if j not in piv:
                piv[j]=[z/r[j] for z in r];rows.append(v);witness.append(x);break
            q=r[j];r=[z-q*t for z,t in zip(r,piv[j])]
    assert len(witness)==n and det(rows)
    multiplicity=factorial(n)//prod(factorial(c) for c in Counter(a).values())
    exact_weight=sum((Q(1,x.bit_count()*comb(n,x.bit_count())) for x in occ),Q())
    return [str(n),str(b),' '.join(map(str,a)),str(multiplicity),str(exact_weight.numerator),str(exact_weight.denominator),hex(sum(1<<x for x in occ)),' '.join(map(str,witness)),str(det(rows))]

def main():
    ar=ArgumentParser();ar.add_argument('certificate',type=Path);ar.add_argument('normals',nargs='*',type=Path)
    args=ar.parse_args()
    header=['n','positive_denominator','sorted_numerators','labeled_orbit_size','weight_num','weight_den','hit_mask_hex','independent_vertex_masks','witness_determinant']
    if args.normals:
        lists=[sorted(tuple(map(int,l.split())) for l in p.read_text().splitlines()) for p in args.normals]
        assert all(normals==lists[0] for normals in lists) and len(lists[0])==len(set(lists[0]))
        with args.certificate.open('w',newline='') as f:
            out=csv.writer(f,lineterminator='\n');out.writerow(header);out.writerows(row_record(k) for k in lists[0])
    with args.certificate.open(newline='') as f:
        inp=csv.reader(f);assert next(inp)==header;seen=set();weights=Counter()
        for row in inp:
            n,b,*_=row; k=(int(b),*map(int,row[2].split()));assert row==row_record(k);assert k not in seen;seen.add(k)
            weights[Q(int(row[4]),int(row[5]))]+=int(row[3])
    print(f'{len(seen)} distinct certified symmetry classes; {sum(weights.values())} labeled planes; second and maximum:', sorted(weights.items())[-2:])

if __name__=='__main__':main()
