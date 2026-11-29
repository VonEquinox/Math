"""Constructive symmetry-restricted search for n=6, k=2 mod 20.
The original exact verifier uses only the six original coordinates (verify_cover_standard.py).
No failed solver call is interpreted as a negative result.
"""
import argparse, sys, json
from pathlib import Path
from itertools import combinations
from math import ceil
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix, vstack
# shared S7 coding, here repeated locally for portability
from itertools import combinations_with_replacement,permutations,chain
I=tuple(range(7))
def compositions(s,r):
    if r==1:yield (s,);return
    for b in range(s+1):
        for tail in compositions(s-b,r-1):yield (b,)+tail
def partition(n,l=None):
    if not n:yield ();return
    for i in range(min(n,n if l is None else l),0,-1):
        for t in partition(n-i,i):yield (i,)+t
def perm(*cycles):
    g=list(I)
    for t in cycles:
        for i,j in zip(t,t[1:]+t[:1]):g[i]=j
    return tuple(g)
def groupgens():
    for parts in partition(7):
        blocks=[];k=0
        for p in parts:blocks.append(tuple(range(k,k+p)));k+=p
        if parts[0]<2:continue
        opts=[]
        for v in [[perm(t) for t in blocks],[perm(*blocks)],
                  [perm((t[j],t[j+1])) for t in blocks for j in range(len(t)-1)]]:
            opts.append(v)
        # Independent dihedral actions, and a single simultaneous rotation/reflection.
        refl=[perm(*[(t[j],t[-j]) for j in range(1,(len(t)+1)//2)]) for t in blocks]
        opts += [[perm(t) for t in blocks]+refl,[perm(*blocks),perm(*[(t[j],t[-j]) for t in blocks for j in range(1,(len(t)+1)//2)])]]
        for i in range(len(blocks)-1):
            if len(blocks[i])!=len(blocks[i+1]) or len(blocks[i])<2:continue
            flip=perm(*list(zip(blocks[i],blocks[i+1])))
            opts+=[v+[flip] for v in opts[:3]]
        for i,gg in enumerate(opts):
            yield (parts,i),[g for g in gg if g!=I]
    # PSL(3,2) Fano-plane subgroups may also be usable; transitive groups impossible slack6 except imprimitive/higher fixed orbit.
def orbit(items,gens,action):
    ix={z:i for i,z in enumerate(items)};arr=[[ix[action(t,g)] for t in items] for g in gens]
    seen=set();ret=[]
    for j in range(len(items)):
        if j in seen:continue
        c=[j];seen.add(j)
        for v in c:
            for delta in arr:
                z=delta[v]
                if z not in seen:seen.add(z);c.append(z)
        ret.append(c)
    return ret
B=list(compositions(5,7));S=list(chain.from_iterable(combinations(I,r) for r in (1,2,3)))
A=np.array([[sum(b[v] for v in t)==len(t)-1 for b in B] for t in S],int)
weights=np.array([10 if len(t)==1 else 2 if len(t)==2 else 1 for t in S])
def main():
    ap=argparse.ArgumentParser();ap.add_argument('ks',nargs='+',type=int);ap.add_argument('--excess-planes',default=0,type=int);ap.add_argument('--lim',default=.5,type=float);ap.add_argument('--maxorbits',default=200,type=int);ap.add_argument('--minorbits',default=0,type=int)
    opt=ap.parse_args();out=Path(__file__).parent;pending={k for k in opt.ks if not (out/(f'cover-{k}.json' if not opt.excess_planes else f'upper-{k}-plus{opt.excess_planes}.json')).exists()};seen=set();systems=[]
    for gr,gens in groupgens():
        orow=orbit(S,gens,lambda t,g:tuple(sorted(g[i] for i in t)))
        ocol=orbit(B,gens,lambda b,g:tuple(b[i] for i in g))
        frozen=tuple(tuple(sorted(c)) for c in ocol)
        if frozen in seen or not opt.minorbits<=len(ocol)<=opt.maxorbits:continue
        seen.add(frozen)
        rr=[q[0] for q in orow];M=np.stack([A[rr][:,c].sum(1) for c in ocol],1);sizes=np.array([len(c) for c in ocol]);rowprice=np.array([len(c)*weights[c[0]] for c in orow])
        # minimum perturbation under all relabellings in this group
        if not any(rowprice<=6+60*opt.excess_planes):continue
        systems.append((len(ocol),gr,M,rr,sizes,rowprice,ocol))
    for _,gr,M,rr,sizes,rowprice,ocol in sorted(systems,key=lambda t:t[0]):
        C=csc_matrix(np.vstack([M,sizes]))
        for k in sorted(pending.copy()):
            m=(49*k+19)//20+opt.excess_planes;budget=60*m-147*k
            low=[k]*len(rr)+[m];hi=[k+budget//a for a in rowprice]+[m]
            sol=milp(np.zeros(len(sizes)),bounds=Bounds(np.zeros(len(sizes)),m//sizes),integrality=np.ones(len(sizes)),constraints=LinearConstraint(C,low,hi),options={'time_limit':opt.lim,'mip_rel_gap':0.0})
            print(gr,len(ocol),k,sol.status,flush=True)
            if sol.x is None:continue
            xx=np.zeros(len(B),int)
            for c,x in zip(ocol,sol.x):xx[c]=round(x)
            assert xx.sum()==m and min(A@xx)>=k
            data={''.join(map(str,b)):int(x) for b,x in zip(B,xx) if x}
            (out/(f'cover-{k}.json' if not opt.excess_planes else f'upper-{k}-plus{opt.excess_planes}.json')).write_text(json.dumps(data,sort_keys=True)+'\n');print('FOUND',k,gr,m,flush=True);pending.remove(k)
        if not pending:break
if __name__=='__main__':main()
