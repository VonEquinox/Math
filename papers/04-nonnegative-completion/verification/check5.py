from verify_threshold4 import parity_signs,tr,verify_cover
from itertools import combinations
from collections import Counter
from functools import lru_cache
from pathlib import Path

def forced_merge(obs,pos):
    # In all common observed columns, zeros match zeros and at most one
    # positive pair remains: rows always proportional on their overlap.
    for i,j in combinations(range(len(obs)),2):
        both=obs[i]&obs[j]
        if not ((pos[i]^pos[j])&both) and (pos[i]&both).bit_count()<=1:return True
    return False

def search_fast(rows,pos,q,budget=5):
    m=len(rows);cells=[(i,j) for i,b in enumerate(pos) for j in range(q) if b>>j&1]
    fs=[0]*m;fc=[0]*q
    for h,(i,j) in enumerate(cells):fs[i]|=1<<h;fc[j]|=1<<h
    opts={}
    for x in range(1,1<<m):
        forb=usedr=0
        for i in range(m):
            if x>>i&1:forb|=(rows[i]^pos[i]);usedr|=fs[i]
        allow=((1<<q)-1)^forb
        y=allow
        while y:
            used=0
            z=y
            while z:
                b=z&-z;z^=b;used|=fc[b.bit_length()-1]
            s=used&usedr
            if s:opts[s]=(x,y)
            y=(y-1)&allow
    def forest(s):
        pars=list(range(m+q))
        def root(v):
            while pars[v]!=v:v=pars[v]
            return v
        while s:
            b=s&-s;s^=b;i,j=cells[b.bit_length()-1];i,j=root(i),root(m+j)
            if i==j:return False
            pars[i]=j
        return True
    opts={s:z for s,z in opts.items() if forest(s)}
    by=[sorted((s for s in opts if s>>a&1),key=int.bit_count,reverse=True) for a in range(len(cells))]
    @lru_cache(None)
    def search(left,r):
        if not left:return ()
        if not r:return None
        a=(left&-left).bit_length()-1
        for s in by[a]:
            if (left&s)==s:
                z=search(left^s,r-1)
                if z is not None:return (opts[s],)+z
        return None
    return search((1<<len(cells))-1,budget)

def run(p,q,subdir='.',export=False):
    import json
    counts=Counter();out=[];bad=[]
    for line in Path(subdir,f'shapes5_{p}{q}.txt').open():
        cols=tuple(map(int,line.split()));rows=tr(cols,p)
        n=k=0
        for pos in parity_signs(rows,q):
            n+=1
            if forced_merge(rows,pos) or forced_merge(cols,tr(pos,q)):continue
            k+=1
            cover=search_fast(rows,pos,q)
            if cover is None:
                counts['failed']+=1;bad.append([rows,pos])
                if len(bad)<6:print('NO FOREST CERT',p,q,rows,pos,flush=True)
            else:
                verify_cover(rows,pos,q,cover,5)
                if export:out.append([rows,pos,cover])
        counts['shapes']+=1;counts['parity shapes']+=bool(n);counts['parity signs']+=n;counts['no merge signs']+=k
    print(p,q,dict(counts),flush=True)
    if export:Path(subdir,f'certs5_{p}{q}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    return counts,bad

if __name__=='__main__':
    from sys import argv
    for p,q in [(6,6),(6,7),(6,8),(7,7)]:run(p,q,Path(__file__).parent,'--certificates' in argv)
