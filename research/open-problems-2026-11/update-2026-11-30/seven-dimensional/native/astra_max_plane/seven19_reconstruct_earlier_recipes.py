"""Recover exact old replay scopes by matching each stored graph frontier.

This is an INDEX RECONSTRUCTION, not integer price validation. During recipe
reconstruction a terminal is checked for presence/index matching, not arithmetic.
Each emitted complete command invokes an ordinary full cold replay with real
integer validation, never this patched process.
"""
from pathlib import Path
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
import json,re,sys,tempfile
import seven19_promotion_tree as M
A=Path(__file__).resolve().parent;D=A/'certificate_examples';P=D/'seven19_promotion'
T=A/'verification_logs/frozen_atlas83.tsv';R=A.parent/'replay58'
pairs={
'coldPromo':'','coldJ':'j','coldM':'m','coldP':'p','isolatedCold':'m','coldHPv2':'hv',
}
known={43126848:56,174198792:56,5675008:56,86116384:51,220268560:51,220268544:51}
F=json.loads((P/'frozen0.json').read_text())['closed'];order={g:i for i,g in enumerate(F)}
ref={int(line.split('\t')[0]):line.split('\t')[3]for line in (A/'verification_logs/seven19_registry83_frozen0.tsv').read_text().splitlines()[1:]}
all_records=sorted([(int(f.stem[6:]),f,set(json.loads(f.read_text())['closed']))for f in P.glob('frozen*.json')],reverse=True)
def choose(g,w,log):
    exp=re.search(r'^PROMO start \d+ (\d+) (\d+) (\w+)$',log,re.M)
    assert exp
    a,b,style=int(exp[1]),int(exp[2]),exp[3]
    C=[z for z in re.findall(r'^PROMO replay \d+ \d+ \d+ \[[^\n]+\]$',log,re.M)]
    assert C
    depth=int(C[-1].split()[3])
    n=int(re.search(r'^PROMO FULL REAL GRAPH \d+ strict (\d+) undecided 0$',log,re.M)[1])
    logged=re.search(r'^PROMO replay manifest (\S+) (\S+) (\S+) (\w+) (\d+)$',log,re.M)
    if logged:
        assert style==logged[4] and int(logged[5])>=depth
        rec=P/Path(logged[2]).name
        assert rec.is_file(),rec
        return rec,style,int(logged[5]),n,'literal manifest'
    candidates=[(q,r)for q,r,I in all_records if g not in I and all(order[u]<order[g]for u in I if u in order)]
    candidates.sort(key=lambda t:(t[0]!=known.get(g,-1),-t[0]))
    for q,rec in candidates:
        J=json.loads(rec.read_text());AT=M.atlas(T,set(J['closed']));G=[e for i,e in enumerate(M.E)if g>>i&1]
        normal=style!='base'
        F0,why=M.facts(G,g,[],AT,normal)
        if why:continue
        if style in ('puremax','hullpure'):F0|={M.cube^h for h in M.CUT.values()}
        if len(F0)!=a:continue
        if len(M.heads(g,F0,normal))!=b:continue
        s=StringIO()
        try:
            with redirect_stdout(s):M.go('replay',g,T,w,rec,tmp/str(g)/str(q),depth,style)
        except AssertionError:
            continue
        raw=s.getvalue().splitlines()
        if [l for l in raw if re.match(r'^PROMO replay \d+',l)]!=C:continue
        if raw[-1]!=f'PROMO FULL REAL GRAPH {g} strict {n} undecided 0':continue
        return rec,style,depth,n,'matching all historical integer-tree branch counts'
    raise ValueError(g,style,depth,n,'unable to reconstruct a preceding exact recipe')
def aslocal(x):return str(x.resolve().relative_to(A.parent))
out=[]
M.check=lambda *args,**kw:None # only the index matching process above
with tempfile.TemporaryDirectory(prefix='euler-before-proof-index-') as root:
    tmp=Path(root)
    for g in F:
        p=R/Path(ref[g]).name
        for k,suffix in pairs.items():
            if not p.name.startswith(k):continue
            D0=P/('g'+str(g)+suffix);assert D0.is_dir(),D0
            a,b,c,n,t=choose(g,D0,p.read_text())
            out.append([g,aslocal(D0),aslocal(a),b,c,n,t])
            print(g,aslocal(a),b,c,n,t,flush=True)
            break
print(len(out),'old adaptive promotion graph entries indexed',flush=True)
(Path(sys.argv[1])).write_text(json.dumps(out,indent=2)+'\n')
