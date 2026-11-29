"""Collect only completed strict replays later than frozen10, never discovery status."""
from pathlib import Path
from collections import Counter
import ast,json,re,sys

A=Path(__file__).resolve().parent
P=A/'certificate_examples'/'seven19_promotion'
R=Path(sys.argv[1]) if len(sys.argv)>1 else A.parent/'replay58'
F={
 50628672:'satExAc',201916936:'signedDyn',206578176:'satExAc',
 206962688:'satExAc',211845632:'No8',218400768:'No8',
 111480832:'satExAc',184844420:'satExAc',206598144:'satExAc',206700808:'satExAc',
}
stats={};base=json.loads((P/'frozen10.json').read_text())
missing=list(F)
for g,p in F.items():
    cand=[R/(p+'Cold'+str(g)+'.log')]
    if g==218400768:cand.append(R/('QuadCold'+str(g)+'.log'))
    guard=re.compile(r'^six/five/four full '+str(g)+r' real original traces (\{[^\n]+\}) 0 UNDECIDED$')
    done=[]
    for u in cand:
        if not u.is_file():continue
        for l in u.read_text().splitlines():
            z=guard.fullmatch(l)
            if z:
                d=ast.literal_eval(z.group(1))
                done.append(dict(d,filename=str(u.relative_to(R))))
                break
    if done:
        stats[g]=done[0]
        missing.remove(g)
part=Counter(g.bit_count() for g in missing)
o={'closed':base['closed']+list(stats),'remaining':len(missing)}
assert len(o['closed'])+o['remaining']==len(base['closed'])+10
print('complete later than frozen10:',stats,flush=True)
print('remaining independent exact replay:',dict(sorted(part.items())),missing,flush=True)
if '--write' in sys.argv and stats:
    q=P/('frozen'+str(len(missing))+'.json')
    if q.is_file():assert json.loads(q.read_text())==o
    q.write_text(json.dumps(o,indent=2)+'\n')
