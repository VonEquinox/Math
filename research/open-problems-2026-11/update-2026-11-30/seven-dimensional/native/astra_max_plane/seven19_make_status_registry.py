"""Construct an auditable graph bookkeeping index, not a substitute for tree replays."""
from pathlib import Path
from collections import Counter
import re,json,sys
A=Path(__file__).resolve().parent
B=A/'verification_logs'
P=A/'certificate_examples'/'seven19_promotion'
R=A.parent/'replay58'
AT={int(g):int(p)for g,p,z in (l.split()for l in (B/'frozen_atlas83.tsv').read_text().splitlines())}
S={int(g) for g in json.loads((P/sys.argv[1]).read_text())['closed']}
assert S<=AT.keys()
DOC5={
 44171265:'SEVEN19_FIVE_FIRST_TWO_ZH.md',57671680:'SEVEN19_FINAL_FIVE_ZH.md',
 86050816:'SEVEN19_FIVE_FIRST_TWO_ZH.md',144737280:'SEVEN19_FIVE_FIRST_TWO_ZH.md',
 178388992:'SEVEN19_FINAL_FIVE_ZH.md',184549508:'SEVEN19_FIVE_FIRST_TWO_ZH.md',
 184844288:'SEVEN19_P6_NINE_BACKBONE_ZH.md',186679296:'SEVEN19_ARM311_COMPLETE_ZH.md',
 206569600:'SEVEN19_FIVE_FIRST_TWO_ZH.md',218103940:'SEVEN19_FIVE_FIRST_TWO_ZH.md',
 218693632:'SEVEN19_Y221_NINE_BACKBONE_ZH.md',219152512:'SEVEN19_FIVE_FIRST_TWO_ZH.md',
 220201088:'SEVEN19_FIVE_FIRST_TWO_ZH.md',220266496:'SEVEN19_FOUR_ARM_COMPLETE_ZH.md',
 220332032:'SEVEN19_FIVE_FIRST_TWO_ZH.md',
}
assert set(DOC5)=={g for g in AT if AT[g]==5}
HAND={186781712:'SEVEN19_SOURCELESS_TREES_ZH.md',119670816:'SEVEN19_SOURCELESS_TREES_ZH.md'}
SPECIAL={
 220332033:'frozen_six-graph-first-cold.log',220334080:'frozen_six-broom-full-cold.log',
 220336128:'frozen_six-star-cold.log',220333088:'frozen_seven-degree-full-cold.log',
 206963744:'frozen_real-eight-cold-206963744.log',210636832:'frozen_real-eight-cold-210636832.log',
 186779664:'frozen_adp7_replay_186779664.log',206598208:'frozen_adp8_replay_206598208.log',
 55644224:'frozen_adp7_replay_55644224.log',
}
V={}
for f in [*(R.glob('*.log')),*(B.glob('*.log'))]:
    if 'cold' not in f.name.lower():continue
    for l in f.read_text().splitlines()[-10:]:
        z=re.search(r'(?:PROMO FULL REAL GRAPH|six/five/four full|ADAPTIVE total|first-source tree|All original source branches settled) ([0-9]+)',l)
        if not z:continue
        g=int(z.group(1));assert g in AT
        if not re.search(r'0 (?:UNDECIDED|unsettled)|undecided 0|OPEN 0|no branch absent',l):continue
        if g==206598145:continue # Two independent literal subcases, not just one.
        V.setdefault(g,[]).append((str(f.relative_to(A.parent)),l))
print('edge_mask\ttrue_cuts\tstatus\tcomplete_evidence\tlast_assertion')
for g,p in sorted(AT.items(),key=lambda x:(x[1],x[0])):
    if g in DOC5:
        print(g,p,'pre-closed',DOC5[g],'chapter class complete',sep='\t');continue
    if g not in S:
        print(g,p,'OPEN','','',sep='\t');continue
    if g in HAND:
        print(g,p,'closed',HAND[g],'exact analytic true-cut incompatibility',sep='\t');continue
    if g in SPECIAL:
        f=B/SPECIAL[g];assert f.is_file();l=f.read_text().splitlines()[-1]
        print(g,p,'closed',str(f.relative_to(A.parent)),l,sep='\t');continue
    if g==206598145:
        s=[R/n for n in ('c6e2cold206598145.log','satexC6_ge8cold206598145.log')]
        assert all('0 UNDECIDED' in f.read_text().splitlines()[-1] for f in s)
        print(g,p,'closed',';'.join(str(f.relative_to(A.parent))for f in s),'0+0 unknown spanning exactly seven and at least eight in specified marked five-dimensional fold',sep='\t');continue
    ff,l=sorted(V[g])[-1]
    print(g,p,'closed',ff,l,sep='\t')
