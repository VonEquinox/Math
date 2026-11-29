"""Detailed retained-parent and disjoint proof-coverage check; use with integer
initial-price audit and source programs, not as a replacement for proof runs."""
from pathlib import Path
P=Path(__file__).parent
k=lambda l:tuple(map(int,l.split(None,2)[:2]))
def keys(f):
 z=[k(l) for l in (P/f).open()];assert len(z)==len(set(z));return set(z)
def reports(files):
 r={}
 for ff in files:
  for line in ff.open():
   a=line.split()
   if 'opt' not in a:continue
   key=int(a[0]),int(a[2]);assert key not in r and a[a.index('yes')+1]=='0';r[key]=a[a.index('closed')+1]=='1'
 return r
for p,src in [('one7tight','one7tight-corem.in'),('two7tight','two7tight-m.in')]:
 r=reports(sorted((P/(p+'-shards')).glob('s*.log')));assert set(r)==keys(src) and all(r.values());print(p,len(r),'of',len(r),'exact negative')
r=reports(sorted((P/'two7med-shards').glob('s*.log')));assert set(r)==keys('two7med-corem.in') and len(r)==1421;left={k for k,b in r.items() if not b};assert left==keys('two7med-hard16.in') and len(left)==16
phase=[keys(f) for f in ['two7med-corem.in','two7med-pt.in','two7med-ptp.in','two7med-3.in','two7med-4.in','two7med-4flat.in']];assert all(y<=x for x,y in zip(phase,phase[1:]));left&=phase[-1];assert left==keys('two7med-hard-final.in') and len(left)==14
r1=reports([P/'two7med-nonstar3.log']);assert set(r1)=={k for k in left if k[0]!=4}and all(r1.values());stars={k for k in left if k[0]==4};assert len(stars)==13
# The input census is independently evaluated in star6_layers.py rather
# than inferred from this ledger. Ensure every generated child is present.
sp={int(x.split()[0]):int(x.split()[1]) for x in (P/'star7-med-layers.in.ledger').open()};assert {o for g,o in keys('star7-med-layers.in')}==set(sp);assert {sp[j] for j in sp}<={o for _,o in stars}
ss=keys('star7-med-sharp.in');assert ss<=keys('star7-med-layers.in');tags={int(v.split()[0]):int(v.split()[1]) for v in (P/'star7-med-A.in.ledger').open()};assert {o for g,o in keys('star7-med-A.in')}==set(tags);assert {(4,v) for v in tags.values()}<=ss
end=keys('star7-med-Am.in');assert end<=keys('star7-med-A.in');rr=reports([P/'star7-med-ex.log']);assert set(rr)==end and all(rr.values());print('mid deficit window 1421 domains: direct',sum(r.values()),'of 16 others 2 four-transfer, 1 nonstar direct, 13 full-star structure; star layers',len(sp),'->',len(ss),'->',len(tags),'->',len(rr),'all excluded')
fen=(P/'audit-near-weight7.log').read_text().splitlines();assert len(fen)==3 and all(x.endswith('original exhaustive family 0') for x in fen);print('all three initial low-weight domains independently matched vs integer price inequalities')
print('PASS: for a putative 18/7 six-cube cover, one nonunit weight is >=17/60; with two their sum is >=80/60=4/3.')
