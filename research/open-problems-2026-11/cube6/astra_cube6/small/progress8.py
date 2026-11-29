from pathlib import Path
def key(l):return tuple(map(int,l.split()[:2]))
O={key(l) for l in open('sig8-phase0.in')};B={key(l) for l in open('sig8-mom2.in')};C={}
for name in ('sig8-phase0.log','sig8-cuttrial.log','sig8-cutall.log','sig8-hardnow.log','sig8-top.log','sig8-mid.log'):
 f=Path(name)
 if not f.exists():continue
 for l in f.open():
  if ' opt ' not in l:continue
  x=l.split();k=(int(x[0]),int(x[2]));C[k]=C.get(k,False) or x[x.index('closed')+1]=='1'
remaining=B-{k for k,b in C.items() if b};g={i for i,j in remaining}
print(f'{len(O)} root-feasible strata; {len(B)} pass integer moment quotas; {len(B)-len(remaining)} additional strata closed exhaustively; {len(remaining)} strata across {len(g)} graphs still open, {681-len(g)}/681 graph roots closed')
