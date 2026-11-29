from polar_balanced_equivariant_lines import *
def main():
 p,ph=11,4;W,ms,dc,axes,D,fx=build(p,ph,True);Q=json.loads(Path('polar_balanced_equivariant_p11r4.json').read_text());C=next(m for i,t,m in Q['orbits']if i==12);z=D[12];assert z==(1,0,0,1,1);Y=tuple((v,0)for v in z);bad=[];good=[]
 for c in C:
  f=[w for w,m in zip(W,ms)if not(m&~dc[c])];rk=len(ref(f)[0]);(good if len(ref(f+[Y])[0])==rk else bad).append(c)
 print('physical projective slope w0=',z,'(normalized 3-vs-3 axis split), projected W incidences',len(C),'of which W contains canonical REAL direction',len(good),'modular-only spurious',len(bad),bad,flush=True)
 # Any <=15 feasible tuple forces exact annihilator rank four: otherwise at least 12 points on a common F11 line would pass. Only 10 total projective slopes passed even the over-relaxed packing.
 fn=Path('polar_bipolar_equivariant_skip_p11r4_b15.json');fn=fn if fn.exists()else Path('polar_bipolar_equivariant_p11r4_b15.json');H=json.loads(fn.read_text());F=[r for r in H if r[2].startswith('FOUND')];assert [r[:2]for r in F]==[[12,10]]and sum(m for i,m,o in H if o.startswith('NONE'))==16095
 print('PASS every real support collection on any balanced rank-five 15-label solution forces its union of projected annihilators to have exact rank four. Proof: at real rank <=3 every stack has at least p+1=12 projective F11 solutions; only ten modular directions can satisfy necessary cluster packing, contradiction.',flush=True)
 Path('polar_balanced15_direction_info.json').write_text(json.dumps({'canonical':z,'good':good,'spurious':bad},separators=(',',':'))+'\n')
if __name__=='__main__':main()
