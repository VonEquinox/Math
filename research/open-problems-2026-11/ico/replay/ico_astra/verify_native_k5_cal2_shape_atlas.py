from pathlib import Path
src=(Path(__file__).resolve().parent/'verify_native_k5_cal1_quota.py').read_text();exec(src[:src.index('A,R0=gen')]);out2=t/'cal2/shapeAtlas';sh=int(sys.argv[1])if len(sys.argv)>1 else 0;mo=int(sys.argv[2])if len(sys.argv)>2 else 1;glob=sorted(set(RR)|{0});tot=0
for j,E in enumerate(glob):
 if j%mo!=sh:continue
 eq=sum([AA[i]for i in reversed(range(10))if not E>>i&1],[]);allowed=aa^sum(1<<j for i,j in enumerate(fx)if E>>i&1);r,R=gen(eq,allowed);fi=(out2/f'{E}.txt').read_text().splitlines();x,y=map(int,fi[0].split());assert len(r)==x and len(R)==y and set(map(int,fi[1].split()))==r and{tuple(map(int,l.split()))for l in fi[2:]}==R;tot+=1;print('PASS symmetric source class on native fixed faces',E,x,y,flush=True)
assert sum(len(gr[str(m)])if m else 1 for m in glob)==1024;print('PASS complete shard',sh,mo,'genuine base types',tot,'from',len(glob),'orbits for 1024 true potential defect masks',flush=True)
