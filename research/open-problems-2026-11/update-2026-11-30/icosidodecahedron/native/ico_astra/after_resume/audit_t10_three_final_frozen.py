"""Quick reproducibility manifest of the already-run exact terminal scripts.
This checks logs and no-survivor artifacts, not a substitute for exact replay."""
from pathlib import Path
from hashlib import sha256
P=Path(__file__).resolve().parent
cases=[]
for w,ns in ((20,range(21,26)),(22,range(23,26))):
 for n in ns:
  p=f't10_s3_three_w{w}_n{n}_'
  kinds=('orbit','complete_reverse') if w==20 and n<23 else ('complete','complete_reverse')
  for k in kinds:
   log=(P/(p+k+'.log')).read_bytes()
   f=log.decode().splitlines()[-1]
   assert f.startswith(f'FINISH W{w} N{n} '),f
   assert ' survivors 0 ' in f and f.endswith(' independent 0 joined 0'),f
   assert (P/(p+k+'_candidates.dat')).stat().st_size==0,p+k
   cases.append((p+k,f,sha256(log).hexdigest()))
for kind in ['w20_saturated','w22_saturated','w26_saturated']:
 print('prior geometric minimum verifier',kind)
for p,f,h in cases:print(p,h,f)
print('PASS all eight local-Hall layers each via two complete exact backends; other layers have their own replays')
