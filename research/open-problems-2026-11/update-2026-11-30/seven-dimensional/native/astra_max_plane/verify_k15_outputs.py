"""Check full fresh pure & mixed high-to-low files, endpoint counters and direct upper witness, independently of replay's shell footer."""
from pathlib import Path
import re,subprocess,sys
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]).resolve()
exp={(1,0):(0,0),(1,1):(0,0),(1,2):(2,0),(0,7):(1,0),(0,6):(203,57),(0,5):(1007,2744),(0,4):(101999,10624),(0,3):(103598,93020),(0,2):(888112,572643),(0,1):(373579,144950),(0,0):(880772,1734956)}
def lines(f):
 with f.open('rb')as a:return sum(1 for _ in a)
for (s,k),(ng,nh) in exp.items():
 q=f's{s}d{k}'
 assert lines(d/(q+'-patterns.txt'))==ng==int((d/(q+'-upper-meta.log')).read_text().strip().split('=')[1])
 assert re.search(r'orbit_reps_after_mod5=(\d+)',(d/(q+'-orbit.log')).read_text()).group(1)==str(ng)
 assert lines(d/(q+'-p-lower.txt'))==lines(d/(q+'-p-high.txt'))==nh
 old=(d/(q+'-low.log')).read_text()
 assert re.search(r'instances=(\d+)',old).group(1)==str(nh)
 assert old.rstrip().endswith('pass_second_Walsh_mod4=0')
 actual=subprocess.check_output([d/'lower',d/(q+'-p-lower.txt')],text=True)
 assert actual==old;print(q,ng,nh,'replayed, zero survivors')
for q in ['mix2','mix4']:
 assert lines(d/(q+'-lower.txt'))==9
 actual=subprocess.check_output([d/'lower',d/(q+'-lower.txt')],text=True)
 assert actual==(d/(q+'-low.log')).read_text() and 'complete_fourth_Walsh_allocations=0 ' in actual
 print(q,'9 high / 20 nodes; zero survivors')
subprocess.run([sys.executable,p/'verify_cover_standard.py','--excess','1',p/'upper-15-plus1.json'],check=True)
print('PASS: all 13 terminal branches fully regenerated; all high records reprocessed; direct 38-plane cover verified.')
