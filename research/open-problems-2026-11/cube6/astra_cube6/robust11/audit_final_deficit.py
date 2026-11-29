"""Ledger audit only: don't call this a full rerun of every expensive finite proof."""
from pathlib import Path
from subprocess import run, PIPE
from sys import executable
p=Path(__file__).resolve().parent
def assert_log(name,last):
 lines=(p/name).read_text().splitlines();assert any(last in l for l in lines),(name,last)
def cmd(file,*arg):
 r=run([executable,'-B',file,*arg],cwd=p,stdout=PIPE,text=True,check=True);print(r.stdout.strip());return r.stdout
cmd('two_cycle_witness.py');assert_log('replay-fresh.log','PASS');assert_log('p17-verified-initial.log','eligible 38049 integer rays 1731 strict integer closures 33757 remaining 4292');assert_log('p17-full-shadow.log','TOTAL shadow queries 4292 exact exclusions 4292 open 0 nodes 528736');assert_log('p18-labelfull-replay.log','TOTAL closed 761 cap-open 0');
for r in [9,10,11,12,13,14,15,16,17]:cmd('audit_small_profiles.py',str(r),f'p{r}global.in')
for r in [10,11,12]:assert_log(f'p{r}-join.log','COMPLETE mod3 degree join')
cmd('audit_higher_window.py','13','p13-easy','p13-bal.log');cmd('audit_higher_window.py','13','p13-necessary','p13-mark-final.log');cmd('audit_higher_window.py','14','p14-soft','p14-soft-bal.log','p14-hard-free.log','p14-b1-free.log','p14-last-hard.log','p14-extra-hard.log')
for r,stem,mode,fs in [(15,'p15-shadow-rest','selected','p15-shadow-rest p15-shadow-gaplook p15-shadow-midlook p15-shadow-tailfast p15-shadow-taillook p15-shadow-end2 p15-last148'),(16,'p16-shadow-full','full','p16-shadow-full p16-shadow-earlyfast p16-shadow-midfast p16-shadow-tailfast p16-shadow-lastfast p16-shadow-endfast')]:
 logs=[x+'.log'for x in fs.split()];a=cmd('audit_shadow_cover.py',str(r),stem,mode,*logs);assert 'remaining 0 in 0 graphs and 0 signed types' in a;b=cmd('final_shadow_ledger.py',str(r),*logs);assert 'uncovered even including global spectral certificates 0 unclosed graph classes 0' in b
print('PASS FINAL DEFICIT 3 witness plus coverage ledger. See the proof pages for indispensable nonunit, lower-cut, and upper-cut lemmas and fresh replay commands; not an all-tree re-execution.')
