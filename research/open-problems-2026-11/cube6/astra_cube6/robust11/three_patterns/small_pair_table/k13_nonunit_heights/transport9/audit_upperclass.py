"""Independently re-enumerate a named whole native coefficient class; requires every exact full-lower receipt in that class, never treats missing as NO."""
from pathlib import Path
import sys
mode=sys.argv.pop(); assert mode in ('two_fives','few_41')
pred={'two_fives':'a>=2','few_41':'b<=3'}[mode]
s=(Path(__file__).resolve().parent.parent/'audit_phase.py').read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('P=w1+w-20*k-h;T=t1+t-35*k','if not ('+pred+'):continue\n     P=w1+w-20*k-h;T=t1+t-35*k')
sub('if h!=Hgoal or bool(R[0])!=phase:continue','if h!=Hgoal or bool(R[0])!=phase or not ('+pred+'):continue')
sub("rr=json.loads((X/f'{i}.done').read_text());","f=X/f'{i}.done';f=f if f.exists()else X.parent/'transport9/receipts'/f.name;rr=json.loads(f.read_text());")
print('exact native class',mode)
exec(compile(s,'independent 7-class selective audit','exec'))
