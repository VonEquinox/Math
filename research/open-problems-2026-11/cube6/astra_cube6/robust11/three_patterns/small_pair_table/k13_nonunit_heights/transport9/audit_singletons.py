"""Verify the whole nonzero singleton-excess stratum from independent 7-class enumeration and all ordinary/transport receipts."""
from pathlib import Path
s=(Path(__file__).resolve().parent.parent/'audit_phase.py').read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('for ss in cw(range(7),ns):','if ns==0:continue\n   for ss in cw(range(7),ns):')
sub('if h!=Hgoal or bool(R[0])!=phase:continue','if h!=Hgoal or bool(R[0])!=phase or not s:continue')
sub("rr=json.loads((X/f'{i}.done').read_text());","f=X/f'{i}.done';f=f if f.exists()else X.parent/'transport9/receipts'/f.name;rr=json.loads(f.read_text());")
exec(compile(s,'independent 7-class audit, positive singleton excess','exec'))
