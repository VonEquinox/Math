from pathlib import Path
import sys,os
c=Path(__file__).resolve().parent;K=c.parent;T=K/'transport9';s=(T/'short.py').read_text()
s=s.replace("t=Path(__file__).resolve().parent","t=Path(__file__).resolve().parent.parent/'transport9'")
s=s.replace("NEW=D0/'receipts'","NEW=D0.parent/'boundary_link'/'receipts'")
s=s.replace("'/tmp/euler-c13-lowtr'","'/tmp/euler-13link-fast'")
s=s.replace("if dest.exists() or (X/f'{i}.done').exists():continue","if dest.exists() or (not os.environ.get('FORCE_PRIMARY') and ((X/f'{i}.done').exists()or (p/'transport9'/'receipts'/f'{i}.done').exists())):continue")
assert "boundary_link" in s;exec(compile(s,str(c/'quick_link.py'),'exec'))
