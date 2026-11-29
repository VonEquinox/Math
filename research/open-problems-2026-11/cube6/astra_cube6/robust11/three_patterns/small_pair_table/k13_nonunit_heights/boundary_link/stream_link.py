from pathlib import Path
import sys,os
c=Path(__file__).resolve().parent;K=c.parent;T=K/'transport9';s=(T/'run.py').read_text();s=s.replace("p=Path(__file__).resolve().parent;","p=Path(__file__).resolve().parent.parent/'transport9';")
s=s.replace("P/'transport9'/'receipts'","P/'boundary_link'/'receipts'")
s=s.replace("and not(NEW/f'{i}.done').exists()and i%parts","and not(NEW/f'{i}.done').exists()and (not(P/'transport9'/'receipts'/f'{i}.done').exists()or os.environ.get('FORCE_PRIMARY'))and i%parts")
a=s.index(' fast="hi=Path(');b=s.index('\n assert s.count(generated)',a);s=s[:a]+''' fast="hi=Path('/tmp/euler-c13-streamhi');lo=Path('/tmp/euler-13link-fast');assert hashlib.sha256(hi.read_bytes()).hexdigest()=='942c675e2ce1fce97550915c14ed60e9b2f142f05bd07c00dec0eacfff788931'and lo.exists();"'''+s[b:]
s=s.replace("P/'transport9/make.py'","P/'boundary_link/link_fast.py'");exec(compile(s,str(c/'stream_link.py'),'exec'))
