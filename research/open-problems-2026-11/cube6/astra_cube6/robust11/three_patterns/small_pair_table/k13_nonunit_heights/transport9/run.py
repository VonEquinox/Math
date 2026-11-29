"""Reuse verified lossless high/low stream, replace only low executable by transporter+private-triple tests; receipts disjoint from original."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p.parent/'compressed_runner.py').read_text()
a="P=Path(__file__).resolve().parent;X=P/'k13m32';";b="P=Path(__file__).resolve().parent.parent;NEW=P/'transport9'/'receipts';NEW.mkdir(exist_ok=True);X=P/'k13m32';";assert s.count(a)==1;s=s.replace(a,b)
s=s.replace("dest=X/f'{ident}.done'", "dest=NEW/f'{ident}.done'")
s=s.replace("and not(X/f'{i}.done').exists()and i%parts", "and not(X/f'{i}.done').exists()and not(NEW/f'{i}.done').exists()and i%parts")
s=s.replace("for a,b in [(t/'src/high.cpp',hi),(t/'src/low.cpp',lo)]:run('g++','-O3','-std=c++17',a,'-o',b)","run('g++','-O3','-std=c++17',t/'src/high.cpp','-o',hi);run(sys.executable,'-B',P/'transport9/make.py',lo)")
if __import__('os').environ.get('CUBE13_LOCAL_CACHE'):
 generated="run('g++','-O3','-std=c++17',t/'src/high.cpp','-o',hi);run(sys.executable,'-B',P/'transport9/make.py',lo)"
 fast="hi=Path('/tmp/euler-c13-streamhi');lo=Path('/tmp/euler-c13-lowtr');assert hashlib.sha256(hi.read_bytes()).hexdigest()=='942c675e2ce1fce97550915c14ed60e9b2f142f05bd07c00dec0eacfff788931' and hashlib.sha256(lo.read_bytes()).hexdigest()=='519e25bd7149e1b3ba739c1cde2b9cbcecd2b46128a7a422950b0c2cd0b7cf50';"
 assert s.count(generated)==1;s=s.replace(generated,fast)
exec(compile(s,str(p/'run.py'),'exec'))
