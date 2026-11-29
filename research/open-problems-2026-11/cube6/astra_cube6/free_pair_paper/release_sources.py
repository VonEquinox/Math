"""Make a source-only folder, not an archive, and never include build artefacts or raw case files."""
from pathlib import Path
from hashlib import sha256
from shutil import copyfile
p=Path(__file__).resolve().parent;o=p.parent/'free_pair_release';o.mkdir(exist_ok=True)
names=list(p.glob('*.md'))+[p/'.gitignore',p/'reproduce.py']+list((p/'include').glob('*.hpp'))+list((p/'src').glob('*.cpp'))+list((p/'proof').glob('*.py'))+list((p/'proof').glob('*.cpp'))+list((p/'expected').glob('*.txt'))
manifest=[];num=sz=0
for f in sorted(names):
 k=f.relative_to(p);d=o/k;d.parent.mkdir(parents=True,exist_ok=True);copyfile(f,d);manifest.append(sha256(d.read_bytes()).hexdigest()+'  '+str(k));num+=1;sz+=d.stat().st_size
(o/'SOURCE_SHA256SUMS').write_text('\n'.join(manifest)+'\n')
print('Source distribution',num,'files',sz,'bytes plus SHA256 manifest. Generated input, binaries and 2668 detailed outputs are deliberately not bundled, and are reproduced by the entrypoint.')
