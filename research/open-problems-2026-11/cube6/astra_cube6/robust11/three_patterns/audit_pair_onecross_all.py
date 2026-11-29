from pathlib import Path
from ast import literal_eval
import subprocess,sys
p=Path(__file__).resolve().parent
def run(a):subprocess.run([sys.executable,'-B',str(p/'audit_projected_families.py'),*a],check=True)
run(['onecross','5','4','3']);run(['h2double'])
ls=[literal_eval(l)for l in(p/'h2zero/families.txt').read_text().splitlines()];ids=[i for i,(g,ix,*z)in enumerate(ls)if g!=4 and z[0]>0];assert ids==list(range(5))
# Only import definitions before CLI. No solver results are inferred from the existence of a file.
lib=(p/'audit_projected_families.py').read_text().split("deep='--streams'in sys.argv")[0];exec(lib);deep='--streams'in sys.argv
report('actual h=2, one cross, nonempty extra away rows, zero singleton excess',('h2fast','h2zero'),[f'f{i}'for i in ids],True)
print('PASS: on all h=2,3,4,5 a putative 27-sheet system uses at least two distinct crossing cuts; h=2 exactly two.')
