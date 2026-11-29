"""Stage source only, with no binaries and no dependence on the previous studies."""
from pathlib import Path
import shutil
p=Path(__file__).resolve().parent.parent;src=p.parents[1];o=src/'free_pair_paper'
for d in [o,o/'include',o/'src',o/'proof',o/'data',o/'expected'] :d.mkdir(exist_ok=True)
# In actual source the old demonstration executables were macro-renamed. Drop these unused main functions.
unit=(src/'upper_independent.cpp').read_text().split('vector<pair<R,int>> defects()')[0];edge=(src/'lower_exact.cpp').read_text().split('int main(int ac,')[0];nat=(p/'generic_second_low.cpp').read_text().split('int main(int ac,')[0]
(o/'include'/'unit_columns.hpp').write_text(unit);(o/'include'/'primal_recover.hpp').write_text(edge);(o/'include'/'native_search.hpp').write_text(nat)
for f,nm in [('pair_unified_high.cpp','high.cpp'),('pair_unified_low_checked.cpp','low.cpp')]:
 s=(p/f).read_text().replace('"../../upper_independent.cpp"','"../include/unit_columns.hpp"').replace('"../../lower_exact.cpp"','"../include/primal_recover.hpp"').replace('"generic_second_low.cpp"','"../include/native_search.hpp"');s='\n'.join(l for l in s.splitlines()if not l.startswith(('#define main ','#undef main')))+'\n';(o/'src'/nm).write_text(s)
shutil.copy2(src.parent/'astra_clifton4'/'real_types.cpp',o/'src'/'maximal_real.cpp')
for name in ['catalog.py','outer_audit.py','shape_audit.cpp','positive.py','run.py','audit.py']:
 s=(p/'unified'/name).read_text().replace("base.parents[2]/'astra_clifton4/real_orbits6.tsv'","base/'data/real_orbits6.tsv'").replace("p.parent.parents[2]/'astra_clifton4/real_orbits6.tsv'","p.parent/'data/real_orbits6.tsv'").replace("base/'pair_unified_high'","base/'bin/high'").replace("base/'pair_unified_low_checked'","base/'bin/low'").replace("p/'shape_audit'","p.parent/'bin/shape_audit'");(o/'proof'/name).write_text(s)
shutil.copy2(p/'ALL_ANCHORS_LOCAL_ZH.md',o/'ALL_ANCHORS_LOCAL_ZH.md');shutil.copy2(p/'PRESERVE_TWO_HOLES_ZH.md',o/'PRESERVE_TWO_HOLES_ZH.md')
proof=(p/'verify_pair_zero.py').read_text();proof=proof[:proof.index("#",proof.index('assert len(rows)'))] if False else proof[:proof.index('def bins') if 'def bins'in proof else proof.index('for m in') if 'for m in' in proof else len(proof)]
# The hand upper bound does not access any proof ledger: encode it separately.
(o/'proof'/'upper28.py').write_text('''from collections import Counter
rows=[(1,1,0,0,0,0,0)]*3
for A,b in [((1,1),(1,1,-1,-1,0)),((1,-1),(1,0,1,0,0)),((0,0),(1,1,1,-1,0)),((0,0),(1,0,1,0,0)),((-1,1),(1,1,0,0,0))]:
 rows.extend(A+b[j:]+b[:j] for j in range(5))
assert len(rows)==28 and all(len(c)==7 and sum(c)==2 for c in rows)
y=[sum(sum(c[j]for j in range(6)if s>>j&1)==1 for c in rows)for s in range(64)]
assert y[0]==y[3]==0 and min(y[s]for s in range(64)if s not in (0,3))==11 and Counter(y)=={0:2,11:30,12:30,13:2}
print('PASS 28 native planes (five cycles and three copies), all 64 points checked, actual pair-hole multiplicity zero.')
''')
shutil.copy2(p/'unified'/'all-2668-before-outer.log',o/'expected'/'original-audit.txt');shutil.copy2(p/'unified'/'outer-independent.log',o/'expected'/'outer-audit.txt');shutil.copy2(p/'unified'/'positive.log',o/'expected'/'positive.txt')
