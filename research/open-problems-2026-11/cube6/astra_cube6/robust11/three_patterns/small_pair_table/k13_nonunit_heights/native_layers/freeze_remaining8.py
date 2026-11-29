"""Fresh native description and proof scope; rederive key space from maximal catalogue and 7 physical unit projective layers, then read only complete receipts."""
import ast,contextlib,io,json,sys
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent;k=p.parent;x=k/'k13m32';geom=p.parents[5]/'astra_clifton4/real_orbits6.tsv'
src=(k/'audit_phase.py').read_text();a=src.index(' rr=json.loads(');b=src.index('assert keys==set(js)',a);src=src[:a]+src[b:];src=src.split(";print(k,m,")[0];L=[]
for phase in (0,1):
 sys.argv=[str(p),str(x),'13','32',str(geom),'8',str(phase)];g={'__file__':str(p/'freeze_remaining8.py')};exec(compile(src,'from all seven native integer types and maximal data','exec'),g);L.append(len(g['keys']))
assert L==[263,1199],L
sys.argv=['ledger_ext','8','1'];g={};out=io.StringIO()
with contextlib.redirect_stdout(out):exec(compile((p/'ledger_ext.py').read_text(),'ledger_ext','exec'),{'__file__':str(p/'ledger_ext.py')})
s=out.getvalue();print('from the actual native catalogue, independently complete h=8 grouped shape counts, pure/mixed:',L);print(s,end='');j=json.loads((x/'all.json').read_text());o=ast.literal_eval(s.splitlines()[-1][7:]);assert all(j[i][7]==8 and not j[i][9][0] and not j[i][11]for i in o);print('unresolved physical high types (#5,#41,#32), independent ranges', [[min(j[i][r]for i in o),max(j[i][r]for i in o)]for r in (1,2,3)]);print('remaining frequency by #5', sorted(Counter(j[i][1]for i in o).items()),'by #41',sorted(Counter(j[i][2]for i in o).items()),'by #221',sorted(Counter(j[i][4]for i in o).items()))
