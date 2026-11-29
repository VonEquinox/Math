from pathlib import Path
p=Path(__file__).resolve().parent/'nativeGraph'
for f in ['K4_independent.log','K5_independent_shores.log','K5hingeChainCold.log','k5eqdrat.log']:
 q=(p/f).read_text();assert 'PASS'in q and('s VERIFIED'in q if f in['K4_independent.log','K5_independent_shores.log','k5eqdrat.log']else 'five horizontal levels'in q);print(f,*[v for v in q.splitlines()if v.startswith('PASS')][-2:],sep='\n',flush=True)
for f in ['K5twosat.log','K5twoHsat.log','K5midsat.log']:
 q=(p/f).read_text()if (p/f).exists()else'';res=next((z for z in q.splitlines()if z.startswith(('s ','c UNKNOWN'))),'no terminal result');print('conditional 9-label residual',f,res,flush=True)
