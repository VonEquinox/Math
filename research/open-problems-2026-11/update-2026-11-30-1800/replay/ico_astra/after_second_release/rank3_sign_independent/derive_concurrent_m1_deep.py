from pathlib import Path
p=Path(__file__).resolve().parent
z=(p/'derive_generic_deep.py').read_text()
z=z.replace("generic_one_big_wide_physical.cpp","concurrent_m1_transverse_physical.cpp")
# The chord first-pass keys are replaced by terminal keys, not appended twice.
z=z.replace("a=ss.index(' cin>>n;\\n for(idx=0;'","a=ss.index(' cin>>n;key.resize(n);'")
if "cin>>n;key.resize(n)" not in z:
 z=z.replace("a=ss.index(' cin>>n;\\n for(idx=0;'", "a=ss.index(' cin>>n;key.resize(n);'")
z=z.replace("a=ss.index(' cin>>n;\\n for(idx=0)'","a=ss.index(' cin>>n;key.resize(n);'")
z=z.replace("a=ss.index(' cin>>n;\\n for(idx=0;',","a=ss.index(' cin>>n;key.resize(n);',")
# Original parser starts at first 'cin>>n' selecting inventory count. Here a
# distinct line precedes it for the chord seed, which must be discarded.
a=z.index("a=ss.index(' cin>>n;");b=z.index(',ss.index',a)
z=z[:a]+"a=ss.index(' cin>>n;key.resize(n);'"+z[b:]
z=z.replace('generic_one_big_wide_', 'concurrent_m1_transverse_')
z=z.replace('py=py.replace(','''x=py.index('P0=sorted(');y=py.index('for U in I:Z0.extend(U)',x)
py=py[:x]+"Z0.append(len(I))\\n"+py[y:]
py=py.replace(''',1)
g={'__file__':str(p/'derive_concurrent_m1_deep.py')}
exec(z,g)
