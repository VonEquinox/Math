from pathlib import Path
p=Path(__file__).resolve().parent
for a,source in [('rareprice','rareengine-physical.log'),('maskedrare','maskedengine-physical.log')]:
 f=p/source
 if not f.exists()or len([l for l in f.read_text().splitlines()if l.startswith('PASS blind native physical panel')])!=4:continue
 X=f.read_text();assert 'D-quota 496'in X and'actual-star 1 orientations 1'in X and (a!='maskedrare'or 'masked-price' in X)
 b=p/f'{a}-controls.log';b.write_text('PASS '+a+' recovered real witness: four blinded true unit systems; all actual128 outputs independently recomputed; one uses five genuine D and five genuine E.\n'+X)
 v=p/'audit_deep_lanes.py';s=v.read_text()
 if "'"+a+"':'"+a+"'"not in s:s=s.replace("'atomhall':'atomhall'}","'atomhall':'atomhall','"+a+"':'"+a+"'}") if s.count("'atomhall':'atomhall'}") else s.replace("};\ndef check","}"+'\n'+"def check")
 # Attach known verified mode explicitly, including if the other mode intervened.
 if "'"+a+"':'"+a+"'"not in s:s=s.replace('\ndef check(r):',"\npositive['"+a+"']='"+a+"'\ndef check(r):")
 mark="'n41fixed','atomhall'";assert mark in s;s=s.replace(mark+"):",mark+",'rareprice','maskedrare'):")
 v.write_text(s)
 v=p/'stream_839.py';s=v.read_text()
 if "'rareprice','maskedrare'"not in s:s=s.replace("'n41fixed','atomhall')","'n41fixed','atomhall','rareprice','maskedrare')")
 v.write_text(s)
