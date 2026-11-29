"""Start true original native search for the ten-simple-line / ten-axis / pure A stratum. Specific prior ten-nine transfers are NEVER read automatically here."""
from pathlib import Path
p=Path(__file__).resolve().parent;Z=p/'ten_ten'
s=(p/'ten_nine_native_atlas.cpp').read_text().replace('for(int da=2;da<=4;da++)','for(int da=1;da<=4;da++)').replace('string suf="_a"','string suf="_pure_a"').replace('h<=13','h<=14');(Z/'nativeAtlas.cpp').write_text(s)
s=(p/'ten_nine_real_native.py').read_text().replace("/'ten_nine'","/'ten_ten'").replace('11<=h<=13','11<=h<=14').replace('len(Z)==9','len(Z)==10')
a=s.index(' from ten_nine_star_driver import complete');b=s.index(";print('physical source classes complete",a);s=s[:a]+" rem={i for i in ids if D[0][i]and D[1][i]}"+s[b:];s=s.replace("tag=f't9","tag=f't0").replace("name=f't9p","name=f't0p");(p/'ten_ten_real_native.py').write_text(s)
