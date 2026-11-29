from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent
s=(h/'joint_stress_hall.hpp').read_text();key='bool JSclose(M used,UM*eq)';assert s.count(key)==1;s=s.replace(key,'#include "physical_ten_gate.hpp"\n'+key);p=s.rfind('return true;}');assert p>0;s=s[:p]+s[p:].replace('return true;}','return physEligible(row,used,taken,freeT);}',1);(h/'joint_stress_tenfiltered.hpp').write_text(s)
s=(h/'eight_ten_cone.hpp').read_text().replace('#include "joint_stress_hall.hpp"','#include "joint_stress_tenfiltered.hpp"');(h/'eight_ten_cone_physical.hpp').write_text(s)
s=(h/'gale_eightP_ten.cpp').read_text().replace('#include "eight_ten_cone.hpp"','#include "eight_ten_cone_physical.hpp"').replace('{gread();limit0=', '{gread();physRead();limit0=').replace('JSadd=JSreject=0;','phtested=phkill=phfield=0;JSadd=JSreject=0;').replace('<<N<<" virtual-contraction-rejections "','<<N<<" ten-class-treatments "<<phtested<<" ten-class-cuts "<<phkill<<" strict-exact-class-cuts "<<phfield<<" virtual-contraction-rejections "');(h/'gale_eightP_physical.cpp').write_text(s);subprocess.run(['g++','-std=c++17','-O3',h/'gale_eightP_physical.cpp','-o','/tmp/ico_8phys'],check=True)
