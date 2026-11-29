from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent;s=(h/'eight_private_monomial_gate.hpp').read_text().replace('if(mPrinted[what])return;mPrinted[what]=true;','static int wt[4]={};if(what!=3||++wt[what]>600)return;mPrinted[what]=true;');(h/'eight_monomial_witness_gate.hpp').write_text(s);s=(h/'eight_cone_monomial.hpp').read_text().replace('eight_private_monomial_gate.hpp','eight_monomial_witness_gate.hpp');(h/'eight_cone_witsample.hpp').write_text(s);s=(h/'gale_eightP_monomial.cpp').read_text().replace('eight_cone_monomial.hpp','eight_cone_witsample.hpp');(h/'gale_eightP_witsample.cpp').write_text(s);subprocess.run(['g++','-O3','-std=c++17',h/'gale_eightP_witsample.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_8wps'],check=True)
from eight_selected_physical import data
import os
subprocess.run(['/tmp/ico_8wps','140000','8'],input=data({4262}),text=True,cwd=h,env=dict(os.environ,ICO_MINFAILED='10',ICO_PHYSICAL_TEN='0'),check=True)
