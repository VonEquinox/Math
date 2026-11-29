from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;o=Path(sys.argv[1]);raw=len(sys.argv)>2 and sys.argv[2]=='raw';q=(p/'build_modfive_incidence.py').read_text();marker="s=(p/'lean_signed_native.cpp').read_text();";assert q.count(marker)==1;ad="""late=late.replace('bool anyOrient(int i,unsigned phase){','#include "'+str(p/'affine_y_orient.hpp')+'"\\nbool anyOrient(int i,unsigned phase){').replace('if(!anyOrient(0,key))continue;','if(!AF::exact((1u<<Y)-1))continue;');
"""
q=q.replace(marker,ad+marker).replace('<<" Mod5-looks "<<','<<" affine-solve "<<PQ::LY::AF::cg<<" affine-orient "<<PQ::LY::AF::immediate<<" forced-pair "<<PQ::LY::AF::forced<<" Mod5-looks "<<');exec(compile(q,str(p/'build_modfive_incidence.py'),'exec'),{'__file__':str(p/'build_modfive_incidence.py'),'__name__':'__main__'})
