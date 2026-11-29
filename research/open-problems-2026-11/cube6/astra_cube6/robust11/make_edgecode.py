from pathlib import Path
for src,out in [('ternary_link.cpp','ternary_edge.cpp'),('ternary_link_sig.cpp','ternary_edge_sig.cpp')]:
 s=Path(src).read_text().replace('Tot globalSolve','#include "edgecode.hpp"\nTot globalSolve').replace('tr.rec(127,E);','EdgeEnum v(tr,E);v.go();');Path(out).write_text(s)
s=Path('link_control.cpp').read_text().replace('"ternary_link.cpp"','"ternary_edge.cpp"').replace('tr.rec(127,B);','EdgeEnum e(tr,B);e.go();');Path('edge_control.cpp').write_text(s)
