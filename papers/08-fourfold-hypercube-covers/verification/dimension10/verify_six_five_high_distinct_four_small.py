"""Independent exact physical three-label test of the dyadic small (3^4,2,1) symbol."""
exec(open(__file__.replace('verify_six_five_high_distinct_four_small','verify_six_two_high_jets')).read().split('for run in range(16):')[0])
for i in range(20):
 U,V,P,M,D1,D2,h=[lin() for j in range(7)];T=U+2*P
 X=half(half(half(U)));Y=half(half(half(V)));F3=half(half(T));L=half(M)
 E1=-T+2*V+4*D1;E2=2*(U+V)+4*D2;F1=h-E2-F3;F2=h-E1-F3
 expr=4*jet([X,F1-X,Y,F2-Y,L,F3-L],h)
 a=expr.coeff_monomial((1,1,1));b=1
 for x in xs:b*=int((U+V).coeff_monomial(x))%2
 assert a.q==1 and int(a)%2==b,(a,b)
 D=U+V; K=half(D*D-A(D,2));expected=D*K+U*U*(D1+h+M)+V*V*(D2+P+V+U)+V*P*P
 check(expr, expected)
print('PASS: 20 exact jets; both the full next-bit identity (all coefficients) and triple-distinct specialization agree.')
