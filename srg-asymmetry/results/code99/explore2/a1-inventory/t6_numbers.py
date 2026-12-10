import math
from math import comb, log
l7=lambda x: log(x)/log(7)
print('log7 C(99,44)=%.2f ; g >= log7(C/9) = %.2f'%(l7(comb(99,44)), l7(comb(99,44)/9)))
print('Hadamard on dual frame: g >= %.2f (L_s), %.2f (L_r)'%(l7((9/4)**44/9), l7((99/54)**54/11)))
for g in (34,36,38,40,42):
    print('g=%d: global mean-norm threshold det(L_s)^(1/44)=%.2f ; local det(L-4(v))^(1/30)=7^((g-14)/30)=%.2f ; E[p_U^2]=7^(g-%.2f)=%.1f'%(g,(9*7**g)**(1/44),7**((g-14)/30),l7(comb(99,44)/9),7**(g-l7(comb(99,44)/9))))
print('explicit norms 42/56: log7 = %.2f/%.2f; det M_s=9*7^(88-g): Hadamard 42^44 -> g >= %.1f'%(l7(42),l7(56),88-l7(42**44/9)))
