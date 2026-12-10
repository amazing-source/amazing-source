import math
L7=math.log(7)
print('LOCAL (99-graph, proved dets): L-4(v): rank 30, det 2^21*7^m ; L3(v): rank 40, det 3^8*5^6*7^m')
print(' m | Hadamard mean-norm thresholds: L-4(v)  L3(v) | Minkowski/Hermite max lambda1^2 (gamma_n<=Blichfeldt)')
def blich(n): return 2/math.pi*math.gamma(2+n/2)**(2/n)
for m in range(22,31,2):
    a=(21*math.log(2)+m*L7)/30; b=(8*math.log(3)+6*math.log(5)+m*L7)/40
    mk=blich(30)*math.exp(a); mk3=blich(40)*math.exp(b)
    print(f'{m:2d} | {math.exp(a):6.2f} {math.exp(b):6.2f} | {mk:6.1f} {mk3:6.1f}')
print('GLOBAL: L_s rank 44 det 9*7^g ; L_r rank 54 det 11*7^g')
for g in range(34,46,2):
    a=(math.log(9)+g*L7)/44; b=(math.log(11)+g*L7)/54
    print(f'g={g} Hadamard mean norm needed < {math.exp(a):.2f} (L_s) {math.exp(b):.2f} (L_r); Minkowski lam1^2 <= {blich(44)*math.exp(a):.1f} (L_s) {blich(54)*math.exp(b):.1f} (L_r)')
print('forced: (A-3I)(e_w-e_u) in L_s: norm 42 (nonadj), 56 (adj); BvLS L_s actual min norm 30 (+-1 vectors, support 30)')
