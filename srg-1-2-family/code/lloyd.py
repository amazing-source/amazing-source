"""Lloyd polynomial vs SRG eigenvalues for the 'Hamming-ball' SRGs  SRG(|B_2(H(n,q))|, n(q-1), q-2, 2).

Claim (checked symbolically for general n, q): the eigenvalues theta of such an SRG and the zeros w of the
Lloyd polynomial Psi_2(x) = K_2(x-1; n-1, q) of a putative perfect 2-error-correcting code of length n over
an alphabet of size q are related by  theta = n(q-1) - q*w.
"""
import sympy as sp
n, q, x, th = sp.symbols('n q x theta')

def kraw(j, xx, N, Q):
    i = sp.symbols('i')
    return sum((-1)**ii * (Q - 1)**(j - ii) * sp.binomial(xx, ii) * sp.binomial(N - xx, j - ii) for ii in range(j + 1))

lloyd = sp.expand(sp.expand_func(kraw(2, x - 1, n - 1, q)))     # Psi_2(x)
k = n*(q - 1); lam = q - 2; mu = 2
srg_char = th**2 - (lam - mu)*th - (k - mu)                    # (A-rI)(A-sI) = mu J  on 1-perp
sub = sp.expand(lloyd.subs(x, (k - th)/q))
ratio = sp.simplify(sub / srg_char)
print('Psi_2((k-theta)/q) / (theta^2-(lam-mu)theta-(k-mu)) =', sp.factor(ratio))
assert sp.simplify(sp.diff(ratio, th)) == 0
# sphere-packing number
v = 1 + k + k*(k - 1 - lam)/mu
print('v =', sp.factor(sp.expand(v)), '  ball =', sp.factor(sp.expand(1 + n*(q-1) + sp.binomial(n,2)*(q-1)**2)))
# q = 3 specialisation: Lloyd zeros in terms of Delta
D = sp.symbols('Delta', positive=True)
w = sp.solve(sp.expand(lloyd.subs({q: 3, n: (D**2 + 7)/8})), x)
print('q=3 Lloyd zeros:', [sp.factor(z) for z in w])
for Dv in [1, 3, 7, 9, 21, 63]:
    zs = [z.subs(D, Dv) for z in w]
    print(f'  Delta={Dv:2d}  n={(Dv*Dv+7)//8:4d}  Lloyd zeros={zs}  integral={all(z.is_integer for z in zs)}')
