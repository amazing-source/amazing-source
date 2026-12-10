import numpy as np, random, sympy
rng = random.Random(5)
def rand_match():
    p = list(range(12)); rng.shuffle(p); m = [0]*12
    for i in range(0,12,2): m[p[i]] = p[i+1]; m[p[i+1]] = p[i]
    return m
def H(mu, nu, phi):
    n = 39; A = np.zeros((n,n), int)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1); e(0,2); e(1,2)
    for P in range(12):
        e(0,3+P); e(3+P,3+(P^1)); e(1,15+P); e(2,27+P); e(3+P,15+P); e(3+P,27+P)
        e(15+P,15+mu[P]); e(27+P,27+nu[P]); e(15+P,27+phi[P])
    return A
if __name__=='__main__':
    mu,nu=rand_match(),rand_match(); phi=list(range(12)); rng.shuffle(phi)
    A=H(mu,nu,phi)
    M=sympy.Matrix(A.tolist())
    for lam in (-4,3):
        ns=(M-lam*sympy.eye(39)).nullspace()
        print('lambda',lam,'nullity',len(ns))
        for v in ns:
            print(' ',[int(x*sympy.ilcm(*[sympy.fraction(y)[1] for y in v])) for x in v])
    print(np.round(np.linalg.eigvalsh(A.astype(float)),4))
