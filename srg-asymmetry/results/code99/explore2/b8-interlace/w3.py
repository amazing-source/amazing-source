import numpy as np, random, sys
sys.path.insert(0,'.')
from gen3 import base, rand_match
import sympy
rng=random.Random(5)
mu,nu=rand_match(rng),rand_match(rng); phi=list(range(12)); rng.shuffle(phi)
F=np.array(base(mu,nu,phi))[:39,:39]
ev,V=np.linalg.eigh(F)
print(np.round(ev[-6:],4),np.round(ev[:6],4))
M=sympy.Matrix(F.tolist())-3*sympy.eye(39)
ns=M.nullspace()
for n in ns:
    n=n*sympy.ilcm(*[x.q for x in n]); print(list(n))
print('mu',mu,'nu',nu,'phi',phi)
