import sys, numpy as np
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
import flint
A=np.array(bvls(),dtype=np.int64); n=243
I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
S=J-I-2*A
def rk(M,p): return flint.nmod_mat(n,n,[int(x)%p for x in M.flatten()],p).rank()
print('rk3 A-I',rk(A-I,3),'rk3 S',rk(S,3),'rk3 A+5I',rk(A+5*I,3))
print('(A-I)^2 mod3 == 2J', (((A-I)@(A-I))%3==(2*J)%3).all())
print('S^2 mod 3 distinct', np.unique((S@S)%3))
# S mod3 = A-I+J. self-orth of rowspace(A-I)?
print('S^2 mod 9 entries', np.unique((S@S)%9)[:10])
np.save('bvls_A.npy',A)
