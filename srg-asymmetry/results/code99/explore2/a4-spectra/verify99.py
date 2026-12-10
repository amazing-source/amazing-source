# exact checks of the 99-graph algebra (p=7, k=14) from A2 M = M(J-I-B), MtM = 11I+J-B  (both derived by lambda=1, mu=2 counting)
import sympy as sp, itertools
k=14; I=sp.eye(k); J=sp.ones(k,k)
B=sp.zeros(k,k)
for i in range(0,k,2): B[i,i+1]=B[i+1,i]=1
C=11*I+J-B; X=J-I-B           # A2 M = M X ;  (A2+4I) M = M (X+4I)
print("spec C",C.eigenvals()); print("spec of A2 on U (X)",X.eigenvals())
# E on U : M (X+4I + (3I+B) C)
Eu=X+4*I+(3*I+B)*C; print("spec E on U",Eu.eigenvals())
# V-spectrum of A2: a*3+b*(-4)=0, a+b=70
a,b=sp.symbols('a b'); print(sp.solve([3*a-4*b,a+b-70],[a,b]))
# L(L-217)=-11760 on eigenvalues 105,112
print([l*(l-217) for l in (105,112)], 11760==49*240)
# det of lattice U∩Z^84 = det(MtM)/4  (U∩Z = M Z^14 + Z*1, index 2)
dC=C.det(); print("det MtM",sp.factorint(dC),"det(U∩Z)",sp.factorint(dC//4))
# BvLS analog
k2=22; I2=sp.eye(k2); J2=sp.ones(k2,k2); B2=sp.zeros(k2,k2)
for i in range(0,k2,2): B2[i,i+1]=B2[i+1,i]=1
C2=19*I2+J2-B2; print("BvLS det(U∩Z)",sp.factorint(C2.det()//4))
# Hadamard-frame lower bound: det K' >= (1/P_ii)^30 , P_ii = 30/84
import math
m_lb=(30*math.log(84/30)-21*math.log(2))/math.log(7); print("local lower bound m >=",m_lb)
for m in (20,22,24,28):
    print("m",m,"g",m+14," mean norm needed (Hadamard) (7^m 2^21)^(1/30) =",math.exp((m*math.log(7)+21*math.log(2))/30))
