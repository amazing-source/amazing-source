from fractions import Fraction
def Nsym(n,r,q=7):
    num=1
    for i in range(1,r//2+1): num*=Fraction(q**(2*i),q**(2*i)-1)
    for i in range(r): num*=(q**(n-i)-1)
    return num
def dist(n,q=7):
    tot=q**(n*(n+1)//2); return {n-r:float(Nsym(n,r)/tot) for r in range(n+1)}
for n in (9,10):
    d=dist(n); print(n,{k:f'{v:.3e}' for k,v in d.items() if k<=10})
