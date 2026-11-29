import sys, re, os
def g6(rows):
    n=len(rows); bits=[]
    for j in range(1,n):
        for i in range(j): bits.append(rows[i][j]=='1')
    while len(bits)%6: bits.append(False)
    out=[chr(63+n)] if n<63 else ['~',chr(63+(n>>12&63)),chr(63+(n>>6&63)),chr(63+(n&63))]
    for k in range(0,len(bits),6):
        v=0
        for b in bits[k:k+6]: v=(v<<1)|b
        out.append(chr(63+v))
    return ''.join(out)
src,dst=sys.argv[1],sys.argv[2]
cur=[]; count=0
with open(src) as f, open(dst,'w') as o:
    for line in f:
        s=line.strip()
        if s and set(s)<=set('01'):
            cur.append(s)
        else:
            if cur:
                assert all(len(r)==len(cur) for r in cur), (src,len(cur))
                o.write(g6(cur)+'\n'); count+=1; cur=[]
    if cur: o.write(g6(cur)+'\n'); count+=1
print(os.path.basename(src), count)
