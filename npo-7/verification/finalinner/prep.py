from pathlib import Path
def determinant(row):
    n=len(row)
    a=[[(r>>i)&1 for i in range(n)] for r in row]
    last=1
    for i in range(n-1):
        k=next(k for k in range(i,n) if a[k][i])
        a[i],a[k]=a[k],a[i]
        v=a[i][i]
        for j in range(i+1,n):
            w=a[j][i]
            for t in range(i+1,n):
                p,q=divmod(v*a[j][t]-w*a[i][t],last)
                if q: raise ArithmeticError("inexact division")
                a[j][t]=p
        last=v
    return abs(a[-1][-1])

from collections import Counter
for b in (5,6):
 d=Counter(); cnt=0; allsets=[]
 for row in Path(f'../local/graphs0_4_{17-b}.txt').read_text().splitlines():
    g=list(map(int,row.split()))
    m=min(z.bit_count() for z in g)
    if m*2<8-b:continue
    try: D=determinant(g)
    except StopIteration:raise ArithmeticError("singular core")
    if D==4:d[m]+=1; allsets.append(row)
 if len(allsets)!={5:1403,6:6766}[b]:raise ArithmeticError("core count")
 print(b, d)
 Path(f'H{b}.txt').write_text('\n'.join(allsets)+'\n')
