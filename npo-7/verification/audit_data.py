"""Independent checks of graph data, both examples and coverage of the recorded runs.
All arithmetic is integral. This program does not repeat the exclusion searches."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import hashlib
import re
import sys
ROOT = Path(__file__).resolve().parent
counts = {3:(2861,155,29),4:(12506,1746,96),5:(1176,570,297)}
def require(ok, what):
    if not ok:
        raise ValueError(what)

def masks(filename, n, length=None):
    rows=[]
    for line in Path(filename).read_text(encoding='utf-8-sig').splitlines():
        if not line.strip(): continue
        g=tuple(map(int,line.split()))
        require(len(g)==n,'length')
        for i,r in enumerate(g):
            require(0<=r<(1<<n) and not (r>>i&1),'row format')
            require(all(((g[j]>>i)^(r>>j))&1==0 for j in range(i)), 'asymmetry')
        rows.append(g)
    if length is not None: require(len(rows)==length,f'{filename} size')
    return rows

def inertia(g):
    """Symmetric fraction-free elimination by congruence. Return p,q,z,det."""
    n=len(g)
    a=[[(r>>j)&1 for j in range(n)] for r in g]
    pos=neg=0
    d=1
    for k in range(n):
        j=next((i for i in range(k,n) if a[i][i]),None)
        if j is None:
            pair=next(((i,j) for i in range(k,n) for j in range(i+1,n) if a[i][j]),None)
            if pair is None: return pos,neg,n-k,0
            j,l=pair
            for i in range(k,n): a[j][i]+=a[l][i]
            for i in range(k,n): a[i][j]+=a[i][l]
        if j!=k:
            a[k],a[j]=a[j],a[k]
            for r in a:r[k],r[j]=r[j],r[k]
        p=a[k][k]
        require(p,'zero pivot')
        if p*d>0:pos+=1
        else:neg+=1
        for i in range(k+1,n):
            for j in range(k+1,i+1):
                t,r=divmod(p*a[i][j]-a[i][k]*a[k][j],d)
                require(not r,'nonintegral update')
                a[i][j]=a[j][i]=t
        d=p
    return pos,neg,0,d

def minimum(g):
    return min(len(g)+1-(x^y).bit_count() if x>>j&1 else (x^y).bit_count()
               for i,x in enumerate((*g,0)) for j,y in enumerate(g[:i]))
def example(k):
    v=[{i} for i in range(k)]+[set(p) for p in combinations(range(k),2)]
    return [sum(1<<j for j,b in enumerate(v) if (bool(a&b) if len(a)!=len(b) else not a&b)) for a in v]

def data():
    for k in (6,7):
        g=example(k);result=inertia(g)
        print(f'W({k})',result,flush=True)
        require(result[:3]==(len(g)-k+1,k-1,0),'example')
    for t in (2,3,4,5,6):
        if t in counts:
            nlow,nhigh,maximum=counts[t]
            file=ROOT/'finalinner'/f'G{t}_min8_0.txt'
            n=nlow+nhigh
        else:
            n,maximum=((3837,8) if t==2 else (3,80))
            file=ROOT/'closeinner'/f'S18_{t}.txt'
        graphs=masks(file,18,n)
        require(len(set(graphs))==n,'repeated row')
        split=[[],[]]
        dets=Counter()
        for g in graphs:
            require(minimum(g)==t,'inner count')
            p,q,z,det=inertia(g)
            require((p,q,z)==(13,5,0) and det<0 and (-det)%4 in (0,1),'order-18 inertia')
            dets[-det]+=1
            if t in counts:
                require(-det>=8,'small determinant in a large class file')
                split[-det>=16].append(g)
        require(max(dets)==maximum,'maximum determinant')
        if t in counts:
            require(split[0]==masks(ROOT/'large'/f'mid{t}.txt',18,nlow),'low batch')
            require(split[1]==masks(ROOT/'finalinner'/f'G{t}_min16_0.txt',18,nhigh),'high batch')
        print(f's={t} total={n} maxD={max(dets)}',flush=True)
    for n,c in [(19,3000),(20,54),(21,5)]:
        for g in masks(ROOT/'sixsearch'/f'S{n}.txt',n,c):
            require(inertia(g)[:3]==(n-5,5,0),'order 19-21 inertia')
        print(f'm={n} total={c}',flush=True)
    for b,c in [(5,1403),(6,6766)]:
        for g in masks(ROOT/'finalinner'/f'H{b}.txt',17-b,c):
            require(inertia(g)==(13-b,4,0,4),'core inertia')
            require(2*min(r.bit_count() for r in g)>=8-b,'core degree')
        print(f'b={b} cores={c}',flush=True)
def coverage():
    total=0
    for s,(nl,nh,_) in counts.items():
        for kind,n in (('mid',nl),('high',nh)):
            name=f'{kind}{s}.log'
            text=(ROOT/'large'/name).read_text(encoding='utf-8-sig')
            require('error' not in text.lower() and 'SURVIVOR' not in text,name)
            result=re.findall(r'(?m)^(\d+) (\d+) (\d+) (\d+) (\d+) (\d+) (\d+) with candidates 0 t ',text)
            require([int(m[6]) for m in result]==list(range(1,n+1)),name+' index coverage')
            profile=re.findall(r'(?m)^done (\d+) with candidates 0 t \S+ profile([ \d]+)$',text)
            require(len(profile)==1 and int(profile[0][0])==n,name+' incomplete')
            hit=list(map(int,profile[0][1].split()))
            require(sum(hit)==n and len(hit)==22 and not any(hit[11:]),name+' histogram')
            require(max(int(m[0]) for m in result)*16 < 2**31,name+' strong pairs')
            maxweak=max(int(m[1]) for m in result)
            require(maxweak < 2**31,name+' table length')
            print(name,'classes',n,'largest weak table',maxweak,'depth profile',hit[:11])
            total+=n
    require(total==19014,'number of high cases')
    print('All 19,014 rows accounted for in the recorded runs.')
def checksums():
    manifest=ROOT/'SHA256SUMS'
    for line in manifest.read_text().splitlines():
        expected,fn=line.split('  ',1)
        require(hashlib.sha256((ROOT/fn).read_bytes()).hexdigest()==expected,fn)
    print('Checksums match.')
if __name__=='__main__':
    for arg in sys.argv[1:] or ['checksums','data','coverage']:
        {'checksums':checksums,'data':data,'coverage':coverage}[arg]()
