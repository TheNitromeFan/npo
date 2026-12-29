"""Reproduce the graph enumerations in a temporary directory.

Run python verify.py all for a fresh full proof run. Individual stages can also
be selected. Running audit_data.py alone checks stored inputs and transcripts.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from audit_data import counts, data, coverage, checksums, require, masks
import os
import shutil
import sys
import subprocess
import argparse

root=Path(__file__).resolve().parent
steps=('records','examples','bounds','moment','previous','high','inner19','inner18','odd','links','generate','large','coupled')
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('steps', nargs='+', choices=steps+('all',))
p.add_argument('--compiler',default='g++')
args=p.parse_args()
chosen=set(steps if 'all' in args.steps else args.steps)

def run(at,*cmd,quiet=False):
    print('+',at.name,*cmd,flush=True)
    with subprocess.Popen([str(x) for x in cmd],cwd=at,stdout=subprocess.PIPE,
             stderr=subprocess.STDOUT,text=True,errors='replace') as proc:
        parts=[]
        for line in proc.stdout:
            parts.append(line)
            if not quiet or 'SURVIVOR' in line or 'error' in line.lower() or 'done ' in line:
                print(line,end='',flush=True)
        require(proc.wait()==0,'subprocess failure: '+''.join(parts[-5:]))
    return ''.join(parts)

def build(name):
    if name in exes:return exes[name]
    src=tmp/(name+'.cpp')
    exe=src.with_suffix('.exe' if os.name=='nt' else '.out')
    run(src.parent,args.compiler,'-std=c++17','-O3','-march=native',src,'-o',exe)
    exes[name]=exe
    return exe

def compare(n,source,stored,num):
    """Switch the generated and supplied lists, then test equality by union."""
    masks(stored,n,num)
    for files in (source,[stored],[stored]+source):
        dest=tmp/'union.txt'
        if dest.exists(): dest.unlink()
        run(tmp,build('sixsearch/switch'),n,dest,*files)
        masks(dest,n,num)

def extension(name,path,h,d,n,full=False):
    masks(path,h-1,n)
    r=run(tmp,build(name),h,path,d,quiet=True)
    require(f'done {n} with candidates 0 ' in r and 'SURVIVOR' not in r,'extension failed')
    if full:
        import re
        seq=re.findall(r'(?m) (\d+) with candidates 0 t ',r)
        require(list(map(int,seq))==list(range(1,n+1))+[n],'missing status rows')

if 'records' in chosen:checksums();coverage()
if 'examples' in chosen:data()
if 'moment' in chosen:run(root,sys.executable,'qminus1.py')

with TemporaryDirectory() as scratch:
    tmp=Path(scratch)/'verification'
    shutil.copytree(root,tmp)
    exes={}
    six=tmp/'six'
    ss=tmp/'sixsearch'
    inner=tmp/'closeinner'
    fi=tmp/'finalinner'
    neg=tmp/'closetheory'
    loc=tmp/'local'
    if 'bounds' in chosen:run(tmp,build('bounds'))
    if 'previous' in chosen:
        r=run(tmp/'previous',build('previous/verify'))
        require('Verified: NPO(6) = 22 and f(5) = 21.' in r,'previous case')
    if 'high' in chosen:
        r=run(six,build('six/verify_links'))
        require('Verified: no maximum link' in r,'large links')
        for m,n,k in [(20,649,54),(21,28,5)]:
            file=six/f'ordinary{m}.txt'
            masks(file,m,n)
            compare(m,[file],ss/f'S{m}.txt',k)
    if chosen.intersection({'inner19','inner18','generate','coupled'}):
        run(loc,build('local/verify_high'),'--dump')
        for n,c in [(11,10810),(12,4473),(13,993),(14,110),(15,2)]:
            masks(loc/f'graphs0_4_{n}.txt',n,c)
    if 'inner19' in chosen:
        run(ss,build('sixsearch/audit'))
        files=[]
        for k,num in enumerate((402,6391,6390,7,0,0,0,0),3):
            gen,prefix=('fast','Q') if k in (5,6,7) else ('signed','B')
            f=ss/f'{prefix}19_{k}_0.txt'
            r=run(ss,build('sixsearch/'+gen),19,k,k)
            require('singular=0 ' in r and 'total=0 ' not in r,'unverified bases')
            masks(f,19,num)
            files.append(f)
        compare(19,files,ss/'S19.txt',3000)
    if 'inner18' in chosen:
        r=run(inner,build('sixsearch/signed'),18,2,2)
        require('singular=0' in r,'unverified bases')
        masks(inner/'B18_2_0.txt',18,7828)
        compare(18,[inner/'B18_2_0.txt'],inner/'S18_2.txt',3837)
        r=run(inner,build('closeinner/run6'))
        require('used=7529 singular=0' in r,'s=6 census')
        compare(18,[inner/'generated6.txt'],inner/'S18_6.txt',3)
        r=run(inner,build('closeinner/run7'))
        for k,used in [(7,648),(8,289),(9,2),(10,0)]:
            require(any(f'H=18 deg {k} ' in l and f'used={used} singular=0 leaves=0' in l for l in r.splitlines()),'s>=7')
    if 'generate' in chosen:
        # Do not trust any pre-supplied row as a generated output.
        for k in counts:(fi/f'G{k}_min8_0.txt').unlink()
        r=run(fi,build('finalinner/gen'),8)
        for k,(nl,nh,maxd) in counts.items():
            require(f's={k} reps={nl+nh} maxdet={maxd}' in r,'census maximum')
            new=fi/f'G{k}_min8_0.txt'
            old=root/'finalinner'/new.name
            if masks(old,18,nl+nh)!=masks(new,18,nl+nh):
                compare(18,[new],old,nl+nh)
            # Later invocations use the same ordering as the transcripts.
            shutil.copyfile(old,new)
        run(fi,build('finalinner/hist'))
    if 'odd' in chosen:
        r=run(ss,build('sixsearch/odd_verify'))
        require('20 orientations 54 cols 320' in r and '21 orientations 5 cols 0' in r,'d=21,22')
        for name,opts,num in [('od2',[20,9],3000),('del',[],60000)]:
            r=run(neg,build('closetheory/'+name),*opts,ss/'S19.txt')
            require(f'classes={num} ' in r and 'survivors=0' in r,'unbalanced tests')
    if 'links' in chosen:
        for h,n,path in [(20,3000,ss/'S19.txt'),(19,3837,inner/'S18_2.txt'),(19,3,inner/'S18_6.txt')]:
            extension('close/c1',path,h,29-h,n)
    if 'large' in chosen:
        run(fi,build('finalinner/hist'))
        for k,(nl,nh,_) in counts.items():
            a=masks(fi/f'G{k}_min8_0.txt',18,nl+nh)
            b=masks(fi/f'G{k}_min16_0.txt',18,nh)
            c=masks(tmp/'large'/f'mid{k}.txt',18,nl)
            require(sorted(a)==sorted(b+c),'incorrect partition')
            extension('large/p2',fi/f'G{k}_min16_0.txt',19,10,nh,True)
            extension('large/p3' if k==3 else 'large/p4',tmp/'large'/f'mid{k}.txt',19,10,nl,True)
    if 'coupled' in chosen:
        for b in [5,6]:(fi/f'H{b}.txt').unlink()
        run(fi,sys.executable,'prep.py')
        for b,c in [(5,1403),(6,6766)]:
            require(masks(fi/f'H{b}.txt',17-b,c)==masks(root/'finalinner'/f'H{b}.txt',17-b,c),'core list')
        r=run(fi,build('finalinner/arms5'))
        require('counts 14250667 169853 186803 191898 189069 2280737 885748 78730 0 0' in r,'b=5')
        r=run(fi,build('finalinner/full6'))
        require('counts 27658968 26885992 270 244 0 142 113 47 0 0 0 0' in r and
                'positive 21 after range 0 extensions 0 0 0 0 0' in r,'b=6')
print('All requested stages completed successfully.')
