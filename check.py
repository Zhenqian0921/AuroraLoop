"""独立读取 CSV，按连续热平衡和泵律复核。标准库即可。"""
from pathlib import Path
import csv,sys
folder=Path(sys.argv[1])
def rows(name):
    with (folder/(name+'.csv')).open(encoding='utf-8-sig') as f:
        return [list(map(float,r)) for r in list(csv.reader(f))[1:]]
def check(label,err,tol):
    print(label,err,'limit',tol)
    if not abs(err)<tol: raise ValueError(label)
a=rows('transient')
def defect(u,v):
    t,x,y,j=u
    dt=v[0]-t
    pump=5.4 if 900<=t<1500 else 25
    source=6000 if t<300 else 8000
    sink=15*.9*5.670374419e-8*((x+y)/2+273.15)**4
    return abs(20000*(v[1]-x+v[2]-y)-dt*(pump+source-sink))
check('storage J',max(map(defect,a,a[1:])),1e-5)
b=rows('duct')
check('bulk K',max(abs(r[1]-40-r[0]*10000/140) for r in b),1e-7)
c=rows('optimum')
check('mass kg',max(abs(m-5*A-.75*s**3) for s,A,m,T in c),1e-7)
check('thermal W',max(abs(.9*5.670374419e-8*A*(358.15-6.51-23.49*(s/1.2)**(-.8)-25*s*s/1400)**4-8000-25*s**3) for s,A,m,T in c),1e-5)
print('best',min(c,key=lambda row:row[2]),'peak',max(r[3] for r in a))
