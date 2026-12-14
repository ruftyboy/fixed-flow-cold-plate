"""Conditional rational recomputation of the 56 uniform-mean floors in example.txt.
Assume the section corner inequalities, reference bracket and U8 bound.
The calculation reads the checker as text and does not execute it.
"""
import ast, hashlib, json, re
from pathlib import Path
from fractions import Fraction as R
from math import floor
if not __debug__:
    raise RuntimeError("Enable assertions")
HOME=Path(__file__).resolve().parent
body=ast.parse((HOME / 'run.py').read_bytes()).body
data={n.targets[0].id:ast.literal_eval(n.value) for n in body
      if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name)
      and n.targets[0].id in ('KNOTS','WALL','PRICES')}
raw=(HOME / 'corners.csv').read_bytes()
rows=[tuple(map(int,t.split(b','))) for t in raw.splitlines()]
example=(HOME / 'example.txt').read_bytes().decode('ascii')
assert len(rows)==42620 and hashlib.sha256(raw).hexdigest() in example
trace={int(R(p)*1000):R(t) for p,t in re.findall(r'(?m)^(\d+\.\d{3}) (\d+\.\d+) ',example)}
assert len(trace)==56
# Integrate the common affine metal trace from physical axial segments.
cut=R(27,80)
Y=[0]+[cut+(24-cut)*R(i,2**32) for i in data['KNOTS']]
V=[R(i,2**30) for i in data['WALL']]
V.insert(0,V[0])
assert Y[-1]==24 and len(Y)==len(V)==34
w=cost=R(0)
for y,z,a,b in zip(Y,Y[1:],V,V[1:]):
    assert y<z
    w+=(b+a)*(z-y)/48
    cost+=R(167,1000)*(24*R('1.85')-R('8.64'))*(a-b)**2/(z-y)
assert w>=1 and cost<R('.04120543')
# Recompute the floor via the unnormalized integrals in y and z.
h,d,s=R('0.35'),R('0.4'),R('0.425')
length=cut-R('0.225')
linear=24-cut+length/2
square=24-cut+length/3
gradient=1/length
work=h*linear
norm=h*square+gradient*h**3/3
cross=gradient*d*h*h/2
extra=d*d*(h+d/3)
qnorm=square*d+gradient*extra
assert s*s*qnorm>=square*extra and linear*d>work*cross/norm
def contribution(count):
    fraction=max(R(0),1-(R('8.64')/R('.8')+2*count*s)/24)
    return R(32000,167*24**3)*(work*work/norm+fraction*(linear*d-work*cross/norm)**2/qnorm)
add={n:contribution(n) for n in range(5,15)}
assert all(v>R('.11342331') for v in add.values())
# Bound an entire section's pressure range by exact cross multiplication.
# Use integers in units 10^-17 for G, with A encoded in millionths.
ranges=[]
for k in range(0,len(rows),4):
    b=rows[k:k+4]
    x,y=sorted((min(v[0] for v in b),max(v[0] for v in b)))
    assert [v[0] for v in b]==[x,y,x,y]
    gl=10**6*min(v[1] for v in b)+782*10**6*(8640000-y)
    gu=10**6*max(v[2] for v in b)+3515*((8640000-x-693000)**2+3*231000**2)
    assert 0<gl<=gu
    ranges.append((gl,gu))
lo,hi=31572805*10**12,315729*10**14  # reference times 1000 times 10^17
assert lo==R('.31572805')*10**20 and hi==R('.315729')*10**20
def out(v,digits=11):
    k=floor(v*10**digits)
    return str(k//10**digits)+'.'+str(k%10**digits).zfill(digits)
previous=0
log=[]
tight=None
for p,ad,gg in data['PRICES']:
    assert previous<p and min(ad,gg)>=0
    legal=[]; count=0; raw_count=0; unrestricted=[]
    for j,(gl,gu) in enumerate(ranges):
        keep=p*gu>=lo and previous*gl<=hi
        relaxed=(p+1)*gu>lo and (previous-1)*gl<hi
        assert not keep or relaxed
        raw_count+=keep
        count+=relaxed
        if not relaxed and p not in (800,1000): continue
        for k in range(j*4,j*4+4):
            x,_,g,a,b,c=rows[k]
            value=100*((a*1000+p*b)*1000+p**2*c)+gg*g-100000*ad*x
            if relaxed:legal.append((value,k))
            if p in (800,1000):unrestricted.append((value,k))
    mx,idrow=max(legal)
    x,_,g,a,b,c=rows[idrow]
    cap=R(p,1000)
    intercept=R(a+b*cap+c*cap**2,10**11)+R(gg*g,10**19)-R(ad*x,10**14)
    assert intercept==R(mx,10**19)
    fixed=cost+R(ad,10**8)*R('8.64')-R(gg,10**8)*R('.31572805')/cap
    assert min(fixed+n*intercept for n in add)>0
    term=min((32*w**2/(fixed+n*intercept)+add[n],n,p) for n in add)
    tight=min(term,tight) if tight is not None else term
    assert R(out(tight[0]))==trace[p], (p,tight,trace[p])
    line=dict(cap_milli=p,raw_ranges=raw_count,rounded_ranges=count,
              maximizing_corner_line_1based=idrow+1,intercept=str(intercept),
              local_min_count=term[1],limiting_segment_milli=tight[2],
              cap_bound_K=out(tight[0]),limiting_count=tight[1])
    if p in (800,1000):
        v,j=max(unrestricted)
        assert v>mx and len(unrestricted)==len(rows)
        no_filter=min(32*w**2/(fixed+n*R(v,10**19))+add[n] for n in add)
        line.update(unfiltered_same_slopes_one_interval_K=out(no_filter),unfiltered_max_corner_line=j+1)
        assert tight[0]>({800:R('15.67237'),1000:R('13.53229')}[p])
        assert no_filter<({800:R('15.58914'),1000:R('12.471312')}[p])
        print(line)
    log.append(line)
    previous=p
assert len(log)==56 and previous==4700
record=dict(rows=len(rows),slope_checks=len(log),wall_mean=str(w),metal_cost=str(cost),
            floor={str(k):str(v) for k,v in add.items()},intervals=log)
assert record==json.loads((HOME/'cap_details.json').read_bytes())
print('CONDITIONAL PASS - 56 uniform mean bounds match the rational reduction.')
