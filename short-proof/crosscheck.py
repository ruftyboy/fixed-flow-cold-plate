"""A second, slower exact check. Uses physical units, all integer counts and the
original transcript. Assumes the same thermal inequalities as check_direct.py.
No scientific module is imported. Run with python -I -B -S crosscheck.py.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, ast, math
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")
here=Path(__file__).resolve().parent
src=here.parent/"verification"
def load(name,sha):
    b=(src/name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==sha
    return b.decode("utf-8")
code=load("run.py","56d0810bc6804d3b4637917e72f70eeeba5b6fdaf11d4043dfdb29fd1101d78a")
lines=load("example.txt","8c7371de4872634fe2d8069dc62ed8116a87d466d8b64f67feb48fcafeb3f6bb").splitlines()
table=load("corners.csv","b9f71bf3cfef68e9205482ff66ca34e2c9f64bf63d48ae2ca63574e4748ba00c")
given={}
for s in ast.parse(code).body:
    if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name):
        key=s.targets[0].id
        if key in ("CUTS","WALL","PRICES","KNOTS"):
            given[key]=ast.literal_eval(s.value)

# Independent check of the upper ledger via an integer square-root ceiling.
energy=[Q(s.split()[-1]) for s in lines[1:10]]
assert min(energy)>0
r=math.isqrt(int(sum(energy[2:5])*10**36))+1
y=Q(r,10**18)
assert y*y>=sum(energy[2:5])
reference=Q(lines[10].split()[3])
assert sum(energy[:2])+(y+energy[5]/8+sum(energy[6:]))**2 < 2*reference
assert reference<Q("15.58914")

# Alternative arctangent formula and bounds for the odd reciprocal sum.
def arct(k,n):
    return sum(Q((-1)**i,k**(2*i+1)*(2*i+1)) for i in range(n))
piL,piU=Q(314159265358,10**11),Q(314159265360,10**11)
assert piL<4*(arct(2,24)+arct(3,24))<4*(arct(2,25)+arct(3,25))<piU
S=sum(Q(1,n**5) for n in range(1,256,2))
assert Q("1.0045237623")<S<S+Q(1,4*255**4)<Q("1.0045237633")
@lru_cache(None)
def hydraulic_upper(t):
    x=piL*t
    acc=Q(1)
    for k in range(24,0,-1):
        acc=1+acc*x/k
    exp=Q((acc*10**12)//1,10**12)
    sub=Q(2*23**2,7**5*23**7*(23**2-1))
    for j in (5,3,1):
        sub+=Q(2,j**5)/(exp**j+1)
    return 1/(12*t)-16*(Q("1.0045237623")-sub)/(t*t*piU**5)
def up(x):
    return Q(-((-x*10**11)//1),10**11)
def down(x):
    return Q((x*10**11)//1,10**11)

# Recreate the proof boxes. The aspect cut is shared by the two orientations.
coeff=iter(table.splitlines())
bins=[]
for i in range(len(given["CUTS"])-1):
    t,z=[Q(w,10**6) for w in given["CUTS"][i:i+2]]
    H=(z-t)**2/(96*t*(1+t*t))
    low=min((w-Q(".631"))/(12*w*w) for w in (t,z))
    for a,b in [(t,z),(1/z,1/t)]:
        left=math.floor(10**6*max(Q(".231"),Q(".1764")*a,Q(".3025")/b))
        top=math.ceil(10**6*min(Q("7.716"),Q("1.44")*b))
        if left>top:
            continue
        while True:
            right=min(top,129*left//125)
            lo,hi=Q(left,10**6),Q(right,10**6)
            block=[]
            for w in (t,z):
                for size in (lo,hi):
                    row=next(coeff).split(",")
                    assert len(row)==6 and Q(int(row[0]),10**6)==size
                    G=up((hydraulic_upper(w)+H)*size*size)
                    terms=tuple(Q(int(p),10**11) for p in row[-3:])
                    block.append((size,G,*terms))
            L=down(low*lo*lo+Q(".00782")*(Q("8.64")-hi))
            U=max(c[1] for c in block)+up(Q(".03515")*(3*Q(".231")**2+(Q("7.947")-lo)**2))
            assert 0<L<=U
            bins.append((L,U,block))
            if right==top:
                break
            left=right
assert next(coeff,None) is None and len(bins)==10655

# Rebuild wall and floor terms from physical segment integrals in millimetres.
K=[Q(0)]+[Q(".3375")+Q("23.6625")*x/2**32 for x in given["KNOTS"]]
W=[Q(x,2**30) for x in given["WALL"]]
W.insert(0,W[0])
integral=Q(0)
diff=Q(0)
for k in range(1,len(K)):
    width=K[k]-K[k-1]
    integral+=width*(W[k]+W[k-1])/2
    diff+=(W[k]-W[k-1])**2/width
metal=Q(".167")*(24*Q("1.85")-Q("8.64"))*diff
ramp=Q(".1125")
I=24-Q(".3375")+ramp/2
J=24-Q(".3375")+ramp/3
h,q=Q(".35"),Q(".4")
B=h*J+h**3/(3*ramp)
C=q*h**2/(2*ramp)
D=q*J+q*q*(h+q/3)/ramp
def bottom(n):
    share=1-(Q("10.8")+Q(".85")*n)/24
    return Q(32000,167*24**3)*((h*I)**2/B+share*(q*I-C*h*I/B)**2/D)

support=(here/"direct-output.txt").read_text(encoding="ascii").splitlines()
assert len(support)==57 and len(lines)==75
assert len(given["PRICES"])==56
tot=0
for offset,(p,d,c) in enumerate(given["PRICES"]):
    P,mean,ratio=map(Q,lines[14+offset].split())
    label,_,cert,*_=support[offset].split()
    assert Q(label)==P==Q(p,1000)
    slope,credit=Q(d,10**8),Q(c,10**8)/P
    b=Q(cert)
    # Check every inequality directly without the other checker's integer scaling.
    maximum=None
    for low,high,block in bins:
        if Q(31572805,100000000)/high>P:
            continue
        cap=min(P,Q(315729,1000000)/low)
        for area,G,a0,a1,a2 in block:
            v=a0-slope*area+cap*(a1+credit*G+cap*a2)
            assert v<=b
            maximum=v if maximum is None or v>maximum else maximum
            tot+=1
    assert b-maximum<Q(1,10**19)
    bounds=[]
    for n in range(5,15):
        den=metal+Q("8.64")*slope+n*b-Q(".31572805")*credit
        assert den>0
        bounds.append(bottom(n)+32*(integral/24)**2/den)
    assert min(bounds)==bounds[0] and min(bounds)>=max(mean,ratio*reference)
    if p==800:
        assert bounds[0]>=Q("15.67237")>reference
    if p==1000:
        assert bounds[0]>=Q("13.53229")>Q(".8")*reference
print("Cross-check passed conditionally on the thermal inequalities.")
print("56 closed caps, 112 published floors, 560 integer-count comparisons.")
print(tot,"admitted corner tests with rational arithmetic.")
