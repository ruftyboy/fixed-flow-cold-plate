"""Exact single-cap argument. Assumes the thermal corner and U8 ledger inequalities.
Run with CPython 3.12 and no third-party packages. See README.md for scope.
"""
from pathlib import Path
from fractions import Fraction as R
from math import ceil, floor, factorial
from functools import lru_cache
import ast, csv, hashlib, sys

if not __debug__:
    raise RuntimeError("Enable assertions")
V = Path(__file__).resolve().parents[1] / "verification"
S = 10**6
G0, G1 = R(".31572805"), R(".315729")
A0, M, m = R("8.64"), R(".03515"), R(".00782")
pl, ph = R("3.14159265358"), R("3.14159265360")
sl, sh = R("1.0045237623"), R("1.0045237633")

def tay(x):
    return sum(x**i / factorial(i) for i in range(25))

def correction(e):
    return sum(2 / (n**5 * (1 + e**n)) for n in (1, 3, 5))

@lru_cache(None)
def gu(t):
    # Upper bound on the exact area-normalized torsion integral.
    e = R(floor(10**12 * tay(pl*t)), 10**12)
    assert e >= 23
    tail = R(2, 7**5*23**7) / (1 - R(1, 23**2))
    z = sl - correction(e) - tail
    assert z > 0
    return (1 - 192*z/(t*ph**5)) / (12*t)

def gl(t):
    x = ph*t
    assert 0 < x < 26
    e = tay(x) + x**25/factorial(25)/(1-x/26)
    return (1 - 192*(sh-correction(e))/(t*pl**5)) / (12*t)

def constants():
    def atan(k, n):
        return sum(R((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(n))
    assert pl < 16*atan(5, 10)-4*atan(239, 11)
    assert ph > 16*atan(5, 11)-4*atan(239, 10)
    s = sum(R(1,n**5) for n in range(1,128,2))
    assert sl < s < s + R(1,4*127**4) < sh
    assert 192*sh/pl**5 < R(".631")
    assert R(".03514") < gl(R(1)) <= gu(R(1)) < M
    assert 32/ph**6 > R(".033") and 2*R(".03514")/(1/R(".55")**2+1/R(".42")**2) > m
    assert G0 < 8*R("1.08")**2*gl(R(4,3)) <= 8*R("1.08")**2*gu(R(4,3)) < G1
    assert G1/(m*A0) < R("4.7")

def read():
    data = {}
    for n in ast.parse((V/"run.py").read_bytes()).body:
        if isinstance(n,ast.Assign) and getattr(n.targets[0],"id",None) in ("CUTS","KNOTS","WALL","PRICES"):
            data[n.targets[0].id] = ast.literal_eval(n.value)
    raw = (V/"corners.csv").read_bytes()
    lines = (V/"example.txt").read_text(encoding="ascii").splitlines()
    assert hashlib.sha256(raw).hexdigest() == lines[11].split()[-1]
    # The two stored hydraulic columns play no part in this calculation.
    rows = [tuple(int(r[j]) for j in (0,3,4,5)) for r in csv.reader(raw.decode("ascii").splitlines())]
    assert len(rows)==42620 and all(min(row)>0 for row in rows)
    # Isolate the positive square root in the half-cell ledger.
    a,b,c,d,e,f,g,h,i = (R(line.split()[2]) for line in lines[1:10])
    u = R("15.5891340024")
    x, y = c+d+e, f/8+g+h+i
    z = 2*u-a-b-x-y*y
    assert min(a,b,c,d,e,f,g,h,i,z)>0 and z*z>=4*x*y*y
    assert u < R("15.58914")
    return data, rows, u

def floor_term(n):
    h,q,s = R(".35"),R(".4"),R(".425")
    u,v,w = 1-R(".28125")/24, 1-R(".3")/24, 1/(24*R(".1125"))
    mu = u/(v+w*h*h/3)
    a, d = u-w*mu*h*h/2, v+w*q*(h+q/3)
    assert v*q*(h+q/3) <= s*s*d and 0 < 1-(A0/R(".8")+2*n*s)/24
    return R(32000,167*24**2)*(h*u*mu + q*a*a/d*(1-(A0/R(".8")+2*n*s)/24))

def common(data):
    t = [R(j,2**32) for j in data["KNOTS"]]
    v = [R(j,2**30) for j in data["WALL"]]
    assert len(t)==len(v)==33 and t[0]==0 and t[-1]==1
    w, p = R(".3375")*v[0], R(0)
    for i in range(1,len(t)):
        h = R("23.6625")*(t[i]-t[i-1])
        assert h>0
        w += h*(v[i]+v[i-1])/2
        p += R(".167")*R("35.76")*(v[i]-v[i-1])**2/h
    T = floor_term(5)
    delta = (T-floor_term(14))/9
    assert w/24 >= 1 and p < R(".04120543")
    assert T>R(".1571379") and 0<delta<R(".00416")
    return 32*(w/24)**2, p, T, delta

def boxes(data,rows):
    cuts = [R(j,S) for j in data["CUTS"]]
    assert len(cuts)==192 and cuts[0]==1 and cuts[-1]==44
    i=0
    for a,b in zip(cuts,cuts[1:]):
        assert a<b<R("1.1")*a
        H = (b/a-1)**2/(96*(a+1/a))
        upper = (gu(a)+H, gu(b)+H)
        lower = min((1-R(".631")/t)/(12*t) for t in (a,b))
        for lo,hi in ((a,b),(1/b,1/a)):
            x = floor(max(231000,176400*lo,302500/hi))
            end = ceil(min(7716000,1440000*hi))
            if x>end:
                continue
            while True:
                y = min(end,1032*x//1000)
                assert [z[0] for z in rows[i:i+4]]==[x,y,x,y]
                L = floor(10**11*(R(x,S)**2*lower + m*(A0-R(y,S))))
                block=[]
                for j,(A,e0,e1,e2) in enumerate(rows[i:i+4]):
                    G=ceil(10**11*R(A,S)**2*upper[j//2])
                    block.append((A,G,e0,e1,e2))
                U = max(z[1] for z in block)+ceil(10**11*M*((A0-R(x,S)-R(".693"))**2+3*R(".231")**2))
                assert 0 < L <= U
                yield L,U,block
                i+=4
                if y==end:
                    break
                x=y
    assert i==len(rows)

def support(bb,p,d,c):
    # p and h/L are in thousandths. Each expression is scaled by 10^19.
    assert p>0 and min(d,c)>=0
    best=None
    for L,U,block in bb:
        if p*U < 31572805000000:
            continue
        h = min(p*L,31572900000000)
        for A,G,e0,e1,e2 in block:
            x = 10**8*e0-10**5*A*d
            y = 10**5*e1*p+c*G
            if h==p*L:
                term = x+y+100*e2*p*p
            else:
                den = p*L*L
                term = x+(y*h*L+100*e2*p*h*h+den-1)//den
            if best is None or term>best:
                best=term
    return R(best,10**19)

def main():
    if sys.argv[1:] not in ([],["--all"]):
        raise SystemExit("Use no option or --all")
    constants()
    data,rows,u=read()
    C,metal,five,delta=common(data)
    bb=list(boxes(data,rows))
    assert len(bb)==10655
    out=list(csv.reader((V/"bounds.csv").read_text(encoding="ascii").splitlines()))[1:]
    assert len(out)==len(data["PRICES"])==56
    count=0
    for (p,d,c),(cap,mean,ratio) in zip(data["PRICES"],out,strict=True):
        assert R(cap)==R(p,1000)
        if len(sys.argv)==1 and p not in (800,1000):
            continue
        b=support(bb,p,d,c)
        D5=metal+R(d,10**8)*A0-R(c,10**8)*G0/R(cap)+5*b
        D14=D5+9*b
        assert min(D5,D14)>0
        assert -C*b >= delta*D5**2
        bound=C/D5+five
        assert bound>=R(mean) and bound>=u*R(ratio)
        if p in (800,1000):
            price,lim,target = {
                800:("-.01224938","2.062485","15.67237"),
                1000:("-.01445207","2.392496","13.53229")}[p]
            assert b<=R(price)
            assert R(".04120543")+R(d,10**8)*A0-R(c,10**8)*G0/R(cap)+5*R(price)<R(lim)
            assert D5<R(lim) and 32/R(lim)+R(".1571379")>R(target)
            assert R(target)>u*(1 if p==800 else R(".8"))
        count+=1
        print(cap,"support",b,"both published floors verified")
    assert count==(2 if len(sys.argv)==1 else 56)
    print("CONDITIONAL PASS -",count,"direct caps from the supplied thermal inequalities")
if __name__=="__main__":
    main()
