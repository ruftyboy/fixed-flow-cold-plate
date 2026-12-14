"""Independent final reduction, Python standard library only.
CONDITIONAL. Assumes the section bounds in corners.csv and the nine U8 ledger
bounds in Table 3. It does not replace checking those inequalities with run.py.
This file does not run or import the primary verifier or read its transcript.
"""
from pathlib import Path
from fractions import Fraction as R
import ast
import hashlib

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")

def inputs():
    # Read only four lists of exact integer input data from the checker source.
    doc = ast.parse((HERE / 'run.py').read_bytes())
    wanted = {'PRICES', 'CUTS', 'KNOTS', 'WALL'}
    values = {}
    for node in doc.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in wanted:
                assert name not in values
                values[name] = ast.literal_eval(node.value)
    assert set(values) == wanted
    return (values[k] for k in ('PRICES', 'CUTS', 'KNOTS', 'WALL'))

def upper_reference():
    # All entries rounded up in the manuscript. Compare after isolating the root.
    a,b,c,d,e,f,g,h,i = map(R, (
        '3.77505194', '2.26509123', '2.32762780', '20.89272629', '1.82476407',
        '0.00030553', '0.00374049', '0.00000328', '0.00550173'))
    price = c + d + e
    allowance = f/8 + g + h + i
    u = R('15.58914')
    gap = 2*u - a - b - price - allowance**2
    assert gap > 0 and gap**2 > 4*price*allowance**2
    return u

def floor_and_wall(knots, wall):
    # Direct physical lengths in millimetres. Use only the tapered floor.
    radius = R('0.225')
    sigma = 3*radius/2
    y = [R(0)] + [sigma + R(x,2**32)*(24-sigma) for x in knots]
    w = [R(v,2**30) for v in [wall[0]] + wall]
    assert len(y) == len(w) == 34 and y[1] == sigma and y[-1] == 24
    mean = price = R(0)
    for x0,x1,u,v in zip(y,y[1:],w,w[1:]):
        assert x1 > x0
        mean += (u+v)*(x1-x0)/48
        price += 167*R('35.76')*(u-v)**2/((x1-x0)*1000)
    assert mean >= 1 and price < R('0.04120543')
    h = R('0.35')
    ramp = sigma-radius
    f = h*(24-sigma+ramp/2)/24
    squared_norm = (h*(24-sigma+ramp/3) + h**3/(3*ramp))/24
    floor = R(32000,24*24*167)*f*f/squared_norm
    assert floor > R('0.11342331')
    return price, mean, floor

def box_areas(cuts):
    assert cuts[0] == 10**6 and cuts[-1] == 44*10**6 and len(cuts) == 192
    for t0,t1 in zip(cuts,cuts[1:]):
        assert 0 < t0 < t1 and t1*10 < t0*11
        for a,b in ((R(t0,10**6),R(t1,10**6)),(R(10**6,t1),R(10**6,t0))):
            lo = max(R(231000),176400*a,302500/b)
            hi = min(R(7716000),1440000*b)
            start = lo.numerator//lo.denominator
            stop = -((-hi.numerator)//hi.denominator)
            if start == stop:
                yield start,stop
            while start < stop:
                end = min(start + start*4//125,stop)
                assert end > start
                yield start,end
                start = end

def read_bounds(cuts):
    raw = (HERE / 'corners.csv').read_bytes()
    print('corners_sha256',hashlib.sha256(raw).hexdigest())
    rows = [tuple(map(int,s.split(b','))) for s in raw.splitlines()]
    assert len(rows) == 4*10655
    boxes = []
    m,M = R('0.00782'),R('0.03515')
    area = R('8.64')
    assert R('0.315729') < R('4.7')*m*area
    for i,(l,h) in enumerate(box_areas(cuts)):
        box = rows[4*i:4*i+4]
        assert [x[0] for x in box] == [l,h,l,h]
        assert 231000 <= l <= h <= 7716000
        for A,low,high,e0,e1,e2 in box:
            assert 0 < low <= high and min(e0,e1,e2)>0
            assert R(low,10**11) >= m*R(A,10**6)
            assert R(high,10**11) <= M*R(A,10**6)**2
        left = area - R(l,10**6)
        upper = max(x[2] for x in box)/R(10**11) + M*((left-R('.693'))**2+3*R('.231')**2)
        lower = min(x[1] for x in box)/R(10**11) + m*(area-R(h,10**6))
        assert 0 < lower <= upper
        boxes.append((1000*R('.31572805')/upper,1000*R('.315729')/lower,box))
    assert len(boxes) == 10655
    return boxes

def verify():
    lines,cuts,times,wall = inputs()
    u = upper_reference()
    common,mean,floor = floor_and_wall(times,wall)
    boxes = read_bounds(cuts)
    previous = 0
    worst = R(0)
    proved = set()
    for p,s,g in lines:
        assert all(type(x) is int for x in (p,s,g))
        assert p > previous and min(s,g) >= 0
        # Compare rational box endpoints directly, allowing the one-unit
        # outward expansion in thousandths used by the primary checker.
        best = None
        for low,high,box in boxes:
            if low >= p+1 or high <= previous-1:
                continue
            for A,_,G,a,b,c in box:
                polynomial = (a*1000+b*p)*1000+c*p*p
                v = 100*polynomial + G*g - A*100000*s
                best = v if best is None else max(v,best)
        assert best is not None
        intercept = R(best,10**19)
        base = common + R('8.64')*R(s,10**8) - R(g,10**8)*R('.31572805')/R(p,1000)
        # With one common floor contribution, the denominator is affine in N.
        assert min(base+5*intercept,base+14*intercept) > 0
        worst = max(worst,base+5*intercept,base+14*intercept)
        previous = p
        if p in (800,1000):
            limit,lower,multiplier = {
                800:(R('2.06249'),R('15.62865'),R(1)),
                1000:(R('2.39250'),R('13.48855'),R(4,5))
            }[p]
            assert worst < limit
            assert floor + 32*mean**2/worst > lower > multiplier*u
            assert R('0.11342331') + 32/limit > lower
            print('cap',R(p,1000),'taper-only lower exceeds',lower,'K')
            proved.add(p)
    assert len(lines)==56 and previous>=4700 and proved=={800,1000}
    print('CONDITIONAL PASS - both exclusions follow from the corner and reference bounds')

if __name__ == '__main__':
    verify()
