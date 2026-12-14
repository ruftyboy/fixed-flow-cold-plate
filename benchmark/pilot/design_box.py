"""Exact feasible design coordinates for any fixed duct count. No penalty or repair solver."""
from fractions import Fraction as Q
from plate_case import require, geometry, number

WIDTH, LOW, HIGH, AREA = map(Q, ("0.55","0.42","1.20","8.64"))
GAP=Q("0.45")


def bands(n):
    require(type(n) is int and 5<=n<=14,"expected integer 5..14")
    return max(n*WIDTH, AREA/HIGH),min(24-n*GAP,AREA/LOW)


def _parts(cuts):
    points=[Q(0),*sorted(cuts),Q(1)]
    return [b-a for a,b in zip(points,points[1:])]


def decode(n, coordinates):
    """3*n coordinates in [0,1]. Input decimal text gives an exact rational design."""
    lo,hi=bands(n)
    t=list(map(number,coordinates))
    require(len(t)==3*n and all(0<=v<=1 for v in t),"need 3n unit coordinates")
    total=lo+t[0]*(hi-lo)
    widths=[WIDTH+(total-n*WIDTH)*p for p in _parts(t[1:n])]
    slack=24-n*GAP-total
    gaps=[slack*p for p in _parts(t[n:2*n])]
    mean=AREA/total
    bias=sum(w*v for w,v in zip(widths,t[2*n:]))/total
    offsets=[(HIGH-LOW)*(v-bias) for v in t[2*n:]]
    scales=[Q(1)]
    for v in offsets:
        if v>0:
            scales.append((HIGH-mean)/v)
        elif v<0:
            scales.append((LOW-mean)/v)
    scale=min(scales)
    left=GAP/2
    rows=[]
    for w,g,offset in zip(widths,gaps,offsets):
        left+=g
        rows.append((left+w/2,w,mean+scale*offset))
        left+=w+GAP
    return geometry(rows)


def _cuts(values):
    total=sum(values)
    return [sum(values[:j])/total if total else Q(0) for j in range(1,len(values))]


def encode(rows):
    """Exact right inverse. The all-zero cuts convention handles zero slack."""
    data=geometry(rows)
    n=len(data)
    lo,hi=bands(n)
    total=sum(w for _,w,d in data)
    gaps=[]
    edge=GAP/2
    for x,w,d in data:
        gaps.append(x-w/2-edge)
        edge=x+w/2+GAP
    gaps.append(24+GAP/2-edge)
    return [(total-lo)/(hi-lo),*_cuts([w-WIDTH for x,w,d in data]),*_cuts(gaps),
            *((d-LOW)/(HIGH-LOW) for x,w,d in data)]
