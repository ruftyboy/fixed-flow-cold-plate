"""Standard-library test of case identity, geometry, coordinates and load arithmetic."""
from pathlib import Path
import sys
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import json,random,math
from fractions import Fraction as Q
from plate_case import (U8,DESIGNS,CASE_SHA,LOADS,ROOT,read_json,canonical,hydraulic,geometry,
                        mirror,objectives,require,number)
from design_box import decode,encode


def invalid(fn):
    try:
        fn()
    except (ValueError,TypeError):
        return
    raise ArithmeticError("invalid input accepted")


def check():
    require(CASE_SHA=="fc3d211080fed2969dc18321ba588f30222c6bc111bf8a4d81ffaf7a65ee88df","case changed")
    for d in DESIGNS.values():
        require(mirror(mirror(d))==geometry(canonical(d))==decode(len(d),encode(d))==d,"design round trip")
        p=hydraulic(d)
        require(abs(sum(p["fractions"])-1)<1e-14,"branch fractions")
        for key,(flow,*_) in LOADS.items():
            ratio=p["by_load"][key]["power_W"]/p["by_load"]["C1"]["power_W"]
            require(abs(ratio-float((flow/LOADS["C1"][0])**2))<1e-13,"power scaling")
    require(math.isclose(hydraulic(U8)["by_load"]["C4"]["delta_p_Pa"],73.29092204,rel_tol=1e-8),
            "flow conversion or pressure mismatch")
    # Change area by far less than a usual floating tolerance.
    for i,err in ((0,"0.8249"),(1,"1.2000000000000000000000001"),(2,"3"),(0,True)):
        rows=canonical(U8)
        rows[0][i]=err
        invalid(lambda:geometry(rows))
    invalid(lambda:geometry(U8[::-1]))
    invalid(lambda:geometry(U8[:4]))
    invalid(lambda:number("NaN"))
    invalid(lambda:number("1e9999"))
    invalid(lambda:decode(7,[0]*20))
    invalid(lambda:decode(7,[0]*20+[1.1]))
    rng=random.Random(274)
    total=0
    for n in range(5,15):
        for j in range(32):
            t=([j]*(3*n) if j<=1 else
               [Q(rng.randrange(10001),10000) for _ in range(3*n)])
            d=decode(n,t)
            require(d==geometry(canonical(d))==decode(n,encode(d)),"count or right inverse")
            total+=1
    box=read_json(ROOT/"box-example.json")
    decode(box["n"],box["coordinates"])
    # Artificial arithmetic-only test. The maximum of ratios differs from a ratio of maxima.
    ref={k:dict(mean_K=10,peak_K=20,power_W=30) for k in LOADS}
    trial={k:dict(mean_K=9,peak_K=18,power_W=24) for k in LOADS}
    ref["C2"]["mean_K"]=4
    require(objectives(trial,ref)==dict(r_mean=2.25,r_peak=0.9,r_power=0.8),"pairwise maximum")
    return dict(case_sha256=CASE_SHA,fixtures=len(DESIGNS),round_trips=total,malformed_rejected=10,
                arithmetic="pass")


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
