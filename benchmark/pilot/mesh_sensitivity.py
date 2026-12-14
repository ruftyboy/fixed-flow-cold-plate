"""A change in cell count can change a design ranking. All loads and dimensions are fixed by the case."""
from pathlib import Path
import sys
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import json
from fractions import Fraction as Q
from plate_case import require,CASE_SHA,U8,canonical,geometry,objectives
from finite_volume import solve


def study():
    w=Q(6,5)+Q(1,10**6)
    d=Q(27,25)/w
    test=geometry([(x,w,d) for x,_,_ in U8])
    # At level 1 the original x counts are [side=2,duct=2,gap=3,...,duct=2,side=2].
    def locked(duct):
        return ([2]+[duct,3]*7+[duct,2],[3,4,2])
    u=solve(U8,1)
    v=solve(test,1)
    a=solve(test,1,fixed=locked(2))
    b=solve(U8,1,fixed=locked(3))
    require(a["shape_yzx"]==u["shape_yzx"] and b["shape_yzx"]==v["shape_yzx"],"mesh rule changed")
    ratios={k:objectives(s["loads"],t["loads"]) for k,s,t in (
        ("changed_counts",v,u),("both_two_across",a,u),("both_three_across",v,b),
        ("same_U8_three_vs_two",b,u))}
    return dict(case_sha256=CASE_SHA,scope="numerical mesh diagnostic only",change_width_mm="0.000001",
                perturbed_ducts_mm=canonical(test),ratios=ratios,
                estimates=dict(U8_two=u,U8_three=b,perturbed_two=a,perturbed_three=v))


if __name__=="__main__":
    print(json.dumps(study(),indent=2,allow_nan=False))
