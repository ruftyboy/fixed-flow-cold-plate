"""Run a fixed five-load case, export solver inputs, or check geometry without CFD."""
import sys
from pathlib import Path
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse,json,math
from functools import lru_cache
from plate_case import (CASE_SHA,LOADS,DESIGNS,U8,read_json,require,geometry,
                        hydraulic,canonical,objectives)


@lru_cache(maxsize=3)
def _reference(level):
    from finite_volume import solve
    return solve(U8,level)


def evaluate(rows,level=0):
    """Single call, with immutable-by-value reports and one cached reference per mesh rule."""
    from copy import deepcopy
    from finite_volume import solve
    d=geometry(rows)
    require(type(level) is int and level in (0,1,2),"bad mesh level")
    ref=deepcopy(_reference(level))
    result=deepcopy(ref) if d==U8 else solve(d,level)
    return dict(case_sha256=CASE_SHA,kind="finite_estimates",ducts_mm=canonical(d),
                solver="example FV, harmonic faces and first-order upwind",
                resolution=f"level {level}, y-z-x cells candidate {result['shape_yzx']}, U8 {ref['shape_yzx']}",
                candidate=result["loads"],U8=ref["loads"],ratios=objectives(result["loads"],ref["loads"]))


def export(rows,level):
    from finite_volume import grid
    m=grid(rows,level)
    data={s:a.tolist() for s,a in m.items() if hasattr(a,"tolist")}
    return dict(case_sha256=CASE_SHA,kind="structured_input",ducts_mm=canonical(rows),level=level,
                base_heat_W={k:v.tolist() for k,v in m["base_heat_W"].items()},
                hydraulics=m["hydraulics"],**data)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group()
    source.add_argument("--design",choices=list(DESIGNS),default="U8")
    source.add_argument("--input",type=Path,help="one JSON array of [centre, width, depth] rows in mm")
    source.add_argument("--box",type=Path,help="JSON object with n and exactly 3n coordinates")
    parser.add_argument("--level",type=int,choices=[0,1,2],default=0)
    parser.add_argument("--mode",choices=["simulate","export","flow","geometry"],default="simulate")
    parser.add_argument("--out",type=Path,help="new file, never overwritten")
    args=parser.parse_args()
    if args.input is not None:
        d=geometry(read_json(args.input))
    elif args.box is not None:
        from design_box import decode
        data=read_json(args.box)
        require(type(data) is dict and set(data)=={"n","coordinates"} and type(data["coordinates"]) is list,
                "expected n and coordinates")
        d=decode(data["n"],data["coordinates"])
    else:
        d=DESIGNS[args.design]
    if args.mode=="flow":
        report=dict(case_sha256=CASE_SHA,ducts_mm=canonical(d),hydraulics=hydraulic(d))
    elif args.mode=="geometry":
        report=canonical(d)
    elif args.mode=="export":
        report=export(d,args.level)
    else:
        report=evaluate(d,args.level)
    out=json.dumps(report,indent=2,allow_nan=False)
    if args.out:
        with args.out.open("x",encoding="utf-8") as f:
            f.write(out+"\n")
    else:
        print(out)


if __name__=="__main__":
    try:
        main()
    except (ValueError,TypeError,ArithmeticError,RuntimeError,ImportError,OSError) as exc:
        raise SystemExit(f"Input or solver error: {exc}")
