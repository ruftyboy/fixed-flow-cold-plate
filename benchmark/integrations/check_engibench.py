"""Offline integration exercise. Does not use any external dataset."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engibench_case import ParallelPlate,DESIGNS,pack,unpack,require,np,PlateResult
import engibench
p=ParallelPlate(seed=113)
require(isinstance(p,engibench.Problem),"missing Problem base")
require(p.objectives_keys==["r_mean","r_peak","r_power"] and p.conditions_keys==[],"objectives")
d,i=p.random_design()
p.reset(seed=113)
e,j=p.random_design()
require(i==j and np.array_equal(d,e),"seed replay")
require(p.render(d).shape==(74,960,3),"RGB shape")
stored=p.dataset["train"]
require(len(stored)==5,"fixture rows")
changes=[]
for row in stored:
    v=np.asarray(row["design"],dtype=np.int64)
    require(unpack(v)==DESIGNS[row["id"]] and p.design_space.contains(v),"representation")
    require(not p.check_constraints(v,{}),"valid rejected")
    res=p.simulate_verbose(v)
    require(isinstance(res,PlateResult) and res.report["kind"]=="finite_estimates","result type")
    err=float(max(abs(x-row[k]) for k,x in zip(p.objectives_keys,res.objective_values)))
    changes.append(err)
    require(err<1e-8,"fixture mismatch")
forged=pack(DESIGNS["A8"])
forged[0,2]+=1
for bad,config in [(forged,{}),(d.astype(float),{}),(d,{"level":-1}),(d,{"level":True})]:
    require(bool(p.check_constraints(bad,config)),"bad input not detected")
    try:
        p.simulate(bad,config)
    except ValueError:
        pass
    else:
        raise ValueError("invalid design evaluated")
v=pack(DESIGNS["A8"])
r=p.simulate(v,{"level":1})
require(r.shape==(3,) and max(abs(r[0]-0.964741598),abs(r[1]-0.977335652))<1e-7,"config mismatch")
v=pack(DESIGNS["U8"])
v[2,0]+=50
fresh=p.simulate(v)
require(np.all(np.isfinite(fresh)) and abs(fresh[2]-1)<1e-10,"unlisted design")
print(json.dumps(dict(api_version=engibench.__version__,fixture_rows=len(stored),
                      max_fixture_discrepancy=max(changes),unlisted_three_objectives=fresh.tolist(),
                      level_override=r.tolist(),seed_repeat=True,rejected=4,network_required=False),indent=2))
