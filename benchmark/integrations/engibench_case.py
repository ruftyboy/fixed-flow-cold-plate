"""Local optional problem for the EngiBench 0.3.0 API. No registration or remote data."""
import os,sys
from pathlib import Path
for key in ("HF_HUB_OFFLINE","HF_DATASETS_OFFLINE","HF_HUB_DISABLE_TELEMETRY"):
    os.environ[key]="1"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"pilot"))
from dataclasses import dataclass
from fractions import Fraction as Q
import numpy as np
from datasets import Dataset,DatasetDict
from gymnasium import spaces
from engibench.core import Problem,ObjectiveDirection,SimulationResult
from engibench import constraint
from plate_case import require,geometry,CASE,DESIGNS,read_json
from run_case import evaluate

NAMES=tuple(CASE["objectives_minimize"])


def pack(rows):
    a=np.zeros((14,3),dtype=np.int64)
    for i,row in enumerate(geometry(rows)):
        for j,q in enumerate(row):
            require((1000*q).denominator==1,"integer micrometre subset only")
            a[i,j]=int(1000*q)
    return a


def unpack(design):
    require(isinstance(design,np.ndarray) and design.shape==(14,3) and design.dtype==np.dtype(np.int64),
            "expected (14,3) int64 in micrometres")
    end=14
    while end and not design[end-1].any():
        end-=1
    return geometry([[Q(int(x),1000) for x in line] for line in design[:end]])


@constraint.constraint(categories=constraint.THEORY|constraint.IMPL)
def valid_design(design,level):
    try:
        unpack(design)
        require(type(level) is int and level in (0,1,2),"use an integer mesh level from 0 to 2")
    except (ValueError,TypeError) as exc:
        raise AssertionError(str(exc)) from exc


@dataclass
class PlateResult(SimulationResult):
    report: dict


class ParallelPlate(Problem[np.ndarray]):
    """All five loads are fixed. The dataset is a five-row integration fixture at level 0."""
    version=0
    objectives=tuple((name,ObjectiveDirection.MINIMIZE) for name in NAMES)
    dataset_id="local-only:plate-controls-v0"
    container_id=None
    design_space=spaces.Box(low=0,high=24000,dtype=np.int64,shape=(14,3))
    design_constraints=(valid_design,)

    @dataclass(frozen=True)
    class Conditions:
        """No adjustable physical conditions."""

    @dataclass(frozen=True)
    class Config(Conditions):
        level:int=0

    def __init__(self,seed=0,level=0):
        require(type(level) is int and level in (0,1,2),"bad mesh level")
        self.config=self.Config(level)
        self.conditions=self.Conditions()
        self._dataset=None
        super().__init__(seed=seed)

    @property
    def dataset(self):
        if self._dataset is None:
            rows=read_json(Path(__file__).with_name("controls.json"))
            values={k:[float(r[k]) for r in rows] for k in NAMES}
            values["design"]=[pack(DESIGNS[r["id"]]).tolist() for r in rows]
            values["id"]=[r["id"] for r in rows]
            values["level"]=[0]*len(rows)
            self._dataset=DatasetDict({"train":Dataset.from_dict(values)})
        return self._dataset

    def random_design(self):
        split=self.dataset["train"]
        i=int(self.np_random.integers(len(split)))
        return np.asarray(split[i]["design"],dtype=np.int64),i

    def simulate_verbose(self,design,config=None):
        config={} if config is None else config
        require(type(config) is dict and set(config)<={"level"},"only the mesh level can change")
        issues=self.check_constraints(design,config)
        if issues:
            raise ValueError(str(issues))
        report=evaluate(unpack(design),config.get("level",self.config.level))
        return PlateResult(np.array([report["ratios"][k] for k in NAMES]),report)

    def render(self,design,*,open_window=False):
        require(not open_window,"local RGB return only")
        img=np.empty((74,960,3),dtype=np.uint8)
        img[:]=[188,192,199]
        x=(np.arange(960)+.5)/40
        z=(73.5-np.arange(74))[:,None]/40
        for c,w,d in unpack(design):
            mask=(np.abs(x-float(c))<=float(w)/2)&(z>=float(Q("1.55")-d))&(z<=1.55)
            img[mask]=[12,115,161]
        return img
