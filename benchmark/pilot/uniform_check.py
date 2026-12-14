"""Numerical resolution experiment for the uniform reference load only.

The half-pitch reduction applies only to U8 under uniform heating (C4).
This is a numerical demonstration. No certificate data are used.
"""
from pathlib import Path
import sys
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse,json,time
import numpy as np
from scipy.sparse.linalg import splu
from finite_volume import _rectangle,_operators
from plate_case import require,CASE_SHA


def half_mesh(m,ny):
    require(type(m) is int and 2 <= m <= 12 and type(ny) is int and 4<=ny<=64,
            "reference run size outside local limits")
    # x=0 is a pitch boundary. x=1.5 is the first duct centre.
    x=np.r_[np.linspace(0,.9,m+1)[:-1],np.linspace(.9,1.5,m+1)]
    y=np.linspace(0,24,ny+1)
    z=np.r_[np.linspace(0,.65,m+1)[:-1],np.linspace(.65,1.55,2*m+1)[:-1],
            np.linspace(1.55,1.85,(m+1)//2+1)]
    branch=np.zeros((len(z)-1,len(x)-1),int)
    branch[m:3*m,m:]=1
    share=np.zeros_like(branch,dtype=float)
    u=_rectangle(np.linspace(0,1.2,2*m+1),np.linspace(0,.9,2*m+1))
    share[m:3*m,m:]=u[:,:m]/(8*u.sum())
    require(abs(16*share.sum()-1)<1e-13,"half-pitch flow mismatch")
    return dict(x_faces_mm=x,y_faces_mm=y,z_faces_mm=z,water_branch=branch,flow_share=share)


def run(m,ny):
    start=time.perf_counter()
    mesh=half_mesh(m,ny)
    ids,C,D,inlet,flux,area,r = _operators(mesh)
    rate=0.065/60000
    A=(C+rate*D).tocsc()
    rhs=np.zeros(ids.size)
    rhs[ids[:,0,:]]=area*32/.024**2
    factor=splu(A,permc_spec="MMD_AT_PLUS_A")
    raw=factor.solve(rhs)
    del factor
    T=raw.reshape(ids.shape)
    face=T[:,0,:]+r*32/.024**2
    release=float(16*rate*np.sum(flux*T[-1]))
    loss=float(16*np.sum(inlet*T[0]))
    err=float(np.abs(A@raw-rhs).max())
    require(abs(16*rhs.sum()-32)<1e-10 and T.min()>=-1e-9 and err<1e-8
            and abs(release+loss-32)<1e-7,"numerical check failed")
    return dict(m=m,ny=ny,half_shape_yzx=list(ids.shape),cells=int(ids.size),
                mean_K=float(np.sum(face*area)/area.sum()),peak_K=float(face.max()),
                inlet_conduction_out_W=loss,advective_out_W=release,
                imbalance_W=32-release-loss,local_residual_max_W=err,
                wall_s=time.perf_counter()-start)


def series(fine=False):
    stages=[(2,8),(4,16),(8,32)]
    if fine:
        stages=[(3,16),(6,32),(12,64)]
    return dict(case_sha256=CASE_SHA,scope="only U8 C4 uniform half pitch",
                method="cell-centred FV, upwind, heat rates scaled to full plate",
                estimates=[run(m,n) for m,n in stages])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fine",action="store_true",help="larger independent ladder, up to 64,512 unknowns")
    args=ap.parse_args()
    print(json.dumps(series(args.fine),indent=2,allow_nan=False))
