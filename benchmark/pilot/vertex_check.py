"""A second C4-only discretization. Node-centred, with a closed wet-inlet trace.

The solid and water share nodes. Axial transport uses integrated fluxes on
dual patches. The wet-inlet heat reaction is computed after the solve.
"""
from pathlib import Path
import sys
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse,json,time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from finite_volume import _rectangle
from uniform_check import half_mesh
from plate_case import require,CASE_SHA


def dual(nodes):
    return np.r_[nodes[0],(nodes[1:]+nodes[:-1])/2,nodes[-1]]


def run(m,ny):
    start=time.perf_counter()
    mesh=half_mesh(m,ny)
    x,y,z=(mesh[u+"_faces_mm"] for u in "xyz")
    nx,nz=x.size,z.size
    dx,dz=np.diff(x)*1e-3,np.diff(z)*1e-3
    alen,xlen=np.diff(dual(y))*1e-3,np.diff(dual(x))*1e-3
    dw=np.diff(y)*1e-3
    # Build transverse dual conductances per metre of axial length.
    # Each primal cell contributes half a face and a quarter area at each corner.
    edges=[]
    ids=np.arange(nx*nz).reshape(nz,nx)
    wet=np.zeros(nx*nz,dtype=bool)
    karea=np.zeros(nx*nz)
    for k,h in enumerate(dz):
        for i,w in enumerate(dx):
            liquid=(i>=m and m<=k<3*m)
            conductivity=.607 if liquid else 167.
            b=ids[k:k+2,i:i+2]
            karea[b]+=conductivity*w*h/4
            if liquid:
                wet[b]=True
            for j in (0,1):
                edges.append((b[j,0],b[j,1],conductivity*h/(2*w)))
                edges.append((b[0,j],b[1,j],conductivity*w/(2*h)))
    i,j,g=zip(*edges)
    A=sparse.coo_matrix((g,(i,j)),shape=(ids.size,ids.size)).tocsr()
    A=A+A.T
    transverse=sparse.diags(np.asarray(A.sum(axis=1)).ravel())-A
    inc=sparse.diags([-np.ones(ny),np.ones(ny)],[0,1],shape=(ny,ny+1))
    axial=inc.T@sparse.diags(1/dw)@inc
    K=sparse.kron(sparse.diags(alen),transverse,format="csr")+sparse.kron(
        axial,sparse.diags(karea),format="csr")
    # Integrate all dual patches on a reflected rectangular duct, including
    # half cells at the material boundaries and at the symmetry plane.
    short=dual(z[m:3*m+1]-z[m])
    half=dual(x[m:]-x[m])
    full=np.r_[half,2*half[-1]-half[-2::-1]]
    area_profile=_rectangle(full,short)
    flux=np.zeros((nz,nx))
    flux[m:3*m+1,m:]=area_profile[:,:m+1]*(997*4182*.065/60000)/(8*area_profile.sum())
    require(abs(16*flux.sum()-997*4182*.065/60000)<1e-11 and np.array_equal(flux.ravel()>0,wet),
            "dual patch flux mismatch")
    up=sparse.diags([np.ones(ny+1),-np.ones(ny)],[0,-1])
    A=K+sparse.kron(up,sparse.diags(flux.ravel()),format="csr")
    shape=(ny+1,nz,nx)
    rhs=np.zeros(shape)
    area=np.outer(alen,xlen)
    rhs[:,0,:]=area*(32/.024**2)
    require(abs(rhs.sum()-2)<1e-11,"applied heat")
    free=np.ones(rhs.size,dtype=bool)
    free[:ids.size]=~wet
    T=np.zeros(rhs.size)
    factor=splu(A[free,:][:,free].tocsc(),permc_spec="MMD_AT_PLUS_A")
    T[free]=factor.solve(rhs.ravel()[free])
    del factor
    defect=rhs.ravel()-A@T
    err=float(np.abs(defect[free]).max())
    leak=float(16*defect[~free].sum())
    T=T.reshape(shape)
    adv=float(16*np.sum(T[-1]*flux))
    mean=float(np.sum(T[:,0,:]*area)/area.sum())
    peak=float(np.max(T[:,0,:]))
    require(abs(adv+leak-32)<1e-7 and T.min()>=-1e-9 and err<1e-8,"vertex heat accounting")
    return dict(m=m,ny=ny,half_shape_yzx=list(shape),unknowns=int(free.sum()),
                mean_K=mean,peak_K=peak,advective_out_W=adv,
                inlet_conduction_out_W=leak,imbalance_W=32-leak-adv,
                local_residual_max_W=err,wall_s=time.perf_counter()-start)


def series(fine=False):
    stages=[(3,16),(6,32),(12,64)] if fine else [(2,8),(4,16),(8,32)]
    return dict(case_sha256=CASE_SHA,scope="only U8 C4 uniform half pitch",
                method="vertex control volumes, upwind, heat rates scaled to full plate",
                estimates=[run(m,n) for m,n in stages])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fine",action="store_true",help="larger independent ladder")
    args=ap.parse_args()
    print(json.dumps(series(args.fine),indent=2,allow_nan=False))
