"""Small local consistency tests. Assemble the full C4 plate a second way."""
import sys
from pathlib import Path
if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import json, math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from plate_case import require, DESIGNS, hydraulic, mirror, U8, CASE_SHA
from uniform_check import run
from finite_volume import _rectangle, grid, solve


def sine_integrals(x,z):
    # Independent double sine expansion of the rectangular Poisson equation.
    # Matrix entry includes the two sine integrals. Dimensions are mm^4.
    a,b=x[-1],z[-1]
    n=np.arange(1,2048,2,dtype=float)
    dx=np.diff(np.cos(np.pi*x[:,None]*n/a),axis=0)/n**2
    dz=np.diff(np.cos(np.pi*z[:,None]*n/b),axis=0)/n**2
    response=1/((n[:,None]/b)**2+(n[None,:]/a)**2)
    return 16*a*b/np.pi**6 * (dz@response@dx.T)


def full_loop():
    # m=2. Eight unfolded ducts with 32 equally ordered x cells. No half-cell assembly.
    x=np.tile([.45,.45,.30,.30,.30,.30,.45,.45],8)*.001
    z=np.array([.325,.325,.225,.225,.225,.225,.30])*.001
    ny=8
    dy=.024/ny
    nx,nz=len(x),len(z)
    width=nx*nz
    M=ny*width
    v=sine_integrals(np.linspace(0,1.2,5),np.linspace(0,.9,5))
    capacity=997*4182*(.065/60000)*v/(8*v.sum())
    a,b,vals=[],[],[]
    rhs=np.zeros(M)
    face_weights=np.zeros(M)
    def wet(i,k):
        return 2<=i%8<6 and 2<=k<6
    def kappa(i,k):
        return .607 if wet(i,k) else 167.
    def add(t,u,g):
        a.append(t)
        b.append(u)
        vals.append(g)
    for j in range(ny):
        for k,dz in enumerate(z):
            for i,dx in enumerate(x):
                t=j*width+k*nx+i
                mat=kappa(i,k)
                if k==0:
                    face_weights[t]=dx*dy/.024**2
                    rhs[t]=32*face_weights[t]
                # Resistances in series, attached face by face.
                if i+1<nx:
                    res=dx/(2*mat)+x[i+1]/(2*kappa(i+1,k))
                    g=dy*dz/res
                    add(t,t,g);add(t+1,t+1,g);add(t+1,t,-g);add(t,t+1,-g)
                if k+1<nz:
                    res=dz/(2*mat)+z[k+1]/(2*kappa(i,k+1))
                    g=dy*dx/res
                    add(t,t,g);add(t+nx,t+nx,g);add(t+nx,t,-g);add(t,t+nx,-g)
                if j+1<ny:
                    g=dx*dz*mat/dy
                    add(t,t,g);add(t+width,t+width,g);add(t+width,t,-g);add(t,t+width,-g)
                if wet(i,k):
                    f=capacity[k-2,i%8-2]
                    add(t,t,f)
                    if j:
                        add(t,t-width,-f)
                    else:
                        add(t,t,dx*dz*mat*2/dy)
    A=coo_matrix((vals,(a,b)),shape=(M,M)).tocsr()
    T=spsolve(A,rhs,permc_spec="COLAMD")
    delta=32/.024**2*z[0]/(2*167)
    mean=float(face_weights@T+delta)
    peak=float(T[face_weights>0].max()+delta)
    require(abs(sum(rhs)-32)<1e-10 and np.max(np.abs(A@T-rhs))<1e-8,"second balance")
    reduced=run(2,8)
    require(max(abs(reduced["mean_K"]-mean),abs(reduced["peak_K"]-peak))<1e-7,"full and reduced disagree")
    return dict(full_cells=M,full_mean_K=mean,full_peak_K=peak,half_cells=reduced["cells"],
                half_mean_K=reduced["mean_K"],half_peak_K=reduced["peak_K"])


def full_vertex_loop():
    # Independent eight-duct assembly, one brick at a time, all 12 edges.
    # C4, same m=2 and ny=8 lines as the cell-centred full test.
    from vertex_check import run as vertex_run
    widths=np.tile([.45,.45,.30,.30,.30,.30,.45,.45],8)*.001
    heights=np.array([.325,.325,.225,.225,.225,.225,.30])*.001
    dy=.024/8
    nodes=np.arange(9*8*65).reshape((9,8,65))
    pins=np.zeros(nodes.size,dtype=bool)
    a,b,w=[],[],[]
    F=np.zeros(nodes.size)
    def edge(p,q,g):
        a.extend((p,q,p,q))
        b.extend((p,q,q,p))
        w.extend((g,g,-g,-g))
    for j in range(8):
        for k,dz in enumerate(heights):
            for i,dx in enumerate(widths):
                elem=nodes[j:j+2,k:k+2,i:i+2]
                wet=2<=k<6 and 2<=i%8<6
                kappa=.607 if wet else 167.
                quarter=kappa*dx*dy*dz/4
                if wet and not j:
                    pins[elem[0]]=True
                if not k:
                    F[elem[:,0,:]]+=32*dx*dy/(4*.024**2)
                for l in (0,1):
                    for m in (0,1):
                        edge(*elem[l,m,:],quarter/dx**2)
                        edge(*elem[l,:,m],quarter/dz**2)
                        edge(*elem[:,l,m],quarter/dy**2)
    v=sine_integrals(np.array([0,.15,.45,.75,1.05,1.2]),
                     np.array([0,.1125,.3375,.5625,.7875,.9]))
    f=997*4182*(.065/60000)*v/(8*v.sum())
    for j in range(1,9):
        for n in range(8):
            for k in range(5):
                for i in range(5):
                    t=nodes[j,2+k,2+8*n+i]
                    a.extend((t,t))
                    b.extend((t,nodes[j-1,2+k,2+8*n+i]))
                    w.extend((f[k,i],-f[k,i]))
    A=coo_matrix((w,(a,b)),shape=(nodes.size,nodes.size)).tocsr()
    T=np.zeros_like(F)
    T[~pins]=spsolve(A[~pins,:][:,~pins],F[~pins],permc_spec="COLAMD")
    mean=float(F@T/32)
    peak=float(np.max(T[nodes[:,0,:]]))
    reaction=float((F-A@T)[pins].sum())
    reduced=vertex_run(2,8)
    require(pins.sum()==200 and abs(F.sum()-32)<1e-9 and
            max(abs(reduced["mean_K"]-mean), abs(reduced["peak_K"]-peak),
                abs(reduced["inlet_conduction_out_W"]-reaction))<1e-7,"full and reduced nodal mismatch")
    return dict(full_unknowns=int((~pins).sum()),full_mean_K=mean,full_peak_K=peak,full_reaction_W=reaction,
                half_unknowns=reduced["unknowns"],half_mean_K=reduced["mean_K"],half_peak_K=reduced["peak_K"],
                half_reaction_scaled_W=reduced["inlet_conduction_out_W"])


def tests():
    out={"case_sha256":CASE_SHA,"uniform_equivalence":full_loop(),"vertex_equivalence":full_vertex_loop()}
    errors=[]
    for w,d in [(1.2,.9),(.6,1.2),(1.8,.6)]:
        x=w*np.array([0,.1,.4,.7,1])
        z=d*np.array([0,.13,.51,.91,1])
        u=_rectangle(x,z)
        err=float(np.abs(sine_integrals(x,z)-u).max()/u.sum())
        errors.append(err)
    require(max(errors)<1e-8,"profile discrepancy")
    out["max_cell_difference_fraction_of_duct"]=max(errors)
    for key in DESIGNS:
        g=grid(DESIGNS[key],0)
        require(abs(g["flow_share"].sum()-1)<1e-12,"volume flow")
        require(len(np.unique(g["water_branch"]))==len(DESIGNS[key])+1,"branch count")
        for idx,r in enumerate(hydraulic(DESIGNS[key])["fractions"],start=1):
            require(abs(g["flow_share"][g["water_branch"]==idx].sum()-r)<1e-12,"branch flow")
    left=solve(DESIGNS["A8"],0)["loads"]
    right=solve(mirror(DESIGNS["A8"]),0)["loads"]
    err=max(abs(left[s][f]-right[t][f]) for s,t in (("C1","C5"),("C4","C4"),("C5","C1"))
            for f in ("mean_K","peak_K"))
    require(err<1e-7 and abs(left["C1"]["peak_K"]-left["C5"]["peak_K"])>1e-3,"load reflection")
    out["reflection_max_error_K"]=err
    out["status"]="discrete checks passed"
    return out


if __name__=="__main__":
    print(json.dumps(tests(),indent=2,allow_nan=False))
