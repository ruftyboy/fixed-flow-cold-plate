"""Independent finite-volume illustration of the five-load cold plate.

The computed face averages and maxima are mesh observations. This module
contains no continuum bounds, fit to target answers, or proof data.
"""
import math
from fractions import Fraction as F
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from plate_case import CASE, LOADS, geometry, hydraulic, require

# Maximum x and z spacing (mm), number of axial control volumes.
LEVELS = (("1.0", "0.35", 16), ("0.60", "0.23", 32), ("0.40", "0.16", 48))
MAX_CELLS = 72000


def axis(walls, spacing, counts=None):
    knots = sorted(set(walls))
    if counts is not None:
        require(len(counts)==len(knots)-1 and all(type(v) is int and 1<=v<=128 for v in counts),
                "one positive count per segment required")
    faces = [knots[0]]
    for k,(a,b) in enumerate(zip(knots,knots[1:])):
        require(b-a >= F(1,10**6), "near-coincident knots below reference mesh limit")
        n = math.ceil((b-a)/F(spacing)) if counts is None else counts[k]
        faces.extend(a+(b-a)*j/n for j in range(1,n+1))
    return faces


def _rectangle(x, z):
    """Integral per cell of the no-slip solution of -Laplacian(t)=1, in mm^4."""
    flip = x[-1] < z[-1]
    xi, eta = (z, x) if flip else (x, z)
    a, b = xi[-1], eta[-1]
    n = np.arange(1,512,2,dtype=float)[:,None]
    s = np.pi*n/b
    short = -np.diff(np.cos(s*eta), axis=1)/s
    removed = (np.exp(-s*xi[:-1])+np.exp(-s*(a-xi[1:]))) * (-np.expm1(-s*np.diff(xi)))
    correction = removed/(s*(1+np.exp(-s*a)))
    # Integrate eta*(b-eta)/2 analytically to match the hydraulic series.
    mid = (eta[:-1]+eta[1:])/2
    parabola = np.diff(eta)*(mid*(b-mid)-np.diff(eta)**2/12)/2
    result = np.outer(parabola,np.diff(xi))-(short*(4*b*b/np.pi**3/n**3)).T @ correction
    return result.T if flip else result


def _bell(faces, center, sigma):
    e = [math.erf((v-float(center))/(float(sigma)*math.sqrt(2))) for v in faces]
    return np.diff(e)/(e[-1]-e[0])


def grid(rows, level, *, fixed=None):
    ducts = geometry(rows)
    require(type(level) is int and 0 <= level < len(LEVELS), "use level 0, 1 or 2")
    dx, dz, ny = LEVELS[level]
    w, length, h = map(F,CASE["box_mm"])
    roof = F(CASE["liquid_top_mm"])
    rect = [(c-u/2,c+u/2,roof-v) for c,u,v in ducts]
    cx,cz = (None,None) if fixed is None else fixed
    xs = axis([F(0), w]+[a for l,r,b in rect for a in (l,r)], dx, cx)
    zs = axis([F(0),roof,h]+[b for l,r,b in rect], dz, cz)
    nx,nz = len(xs)-1,len(zs)-1
    require(nx*nz*ny <= MAX_CELLS, "mesh too large for reference solver, use a lower level")
    x,z = np.array(xs,float),np.array(zs,float)
    y = np.linspace(0,float(length),ny+1)
    branch = np.zeros((nz,nx),dtype=np.int32)
    share = np.zeros((nz,nx))
    flow = hydraulic(ducts)
    for i,(l,r,b) in enumerate(rect):
        i0,i1 = xs.index(l),xs.index(r)
        k0,k1 = zs.index(b),zs.index(roof)
        u = _rectangle(x[i0:i1+1]-x[i0], z[k0:k1+1]-z[k0])
        require(np.min(u)>0 and math.isclose(u.sum(),flow["G_mm4"]*flow["fractions"][i],
                                             rel_tol=2e-10), "profile integration failed")
        branch[k0:k1,i0:i1] = i+1
        share[k0:k1,i0:i1] = u * (flow["fractions"][i]/u.sum())
    sx,sy = CASE["gaussian_sigma_mm"]
    uniform = np.outer(np.diff(y),np.diff(x))/(float(length)*float(w))
    heat = {}
    for key,(_,watts,f,x0,y0) in LOADS.items():
        bell = np.outer(_bell(y,y0,sy),_bell(x,x0,sx))
        heat[key] = float(watts)*(float(1-f)*uniform+float(f)*bell)
        require(np.all(heat[key]>0) and abs(heat[key].sum()-float(watts))<1e-10,
                "heat integration failed")
    return dict(x_faces_mm=x,y_faces_mm=y,z_faces_mm=z,water_branch=branch,
                flow_share=share,base_heat_W=heat,hydraulics=flow)


def _operators(mesh):
    dx,dy,dz = (np.diff(mesh[c+"_faces_mm"])*1e-3 for c in "xyz")
    wet = mesh["water_branch"]>0
    kw,ks = float(CASE["water"]["k_W_mK"]),float(CASE["solid"]["k_W_mK"])
    k = np.where(wet,kw,ks)
    ids = np.arange(len(dx)*len(dy)*len(dz)).reshape(len(dy),len(dz),len(dx))
    size = ids.size
    plane = np.outer(dz,dx)
    inlet = 2*kw*wet*plane/dy[0]
    # Total conductive transmissibility across each face in W/K.
    gx = np.outer(dy,dz)[:,:,None]/((dx[:-1]/k[:,:-1]+dx[1:]/k[:,1:])/2)
    gz = (dy[:,None,None]*dx)/((dz[:-1,None]/k[:-1]+dz[1:,None]/k[1:])/2)
    gy = (plane*k)/((dy[1:]+dy[:-1])[:,None,None]/2)
    a = np.concatenate([ids[:,:,:-1].ravel(), ids[:,:-1,:].ravel(), ids[:-1].ravel()])
    b = np.concatenate([ids[:,:,1:].ravel(), ids[:,1:,:].ravel(), ids[1:].ravel()])
    g = np.concatenate([gx.ravel(),gz.ravel(),gy.ravel()])
    off = sparse.coo_matrix((-g,(a,b)),shape=(size,size)).tocsc()
    diag = np.bincount(a,g,minlength=size)+np.bincount(b,g,minlength=size)
    diag[ids[0]] += inlet
    conduction = off+off.T+sparse.diags(diag,format="csc")
    capacity = float(CASE["water"]["rho_kg_m3"])*float(CASE["water"]["cp_J_kgK"])
    flux = capacity*mesh["flow_share"]
    # First order upwind. Incoming temperature is zero. No conductive outlet term.
    transport = sparse.diags(np.tile(flux.ravel(),len(dy)),format="csc")
    transport += sparse.coo_matrix((-np.tile(flux.ravel(),len(dy)-1),
                    (ids[1:].ravel(),ids[:-1].ravel())),shape=(size,size)).tocsc()
    return ids,conduction,transport,inlet,flux,np.outer(dy,dx),dz[0]/(2*ks)


def solve(rows, level=0, *, fixed=None):
    mesh = grid(rows,level,fixed=fixed)
    ids,C,D,inlet,flux,area,r = _operators(mesh)
    by_load = mesh["hydraulics"]["by_load"]
    results = {}
    for q in sorted(set(load[0] for load in LOADS.values())):
        keys = [k for k in LOADS if LOADS[k][0]==q]
        rate = by_load[keys[0]]["Q_m3_s"]
        A = (C+rate*D).tocsc()
        rhs = np.zeros((ids.size,len(keys)),order="F")
        for j,key in enumerate(keys):
            rhs[ids[:,0,:],j] = mesh["base_heat_W"][key]
        factor = splu(A,permc_spec="MMD_AT_PLUS_A")
        T = factor.solve(rhs)
        del factor
        error = A@T-rhs
        require(np.isfinite(T).all() and T.min()>=-1e-9, "invalid temperature")
        for j,key in enumerate(keys):
            cell = T[:,j].reshape(ids.shape)
            heat = mesh["base_heat_W"][key]
            face = cell[:,0,:]+r*heat/area
            adv = float(rate*np.sum(flux*cell[-1]))
            leak = float(np.sum(inlet*cell[0]))
            imbalance = float(heat.sum()-adv-leak)
            err = float(np.abs(error[:,j]).max())
            require(abs(imbalance)<1e-7 and err<1e-8, "discrete heat balance failed")
            results[key] = dict(mean_K=float(np.sum(face*area)/area.sum()),
                          peak_K=float(face.max()),power_W=by_load[key]["power_W"],
                          balance=dict(applied_W=float(heat.sum()),advective_out_W=adv,
                                       inlet_conduction_out_W=leak,imbalance_W=imbalance,
                                       local_residual_max_W=err))
    return {"shape_yzx":list(ids.shape),"loads":{k:results[k] for k in LOADS}}
