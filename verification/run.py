"""Direct continuum certificate for the fixed-flow rectangular cold plate.
Read README.md for the governing equations, proof and interpretation.
Requires NumPy and Python, with IEEE-754 binary64, gradual underflow and assertions.
Reads one local stream of comparison fields. Never reads a computed bound.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from functools import lru_cache
from types import SimpleNamespace
import hashlib, lzma, math, sys
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
assert sys.float_info.mant_dig==53 and sys.float_info.radix==2 and sys.float_info.rounds==1
assert np.finfo(np.float64).eps==2**-52
assert np.nextafter(0.,1.)*np.float64(2.)>np.nextafter(0.,1.)
FILE=Path(__file__).resolve().with_name('witness.xz')
PIN='75800e93fe928bf249695d880122479924030c50f49d9ddb2a9de75461d67a8b'
CUTS=[
    1000000, 1018000, 1036324, 1054977, 1073966, 1093297, 1112976, 1133009, 1153403, 1174164,
    1195298, 1216813, 1238715, 1261011, 1283709, 1306815, 1330337, 1354283, 1378660, 1403475,
    1428737, 1454454, 1480634, 1507285, 1534416, 1562035, 1590151, 1618773, 1647910, 1677572,
    1707768, 1738507, 1769800, 1801656, 1834085, 1867098, 1900705, 1934917, 1969745, 2005200,
    2041293, 2078036, 2115440, 2153517, 2192280, 2231741, 2271912, 2312806, 2354436, 2396815,
    2439957, 2483876, 2528585, 2574099, 2620432, 2667599, 2715615, 2764496, 2814256, 2864912,
    2916480, 2968976, 3022417, 3076820, 3132202, 3188581, 3245975, 3304402, 3363881, 3424430,
    3486069, 3548818, 3612696, 3677724, 3743923, 3811313, 3879916, 3949754, 4020849, 4093224,
    4166902, 4241906, 4318260, 4395988, 4475115, 4555667, 4637669, 4721147, 4806127, 4892637,
    4980704, 5070356, 5181903, 5295904, 5412413, 5531486, 5653178, 5777547, 5904653, 6034555,
    6167315, 6302995, 6441660, 6583376, 6728210, 6876230, 7027507, 7182112, 7340118, 7501600,
    7666635, 7835300, 8007676, 8183844, 8363888, 8547893, 8735946, 8928136, 9124554, 9325294,
    9530450, 9740119, 9954401, 10173397, 10397211, 10625949, 10859719, 11098632, 11342801, 11592342,
    11847373, 12108015, 12374391, 12646627, 12924852, 13209198, 13499800, 13796795, 14100324, 14410531,
    14727562, 15051568, 15382702, 15721121, 16066985, 16420458, 16781708, 17150905, 17528224, 17913844,
    18307948, 18710722, 19122357, 19543048, 19972995, 20412400, 20861472, 21320424, 21789473, 22268841,
    22758755, 23259447, 23771154, 24294119, 24828589, 25374817, 25933062, 26503589, 27086667, 27682573,
    28291589, 28914003, 29550111, 30200213, 30864617, 31543638, 32237598, 32946825, 33671655, 34412431,
    35169504, 35943233, 36733984, 37542131, 38368057, 39212154, 40074821, 40956467, 41857509, 42778374,
    43719498, 44000000
]
KNOTS=[
    0, 2097152, 11863283, 32691364, 67108864, 117234361, 184930283, 271878590,
    379625062, 509607936, 663177692, 841611424, 1046123659, 1277874753, 1537977557, 1827502823,
    2147483648, 2467464473, 2756989739, 3017092543, 3248843637, 3453355872, 3631789604, 3785359360,
    3915342234, 4023088706, 4110037013, 4177732935, 4227858432, 4262275932, 4283104013, 4292870144,
    4294967296
]
WALL=[
    856312825, 856315287, 856391598, 856909917, 858812051, 863803323, 874228803, 892237628,
    918029782, 948259770, 977647561, 1005003682, 1034969334, 1066414388, 1090439124, 1111297329,
    1130979203, 1140205289, 1145071569, 1144408362, 1140584001, 1136699988, 1131984778, 1126396759,
    1121208602, 1117338763, 1114902971, 1113581102, 1112969436, 1112739805, 1112677559, 1112668406,
    1112668111
]
PRICES=[
    [390, 33191786, 170497435], [400, 32609973, 164068278], [425, 26604016, 103352543],
    [450, 26999556, 105400335], [475, 26906462, 102972043], [500, 25817064, 91557422],
    [525, 24623560, 79528337], [550, 24943823, 80826822], [575, 25280290, 82241294],
    [600, 25611703, 83599127], [625, 25953813, 85039088], [650, 26298161, 86490846],
    [680, 26717550, 88045495], [700, 27011860, 89587264], [720, 27310125, 91001698],
    [750, 27760758, 93193646], [775, 28148041, 95162975], [790, 28379375, 96414209],
    [800, 28551408, 97378830], [805, 28640130, 97842138], [806, 28661056, 98056210],
    [807, 28678824, 98149236], [808, 28696595, 98242275], [810, 28732149, 98428388],
    [815, 28830847, 98981999], [820, 28919861, 99447551], [830, 29101678, 100513903],
    [850, 29474051, 102519318], [875, 29939427, 105134153], [900, 30430193, 108130922],
    [925, 30923004, 111048418], [950, 31426036, 114249102], [975, 31940459, 117426196],
    [1000, 32460280, 120679232], [1025, 32999376, 124332955], [1050, 33535846, 127779172],
    [1075, 34080628, 131331283], [1100, 34637297, 135018395], [1110, 34873498, 137080283],
    [1115, 34984209, 137764939], [1120, 35096274, 138462035], [1150, 35779504, 142754575],
    [1175, 36382138, 147338599], [1200, 36981287, 151604681], [1250, 38193042, 159936830],
    [1300, 39450749, 169349784], [1400, 42063329, 188773200], [1500, 44835536, 211960041],
    [1600, 47741930, 236987553], [1800, 53894748, 289794532], [2000, 60731769, 360026493],
    [2400, 75973310, 521454026], [3000, 89789074, 0], [3500, 109783486, 0],
    [4000, 131643051, 0], [4700, 165342620, 0]
]


def numbers(kind,shape):
    """Eight one-byte planes, least significant first. Little-endian i8 or f8."""
    n=math.prod(shape)
    raw=stream_in.read(n*8)
    assert len(raw)==n*8
    return np.frombuffer(raw,'u1').reshape(8,n).T.copy().view('<'+kind).reshape(shape)

def reference_fields():
    y,z,x=(numbers('i8',(d,)) for d in (141,71,40))
    dims=len(y),len(z),len(x)
    for a,end in zip((y,z,x),(24000000,1850000,1500000)):
        assert a[0]==0 and a[-1]==end and np.all(a>=0) and np.all(a<=end) and np.min(np.diff(a))>0
    i,j,k=aperture(z,x)
    q=numbers('f8',dims)
    coeff=numbers('f8',(1,))[0]
    outlet=np.zeros(dims[1:])
    outlet[i:j+1,k:]=numbers('f8',(j-i+1,len(x)-k))
    p=numbers('f8',tuple(2*(d-1) for d in dims))
    amp=numbers('f8',(3,))
    assert all(np.isfinite(a).all() for a in (q,coeff,outlet,p,amp))
    assert np.max(np.abs(q[0,i:j+1,k:]))==0
    return (y,z,x),B(q),F(float(coeff)),B(outlet),p,amp

def comparisons(n):
    r=numbers('i8',(n,))
    p=numbers('i8',(n,len(WALL),126))
    assert p.min()>-2**50 and p.max()<2**50
    for _ in range(2):
        for axis in (0,1):
            # Byte transport is separate from the proof. Check the cumulative sums fit.
            assert max(-int(p.min()),int(p.max()))*p.shape[axis]<2**63
            p.cumsum(axis=axis,dtype=np.int64,out=p)
    return r,p

# Outward arithmetic

np.seterr(over='raise',invalid='raise',divide='raise',under='ignore')
if not 0<np.nextafter(0.,1.)<np.finfo(float).tiny:raise RuntimeError('subnormals missing')
def dec(x,n=11,up=False):
    a=math.ceil(F(x)*10**n) if up else math.floor(F(x)*10**n)
    return ('-' if a<0 else '')+str(abs(a)//10**n)+'.'+str(abs(a)%10**n).zfill(n)
def dn(t):return np.nextafter(t,-np.inf)
def up(t):return np.nextafter(t,np.inf)
class B:
    """Closed intervals. Use val for rational input. In-place assignment only on B.zeros."""
    __array_priority__=1001
    __slots__=('l','u')
    def __init__(self,l,u=None):
        self.l=np.asarray(l,dtype=np.float64)
        self.u=self.l if u is None else np.asarray(u,dtype=np.float64)
    def __getitem__(self,k):return B(self.l[k],self.u[k])
    def __setitem__(self,k,d):
        assert self.l is not self.u
        v=val(d)
        self.l[k]=v.l;self.u[k]=v.u
    @property
    def shape(self):return self.l.shape
    @classmethod
    def zeros(cls,d):return cls(np.zeros(d),np.zeros(d))
    def __add__(self,d):
        v=val(d)
        return B(dn(self.l+v.l),up(self.u+v.u))
    __radd__=__add__
    def __neg__(self):return B(-self.u,-self.l)
    def __sub__(self,d):return self+-val(d)
    def __rsub__(self,d):return val(d)+-self
    def __mul__(self,d):
        v=val(d)
        a,b,c,e=self.l*v.l,self.l*v.u,self.u*v.l,self.u*v.u
        return B(dn(np.minimum(np.minimum(a,b),np.minimum(c,e))),
                 up(np.maximum(np.maximum(a,b),np.maximum(c,e))))
    __rmul__=__mul__
    def inv(self):
        assert np.all((self.l>0)|(self.u<0))
        return B(dn(1/self.u),up(1/self.l))
    def __truediv__(self,d):return self*val(d).inv()
    def __rtruediv__(self,d):return val(d)*self.inv()
    def __pow__(self,p):
        assert type(p) is int
        if p==0:return B(1)
        if p<0:return self.inv()**(-p)
        if p==1:return self
        a=self.l*self.l;b=self.u*self.u
        s=B(np.where((self.l<=0)&(self.u>=0),0,dn(np.minimum(a,b))),up(np.maximum(a,b)))
        if p==2:return s
        r=s**(p//2)
        return r*self if p%2 else r
    def sqrt(self):
        assert np.all(self.u>=0)
        return B(np.maximum(0,dn(np.sqrt(np.maximum(0,self.l)))),up(np.sqrt(self.u)))
    def diff(self,axis=0):
        m=[slice(None)]*len(self.shape)
        m[axis]=slice(1,None);hi=self[tuple(m)]
        m[axis]=slice(None,-1)
        return hi-self[tuple(m)]
    def reshape(self,*s):return B(self.l.reshape(*s),self.u.reshape(*s))
    def perm(self,*s):return B(self.l.transpose(*s),self.u.transpose(*s))
    def move(self,i,j):return B(np.moveaxis(self.l,i,j),np.moveaxis(self.u,i,j))
    def repeat(self,k,j):return B(self.l.repeat(k,axis=j),self.u.repeat(k,axis=j))
    @property
    def T(self):return B(self.l.T,self.u.T)
    def abs(self):return B(np.maximum(np.abs(self.l),np.abs(self.u)))
    def sum(self,axis=None):
        n=self.l.size if axis is None else self.shape[axis]
        assert n<2**31
        e=self.abs().u.sum(axis=axis)*float(8*n*2**-52)+1.e-280
        return B(dn(self.l.sum(axis=axis)-e),up(self.u.sum(axis=axis)+e))
    def __matmul__(self,other):
        return literal_product(self,other)
    def endpoints(self):
        assert self.l.ndim==0 and self.l<=self.u and np.isfinite([self.l,self.u]).all()
        return [float(self.l),float(self.u)]
    def maxabs(self):return float(np.max(self.abs().u))
def val(x):
    if isinstance(x,B):return x
    if isinstance(x,(F,str)):
        t=float(F(x))
        return B(dn(t),up(t))
    if type(x)==int:assert abs(x)<2**53
    return B(x)
def stack(a,j=0):return B(np.stack([v.l for v in a],axis=j),np.stack([v.u for v in a],axis=j))
def cat(a,j=0):return B(np.concatenate([v.l for v in a],axis=j),np.concatenate([v.u for v in a],axis=j))
def makepi():
    def atan(n):
        s=sum(F((-1)**i,n**(2*i+1)*(2*i+1)) for i in range(24))
        return s,s+F(1,49*n**49)
    a,b=atan(5);c,d=atan(239)
    z,w=16*a-4*d,16*b-4*c
    assert F('3.14159265358979')<z<w<F('3.14159265358980')
    return B(val(z).l,val(w).u)
pi=makepi()
rt3=B(3).sqrt()
def sinpi(n,d):
    assert np.asarray(n).dtype.kind in ('i','u') and type(d) is int and d>0 and d<2**40
    p=n%(2*d)
    x=pi*np.minimum(p%d,d-p%d)/d
    u=B(1);t=B(1);v=-(x**2)
    for k in range(1,17):
        t=t*v/((2*k)*(2*k+1))
        u=u+t
    cap=up(float(F(2**34,math.factorial(34))))
    return (u*x+B(-cap,cap))*np.where(p>=d,-1,1)
def negexp(x):
    assert np.min(x.l)>=-1.e-12
    a=B(np.minimum(60,x.l),np.minimum(60,x.u))/256
    y=B(1)
    for i in range(19,0,-1):y=1-a*y/i
    d=up(float(F(1,math.factorial(20))))
    y=(y+B(-d,d))**256
    return B(np.where(x.u>=60,0,np.maximum(0,y.l)),y.u)
def literal_product(a,b):
    # Apply to matrices (possibly batched), using a simple product and sum in the shared index.
    dot=lambda x,y:np.einsum('...ij,...jk->...ik',x,y,optimize=False)
    b=val(b)
    x=a.l;y=b.l
    n=x.shape[-1]
    assert n==y.shape[-2] and n<2**20
    dx=up(a.u-x);dy=up(b.u-y)
    # For 0<=u<=dx, 0<=v<=dy the perturbation is x*v+u*y+u*v.
    # The second term must also cover the product of the two widths.
    assert max(a.maxabs(),b.maxabs())<1.e50
    width=dot(np.abs(x),dy)+dot(dx,np.abs(y)+dy)
    margin=width+(32*n*2**-52)*dot(np.abs(x)+dx,np.abs(y)+dy)+1.e-240
    z=dot(x,y)
    return B(dn(z-margin),up(z+margin))

# Physical rectangular flow

water=F('.607')
solid=F(167)
nm=10**9
flow=F(997*4182,60000)*F('.065')
def duct():
    w=F('1.2');d=F('.9')
    ns=np.arange(1,8192,2,dtype=np.int64)
    x=negexp(pi*ns*w/d)
    terms=((1-x)/(1+x)/(B(ns)**5)).sum()
    terms+=B(0,val(F(1,4*8192**4)).u)
    G=w*d**3/12*(1-192*d*terms/(pi**5*w))
    assert 8*F(float(G.l))>F('.31572805') and 8*F(float(G.u))<F('.315729')
    return G,10**6*flow/(8*G)
@lru_cache(maxsize=3)
def surrogate(step=1500):
    # step in nanometres
    assert 900000%step==0 and 600000%step==0 and 500<=step<=5000
    z=np.arange(0,900001,step,dtype=np.int64)
    x=np.arange(0,600001,step,dtype=np.int64)
    G,rate=duct()
    high=2048
    u=np.arange(1,high,2,dtype=np.int64)
    sn=sinpi(z[1:-1,None]*u,900000)
    X=pi*B(u[:,None])/900000
    expo=(negexp(X*x[1:])+negexp(X*(1200000-x[1:])))/(1+negexp(X*1200000))
    dx=val(F(9,10))
    Y=B(z[1:-1,None])/10**6
    factor=4*dx**2/pi**3
    q=Y*(dx-Y)/2-factor*((sn/(B(u)**3))@expo)
    tail=negexp(pi*high*step/900000)*factor/(high**2)
    truth=(q+B(-tail.u,tail.u))*rate
    v=np.zeros((len(z),len(x)))
    v[1:-1,1:]=(truth.u+truth.l)/2
    node=(truth-v[1:-1,1:]).maxabs()
    # Bilinear interpolation is one-sided by directional concavity.
    pad=rate*F(step,10**6)**2/4
    j=up(float(pad.u)/2)
    # Define a real constant offset j, with no rounding of shifted nodes.
    err=B(node)+j
    assert err.u<60
    return z,x,B(v)+j,B(err.u),G,rate
def tables(grid,coarse):
    """Normalized 1D integrals against linear functions on grid. Columns are
    hats, squared hats, or products of two consecutive hats."""
    assert grid[0]==coarse[0]==0 and grid[-1]==coarse[-1]
    assert np.min(np.diff(grid))>0 and np.min(np.diff(coarse))>0
    allp=np.unique(np.r_[grid,coarse])
    left=allp[:-1]
    i=np.searchsorted(coarse,left,side='right')-1
    j=np.searchsorted(grid,left,side='right')-1
    n,m=len(coarse)-1,len(grid)
    width=B(np.diff(allp))/np.diff(coarse)[i]
    def collect(v,idx):
        target=i*m+idx
        assert np.min(target)>=0 and np.max(target)<n*m
        def binc(x):return np.bincount(target,weights=x,minlength=n*m).reshape(n,m)
        e=binc(v.abs().u)*float(8*len(i)*2**-52)+1.e-280
        return B(dn(binc(v.l)-e),up(binc(v.u)+e))
    out=[B.zeros((n,m)) for _ in range(9)]
    g=val(F(3,5)).sqrt()
    for pos,w in (((1-g)/2,F(5,18)),(B(.5),F(4,9)),((1+g)/2,F(5,18))):
        y=left+pos*np.diff(allp)
        u=rt3*(2*(y-coarse[i])/np.diff(coarse)[i]-1)
        s=(y-grid[j])/np.diff(grid)[j]
        for k,r in enumerate([B(1),u,u**2]):
            f=w*r*width
            out[k]+=collect(f*(1-s),j)+collect(f*s,j+1)
            out[3+k]+=collect(f*(1-s)**2,j)+collect(f*s**2,j+1)
            out[6+k]+=collect(f*s*(1-s),j)
    B0=cat(out[:3],0)
    z=B0[:n].sum(1)
    assert np.max(z.l)<=1 and np.min(z.u)>=1
    return B0,cat(out[3:6],0),cat(out[6:],0)[:,:-1]
def matrix(a,m,n):
    p=a.reshape(3,m,3,n).perm(1,3,0,2)
    j=np.arange(4)
    return p[:,:,j[:,None]//2+j//2,j[:,None]%2+j%2]
def fluid(z,x,step=1500):
    Z,X,v,err,G,rate=surrogate(step)
    A,R,T=tables(Z,z);C,S,U=tables(X,x)
    mass=A@v@C.T
    squares=(R@(v**2)@S.T+2*(T@(v[:-1]*v[1:])@S.T+
               R@(v[:,:-1]*v[:,1:])@U.T+
               T@(v[:-1,:-1]*v[1:,1:]+v[1:,:-1]*v[:-1,1:])@U.T))
    m,n=len(z)-1,len(x)-1
    M=matrix(mass,m,n)
    cov=matrix(squares,m,n)-M@M
    Bf=(M[:,:,0,0]*(B(np.diff(z))[:,None]/nm)*(B(np.diff(x))/nm)).sum()
    dv=err*F(54,10**8)
    goal=val(flow/16)
    assert (Bf-dv).u<goal.l and (Bf+dv).l>goal.u
    meta=dict(G=G.endpoints(),rate=rate.endpoints(),surrogate_capacity=Bf.endpoints(),
              uniform_error=err.endpoints()[1],step=step,max_cov_width=float(np.max(cov.u-cov.l)))
    return M,cov,err,rate,meta

# Edge and vertex integrals

alpha=F(1,26)
# indices are (wet, sector t>=v)
data={
    (0,True):(1000000000,1001185269,1003638659,1006978044,1010803452,1014808116),
    (0,False):(1001827780,1002554794,1004583723,1007551619,1011063474,1014808116),
    (1,True):(1000000000,875119205,760124939,660077311,576135773,506940770),
    (1,False):(0,125836063,243069442,346267831,433874651,506940770)}
# polynomial dictionary in (rho,b), allowing fractional powers of rho
def add(*P):
    q={}
    for p in P:
        for i,v in p.items():q[i]=q.get(i,0)+v
    return {i:v for i,v in q.items() if v}
def term(a,k=0,j=0):return {(F(k),j):F(a)}
def prod(a,*p):
    for b in p:
        z={}
        for (i,j),v in a.items():
            for (k,l),w in b.items():z[i+k,j+l]=z.get((i+k,j+l),0)+v*w
        a=z
    return a
def neg(a):return {i:-v for i,v in a.items()}
def integ(P):
    assert all(r>-2 and j>=0 for r,j in P)
    return sum(v/((r+2)*(j+1)) for (r,j),v in P.items())
def gradient(p,top):
    rdir={(r-1,j):(r-j)*c for (r,j),c in p.items() if j!=r}
    bdir={(r-1,j-1):j*c for (r,j),c in p.items() if j}
    return (rdir,bdir) if top else (bdir,rdir)
def angular(wet,top,stream):
    U=[F(v,10**9) for v in data[wet^stream,top]]
    # Newton forward interpolation at b=0,1/5,...,1
    R=term(1);Q={}
    for j in range(6):
        Q=add(Q,prod(term(U[0]),R))
        R=prod(R,add(term(F(-j,j+1)),term(F(5,j+1),0,1)))
        U=[b-a for a,b in zip(U,U[1:])]
    def sample(x):return sum(c*x**b for (_,b),c in Q.items())
    assert [sample(F(j,5)) for j in range(6)]==[F(v,10**9) for v in data[wet^stream,top]]
    a,b,c=sample(0),sample(F(1,2)),sample(1)
    if stream:
        return Q,[a,4*b-3*a-c,2*(a+c-2*b)]
    if not wet:return Q,[F(1),F(0),F(0)]
    return Q,([F(1),F(-1,2),F(0)] if top else [F(0),F(1,2),F(0)])
def coordinates(top):
    return term(1,1,int(not top)),term(1,1,int(top))
def field(wet,top,stream):
    x,y=coordinates(top)
    f,p=angular(wet,top,stream)
    P=add(prod(f,add(term(1,alpha),term(-1,1))),*(term(c,1,j) for j,c in enumerate(p)))
    if not stream:
        linear=add(x,prod(term(1-wet),y),prod(term(F(wet-2,2)),x,y))
        P=add(P,neg(linear))
    return P
def audit():
    for wet,top,stream in product((0,1),repeat=3):
        q,p=angular(wet,top,stream)
        P=field(wet,top,stream)
        assert not any(isinstance(v,float) for v in P.values())
        if not stream:
            assert all(sum(x for (r,j),x in P.items() if j==k)==0 for k in range(6))
        if not top and ((stream and not wet) or (not stream and wet)):
            assert all(j>0 for (r,j) in P)
        # Diagonal trace rho>0 with b=1 is independent of sector.
        H=field(wet,not top,stream)
        for i in {v for v,j in H}|{v for v,j in P}:
            assert sum(v for (r,j),v in H.items() if i==r)==sum(v for (r,j),v in P.items() if i==r)
    for stream in (0,1):
        for r in (alpha,F(1),F(2)):
            assert field(0,True,stream).get((r,0),0)==field(1,True,stream).get((r,0),0)
@lru_cache(None)
def thermal(wet,corner):
    E=L=F(0)
    cross={k:F(0) for k in product(range(2),repeat=3)}
    for top in (True,False):
        t,v=coordinates(top)
        one=term(1)
        tv=add(one,neg(v))
        T=field(wet,top,False)
        x,y=gradient(T,top)
        if corner:
            tang=(prod(term(F(1,2)),tv,tv),prod(term(F(1,2)),add(one,neg(prod(v,v))))) if wet else (
                add(v,prod(term(F(-1,2)),v,v)),prod(term(F(1,2)),v,v))
        else:tang=(term(F(1,2)),term(F(1,2)))
        W=add(*tang)
        E+=integ(prod(W,add(prod(x,x),prod(y,y))))
        L+=integ(prod(W,T,T))
        for i,j,k in cross:
            base=prod((add(one,neg(t)),t)[i],(tv,v)[j])
            a,b=gradient(base,top)
            cross[i,j,k]+=integ(prod(tang[k],add(prod(a,x),prod(b,y))))
    assert sum(cross.values())==0
    return E,L,cross
@lru_cache(None)
def stream(wet):
    out={(i,j,k):F(0) for i in (0,1) for j in (0,1,2) for k in (0,1)}
    E=F(0)
    for top in (True,False):
        t,v=coordinates(top)
        S=field(wet,top,True)
        x,y=gradient(S,top)
        E+=integ(add(prod(x,x),prod(y,y)))
        for axis,(normal,tangent,velocity) in enumerate(((t,v,prod(term(2*wet-1),y)),(v,t,x))):
            a=add(term(1),neg(normal))
            quadratic=[prod(a,add(term(1),prod(term(-2),normal))),prod(term(4),a,normal),
                       prod(normal,add(term(-1),prod(term(2),normal)))]
            linear=[term(1),add(prod(term(2),tangent),term(-1))]
            for i,j in product(range(3),range(2)):
                out[axis,i,j]+=integ(prod(velocity,quadratic[i],linear[j]))
    return E,out
def edge(wet,axial):
    _,p=angular(wet,bool(axial),True)
    # outgoing, scaled by delta/amplitude, in basis 1, (2 b-1)
    sign=(2*wet-1)*(1 if axial else -1)
    return sign*(p[1]+p[2]),sign*p[2]
def aperture(z,x):
    i,j,k=[int(q) for q in (np.searchsorted(z,650000),np.searchsorted(z,1550000),np.searchsorted(x,900000))]
    assert (z[i],z[j],x[k])==(650000,1550000,900000)
    return i,j,k
def rims(z,x):
    i,j,k=aperture(z,x)
    # axis, wall vertex, into-metal sign, wet tangent range, stream tangent range
    return [(2,k,-1,i,j,i),(1,i,-1,k,len(x)-1,k+1),(1,j,1,k,len(x)-1,k+1)]
def theta(z,x,h,Q):
    # Q is the regular trial q0 in nodal order y,z,x.
    audit()
    i,j,k=aperture(z,x)
    for a,l in ((z,i),(z,j),(x,k)):
        assert a[l+1]-a[l]==h==a[l]-a[l-1]
    result=F(0);wet_l2=F(0)
    out={}
    for axis,vertex,sgn,l,u,_ in rims(z,x):
        tang=x if axis==1 else z
        for wet in (0,1):
            o=sgn*(1-2*wet)
            tverts=[vertex,vertex+o]
            k0=water if wet else solid
            # At either water corner a triangle replaces each of two strips.
            for j0 in range(l-1,u+1):
                atleft=(j0==l-1+wet)
                atright=(j0==u-wet)
                special=atleft or (atright and axis==2)
                if not special and not l<=j0<u:continue
                if special:
                    end=l if atleft else u
                    tx=[end,end+(2*wet-1)*(1 if atleft else -1)]
                    assert abs(tang[tx[1]]-tang[tx[0]])==h
                else:tx=[j0,j0+1]
                width=F(abs(int(tang[tx[1]])-int(tang[tx[0]])),nm)
                E,L,A=thermal(wet,special)
                result+=k0*E*width
                if wet:wet_l2+=L*width*F(h,nm)**2
                for (a0,a1,a2),weight in A.items():
                    s=(a0,tverts[a1],tx[a2]) if axis==1 else (a0,tx[a2],tverts[a1])
                    out[s]=out.get(s,0)+weight*k0*width
    work=sum(val(c)*Q[m] for m,c in out.items())
    assert sum(out.values())==0
    return val(result),work,wet_l2

# Reference upper bound

def modes(u,idx):
    v=u.move(idx,0)
    w=B.zeros((2*len(v.l)-2,*v.shape[1:]))
    w[::2]=(v[1:]+v[:-1])/2
    w[1::2]=(v[1:]-v[:-1])/(2*rt3)
    return w.move(0,idx)
def lateral(u):return modes(modes(u,2),1)
def pack(u):return stack([u[:,a::2,b::2] for a,b in product((0,1),repeat=2)],3)
def modal_sum(x):return x[:,0::2,0::2]+x[:,1::2,0::2]+x[:,0::2,1::2]+x[:,1::2,1::2]
def gram(A,H,B0):
    return sum(A[...,i]*B0[...,j]*H[...,i,j] for i,j in product(range(4),repeat=2))
def q_sq(axes,dh,q,coef,mask,vol,K):
    y,z,x=axes
    reg=B(0)
    for i in range(3):
        value=lateral(q.move(i,0).diff())
        reg+=(modal_sum(value**2)/dh[i][:,None,None]**2*(vol*K).move(i,0)).sum()
    E,j,Lw=theta(z,x,int(y[1]),q)
    return reg+coef**2*E+2*coef*j,Lw
def filter_trial(y,d,V):
    # Approximate a continuous primitive for the unresolved volume. Untrusted Thomas solve.
    t=np.diff(y)/nm
    dx=d/(nm*np.pi)
    a=t[:,None,None]/3+dx**2/t[:,None,None]
    c=t[:,None,None]/6-dx**2/t[:,None,None]
    s=V.l
    u=(2*s[:-1]+s[1:])*t[:,None,None,None]/6
    u[1:]+=(2*s[1:-1]+s[:-2])*t[:-1,None,None,None]/6
    w=a.copy();w[1:]+=a[:-1]
    for i in range(1,len(w)):
        h=c[i-1]/w[i-1]
        w[i]-=h*c[i-1]
        u[i]-=h[:,:,None]*u[i-1]
    trial=np.zeros_like(s)
    for j in range(len(w)-1,-1,-1):
        trial[j]=(u[j]-c[j,:,:,None]*trial[j+1])/w[j,:,:,None]
    assert np.isfinite(trial).all() and np.max(np.abs(trial[-1]))==0
    return B(trial)
def time_norm(V,W,H):
    a=V[:-1];b=V[1:]
    if H is None:return ((a**2+a*b+b**2).sum(3)*W).sum()/3
    return ((gram(a,H,a)+gram(a,H,b)+gram(b,H,b))*W).sum()/3
def water_info(axes,dh,q,qo,coef,wet_l2,step):
    y,z,x=axes
    i,j,k=aperture(z,x)
    M,cov,dev,rate,report=fluid(z[i:j+1]-z[i],x[k:]-x[k],step)
    base=dh[1][i:j,None]*dh[2][k:]
    Q=pack(lateral(q[:,i:j+1,k:]))
    R=pack(lateral(qo[None,i:j+1,k:]))[0]
    h=Q[-1]-2*R
    V=Q-Q[-1]+R
    outlet=[]
    for u in (Q[-1],h):
        sh=(u**2).sum(2)*dev
        outlet.append(((gram(u,M,u)+sh)*base).sum()/2)
    Z=stack([sum(M[:,:,a,b]*V[:,:,:,b] for b in range(4)) for a in range(4)],3)
    load=B.zeros((len(y),2*(len(z)-1),2*(len(x)-1)))
    # Z is the projection at knots. Its difference in reverse order is the integrated cell source.
    for a,b in product((0,1),repeat=2):load[:,2*i+a:2*j:2,2*k+b::2]=Z[...,2*a+b]
    # The correction prices below are norms of physically different errors, including the shared outlet.
    mass=dh[0][:,None,None]*base/water
    coefferror=dev*time_norm(V,mass,None).sqrt()
    maxbeta=rate*F(6,10)*F(int(y[1]),10**6)
    cornererror=maxbeta*abs(coef)*val(wet_l2/water).sqrt()
    diam=np.maximum(np.diff(z)[i:j,None],np.diff(x)[k:])
    trial=filter_trial(y,diam,V)
    d=trial.diff()*(B(diam)/nm/pi)[None,:,:,None]/dh[0][:,None,None,None]
    orth2=time_norm(V-trial,mass,cov)+(gram(d,cov,d)*mass).sum()
    return load,outlet,coefferror,cornererror,orth2.sqrt(),report
def free_grid(P,axis,width):
    # Face and midpoint numbers are selected as binary reals only.
    v=np.moveaxis(P,axis,0)
    a=v[::2];b=v[1::2]*(2/np.sqrt(3.))
    w=width.l.repeat(2,axis=1).repeat(2,axis=2)
    face=(a[1:]-a[:-1]-b[1:]-b[:-1])*(6/(w[1:]+w[:-1]))
    mid=3*b/w
    assert np.isfinite(face).all() and np.isfinite(mid).all()
    return B(face),B(mid,mid.copy())
def jumps(axes,d,amp):
    y,z,x=axes
    for s,(axis,index,sign,l,u,t) in enumerate(rims(z,x)):
        if d not in (0,axis):continue
        for wet in (0,1):
            o=sign*(1-2*wet)
            cell=index-(o<0)
            p=1 if not d else index+o
            vals=edge(wet,d==0)
            for n,c in enumerate(vals):
                # normalized linear polynomial on increasing Cartesian axis
                if n:c=val(c)*(o if d==0 else 1)/rt3
                val0=-F(float(amp[s]))*nm/int(y[1])*c
                v=slice(2*t,2*u,2)
                if d:idx=(n,v)
                elif axis==2:idx=(v,2*cell+n)
                else:idx=(2*cell+n,v)
                yield (p,*idx),val0
def stream_energy(axes,d,amp,poly):
    # Integrate the singular field against the whole current. No subtraction of any primal gradient.
    y,z,x=axes
    energy=B(0)
    for s,(axis,index,sign,l,u,t) in enumerate(rims(z,x)):
        if d not in (0,axis):continue
        width=B(np.diff(axes[3-axis])[t:u])/nm
        length=slice(2*t,2*u,2)
        a=F(float(amp[s]))
        for wet in (0,1):
            o=sign*(1-2*wet)
            cell=index-(o<0)
            K=water if wet else solid
            S,A=stream(wet)
            if d==0:energy+=(S*a*a/K)*width.sum()
            for b,n in product(range(3),range(2)):
                c=A[int(d!=0),b,n]
                if d==0:
                    p=poly[b]
                    v=p[0,length,2*cell+n] if axis==2 else p[0,2*cell+n,length]
                    if n:c*=o
                else:
                    v=poly[b if o>0 else 2-b][cell,n,length]
                    c*=sign
                w=2*a*F(int(y[1]),nm)*c/K
                energy+=w*(rt3 if n else 1)*(width*v).sum()
    return energy
def flux(axes,dh,mask,K,vol,load,P,amp):
    y,z,x=axes
    W=mask.repeat(2,axis=0).repeat(2,axis=1)
    imbalance=B.zeros(P.shape)
    price=B(0);streamprice=B(0)
    for d in (2,1,0):
        width=dh[d][:,None,None]/K.move(d,0)
        face,middle=free_grid(P,d,width)
        lower=B.zeros(middle.shape);upper=B.zeros(middle.shape)
        lower[1:]=face;upper[:-1]=face
        if d==1:lower[0,::2,::2]=-F(2,F('.0015')*F('.024'))
        target=B.zeros(face.shape)
        for key,jump in jumps(axes,d,amp):
            slot=(key[0]-1,*key[1:])
            assert 0<key[0]<len(axes[d])-1
            target[slot]=target[slot]+jump
        ratio=(width[1:]/(width[1:]+width[:-1])).repeat(2,1).repeat(2,2)
        lower[1:]=face-(1-ratio)*target
        upper[:-1]=face+ratio*target
        del ratio,face
        h=dh[d][:,None,None]
        if d==0:
            s=load[:-1,W]-load[1:,W]-imbalance[::2,W]*dh[0][:,None]
            r=-imbalance[1::2,W]*dh[0][:,None]
            # Start at the physical outlet. Preserve every prescribed stream jump.
            edge0=load[-1,W]
            for i in range(len(y)-2,-1,-1):
                if i<len(y)-2:edge0=edge0+target[i,W]
                upper[i,W]=edge0
                lower[i,W]=edge0+s[i]
                middle[i,W]=edge0+s[i]/2+rt3*r[i]/4
                edge0=lower[i,W]
            assert target[0,W].maxabs()>1 and lower[0,~W].maxabs()==0
        test=upper[:-1]-lower[1:]-target
        assert np.max(test.l)<=0 and np.min(test.u)>=0
        del target,test
        # minus divergence in constant and unit linear normal modes
        U=imbalance.move(d,0)
        U[::2]=U[::2]+(lower-upper)/h
        U[1::2]=U[1::2]+2*(2*middle-lower-upper)/(rt3*h)
        # Parseval in the three Legendre modes, independent of the usual Simpson correction.
        avg=(lower+4*middle+upper)/6
        line=(upper-lower)/(2*rt3)
        quad=(lower-2*middle+upper)/B(45).sqrt()
        h2=modal_sum(avg**2+line**2+quad**2).move(0,d)
        price+=(h2*vol/K).sum()
        streamprice+=stream_energy(axes,d,amp,(lower,middle,upper))
        del lower,upper,middle,U,avg,line,quad,h2
    eq=imbalance[::2,W]*dh[0][:,None]+load[1:,W]-load[:-1,W]
    eq1=imbalance[1::2,W]
    assert np.max(eq.l)<=0<=np.min(eq.u) and np.max(eq1.l)<=0<=np.min(eq1.u)
    dry=(modal_sum(imbalance[::2]**2+imbalance[1::2]**2)*vol)[:,~mask].sum().sqrt()
    return price,streamprice,dry
def verify(step=1500):
    axes,q,coef,r,P,amp=reference_fields()
    y,z,x=axes
    i,j,k=aperture(z,x)
    dh=[B(np.diff(a))/nm for a in axes]
    vol=dh[0][:,None,None]*dh[1][None,:,None]*dh[2]
    wet=np.zeros(vol.shape[1:],dtype=bool)
    wet[i:j,k:]=True
    assert all((u>t and u<=len(axes[3-axis])-1) for axis,p,s,l,u,t in rims(z,x))
    seen=np.zeros_like(wet)
    for axis,p,s,l,u,t in rims(z,x):
        for flag in (0,1):
            c=p-int(s*(1-2*flag)<0)
            key=(slice(t,u),c) if axis==2 else (c,slice(t,u))
            assert np.all(wet[key]==bool(flag)) and not np.any(seen[key])
            seen[key]=True
    K=B(np.broadcast_to(wet,vol.shape))*water+B(np.broadcast_to(~wet,vol.shape))*solid
    qs,qmass=q_sq(axes,dh,q,coef,wet,vol,K)
    load,o,dev,rim,unres,meta=water_info(axes,dh,q,r,coef,qmass,step)
    assert F(float(meta['uniform_error']))<F('4.024')
    reg,stream0,dry=flux(axes,dh,wet,K,vol,load,P,amp)
    # Exact upper using one skew test q. Outlet in the dual representation is valued physically.
    value=qs+o[0]+((reg+stream0+o[1]).sqrt()+dry/8+dev+rim+unres)**2
    # Reproducible intermediate bounds for checking the reference inequality.
    gl,gu=map(F,meta["G"])
    print("G_reference_mm^4",dec(8*gl,12),dec(8*gu,12,True))
    for label,v in (("trial_gradient",qs),("trial_outlet",o[0]),("dual_outlet",o[1]),
                    ("regular_current",reg),("stream_increment",stream0),("dry_divergence",dry),
                    ("velocity_error",dev),("rim_error",rim),("projection_error",unres)):
        print(label,"upper",dec(F(v.endpoints()[1]),12,True))
    # Round up the temperature of the half-pitch, whose applied heat equals 2 W.
    U=dec(F(value.endpoints()[1])/2,10,True)
    print("U8 upper (K)",U,"velocity allowance",meta["uniform_error"],flush=True)
    return F(U)

# Duct spectral contractions

def odd(n):return np.arange(1,2*n,2,dtype=np.int64)
def high(x,y):return B(np.maximum(val(x).u,val(y).u))
def unite(x,y):return B(np.minimum(x.l,y.l),np.maximum(x.u,y.u))
def ceiling(x):
    assert np.isfinite(x.u).all() and np.all(x.u>=x.l)
    return B(x.u)
def norm2(x,axis=-1):return (x**2).sum(axis)
def mass(v,m):
    return norm2(v)+2*v[...,0]*(v[...,1:]*m).sum(-1)
def quadratic(p,H):
    # Here p holds examples or examples by timestep.
    return (p*(p@H)).sum(-1)
@lru_cache(maxsize=24)
def coefficient(n,m,N):
    assert max(n,m)<=N<=256
    i=odd(n)[:,None,None];j=odd(m)[None,:,None];s=odd(N)
    # Product of three L2-normalized odd sines.
    den=(s*s-(i+j)**2)*(s*s-(i-j)**2)
    num=-8*i*j*s
    assert np.max(abs(den))<2**53 and np.min(abs(den))>=1
    return (B(2).sqrt()*B(num)/pi/den).reshape(n*m,N)
def product_mass(U,n,r):
    # e_i e_k = cos(pi(i-k)x)-cos(pi(i+k)x).
    # In a signed odd Fourier lattice the normalized double sine coefficient
    # maps to complex exponential coefficients -sign(i*j)*u/2.
    H=cat([-U[::-1],U],0)
    H=cat([H[:,::-1],-H],1)/2
    m=H.shape[0]
    def shifts(G,N):
        # row j is F_{k-j,l} for j<N, zero outside the original lattice.
        z=B.zeros((N,m,m))
        z[0]=G
        for j in range(1,N):z[j,j:]=G[:-j]
        return z
    A=shifts(H,2*n).reshape(2*n,-1)
    C=shifts(H.T,2*r).perm(0,2,1).reshape(2*r,-1)
    corr=A@C.T
    i,j=np.indices((n,r)).reshape(2,-1)
    s=np.abs(i[:,None]-i);u=i[:,None]+i+1
    t=np.abs(j[:,None]-j);v=j[:,None]+j+1
    return (corr[s,t]+corr[u,v])-(corr[s,v]+corr[u,t])
def shape(t):
    n,r,N,m,l=(14,9,144,29,19)
    assert isinstance(t,F) and 1<=t<=44
    i=odd(N)
    Y=pi**2*(B(i[:,None]**2)/t+B(i**2)*t)
    L=8/(pi**2*B(i[:,None]*i))
    U=L/Y
    g=(U*L).sum()
    R=coefficient(n,m,N)@U@coefficient(r,l,N).T
    # Spatial input indices i,j then output u,v.
    R=R.reshape(n,m,r,l).perm(0,2,1,3)
    b=cat([g.reshape(1),U[:n,:r].reshape(-1)])
    K=Y[:n,:r].reshape(-1)
    mu=L[:n,:r].reshape(-1)
    M=cat([b[None,:],cat([b[1:,None],R[:,:,:n,:r].reshape(n*r,n*r)],1)])
    Gtail=64/(pi**6)*F(2,3*(2*N)**3)*(t+1/t)
    tail=8/(pi**4)*val((t**2+t**-2)*F(2,5*(2*N)**5)).sqrt()
    f=SimpleNamespace(g=g,b=b,K=K,mu=mu,M=M,Gtail=Gtail,tail=tail,t=t)
    Q=cat([U[:m,:l].reshape(1,-1),R.reshape(n*r,m*l)])
    Z=Q/Y[:m,:l].reshape(-1)
    f.D=Z@Q.T
    f.T=product_mass(U,n,r)-Q[1:]@Q[1:].T
    f.omit=(norm2(U[:m,l:].reshape(-1))+norm2(U[m:].reshape(-1))).sqrt()
    f.minfreq=pi**2*min((2*m+1)**2/t+t,1/t+(2*l+1)**2*t)
    f.Flux=(Z.reshape(1+n*r,m,l)*(B(2).sqrt()*pi*t*odd(l))).sum(2)
    f.Flow=(Z.reshape(1+n*r,m,l)*(B(2).sqrt()*pi/t*odd(m)[:,None])).sum(1)
    assert np.max(f.M.l-f.M.u.T)<=0
    return f
def interp(left,right):
    a=left.t;b=right.t
    assert 1<=a<b<=44 and b/a<F(11,10)
    r=(b/a-1)**2/8
    # Bounds from minimum eigenvalue and positivity (g).
    k=pi**2*(a+1/b)
    e=ceiling(high(left.tail,right.tail)+r/k)
    return SimpleNamespace(a=a,b=b,r=r,k=k,e=e,h=val(r/(12*a)),span=B(val(a).l,val(b).u))

# Continuous design boxes

AT=F('8.64')
D0=F('.31572805')
D1=F('.315729')
factor=flow/D0
R=F('.225')
sigma=3*R/2
l=(24-sigma)/1000
el=F(1,26)
S=10**6
PRICE=10**11
def constants():
    # guard inequalities via alternating series and Machin pi
    lo=F('3.14159265358979');hi=F('3.14159265358980')
    z=hi/3
    assert 1-z**2/6>F(4,5)
    assert sum(z**(2*i)/math.factorial(2*i) for i in range(6))+2*z**12/math.factorial(12)<F(5,3)
    assert 2*F(2,5)*F(9,25)/hi>el*F(20,3)/lo
    log=sum(F((-1)**(j+1),j*2**j) for j in range(1,20))
    assert solid*hi*el/4+water*(1/(el*lo)+2*log/lo-lo/6*(F(1,2)-el*(R/sigma)**2/(2*el+2))+hi*el/2)<F('10.12')
    assert 2*hi*solid*el**2*R/(1000*(2*el+1))<F('.00034')
    assert R<F('.3') and 2*R==F('.45')
def floor_probe(n):
    # Optimize the no-liquid trial consisting of the tapered floor with an added height q.
    H=F('.35')
    W=F(32000,24**2*167)
    d=sigma-R
    c1=1-(R+d/2)/24;c2=1-(R+2*d/3)/24;c3=1/(24*d)
    mu=c1/(c2+c3*H*H/3)
    basic=mu*H*c1
    q=F('.4')
    a=c1-c3*mu*H*H/2
    b=c2+c3*q*(H+q/3)
    s=F('.425')
    assert c2*q*(H+q/3)<=s*s*b and F('1.55')-H-q==F('.8')
    lower=basic+q*a*a/b*max(F(0),1-(AT/F('.8')+2*n*s)/24)
    return W*basic,W*lower
def partitions(T,B0,side):
    a=F(T,S);b=F(B0,S)
    if side:a,b=1/b,1/a
    a0=max(F('.231'),F('.42')**2*a,F('.55')**2/b)
    a1=min(F('7.716'),F('1.2')**2*b)
    x=math.floor(a0*S);h=math.ceil(a1*S)
    z=[x]
    while z[-1]<h:z.append(min(h,z[-1]*1032//1000))
    if x==h:z.append(x)
    return np.array(z[:-1],dtype=np.int64),np.array(z[1:],dtype=np.int64)
def axial(plan):
    assert set(plan)=={'y','w'}
    u,w=plan['y'],plan['w']
    assert all(type(v) is int and abs(v)<2**40 for v in u+w)
    assert len(u)==len(w) and 2<len(u)<1000 and w[0]>0
    assert u[0]==0 and u[-1]==2**32 and all(a<b for a,b in zip(u,u[1:]))
    y=[F(j,2**32) for j in u];v=[F(j,2**30) for j in w]
    A=F(0);C=F(0)
    for i in range(1,len(u)):
        e=y[i]-y[i-1]
        A+=(v[i]+v[i-1])*e/2
        C+=(v[i]-v[i-1])**2/e
    M=(sigma*v[0]+l*1000*A)/24
    assert M>0
    return SimpleNamespace(y=B(np.array(u)/2**32),h=B(np.diff(u)/2**32),w=np.array(w)/2**30,
                           mean=M,plate=C*F('35.76')*solid/(l*10**6))
def upint(v):
    assert np.min(v.u)>0 and v.maxabs()<10**6
    return np.ceil(up(v.u*PRICE)).astype(np.int64)
def lowint(v):
    assert np.min(v.l)>0 and v.maxabs()<10**6
    return np.floor(dn(v.l*PRICE)).astype(np.int64)
def gcost(A,D,y):
    # Normalized integral lower and upper. Independent endpoint interpolation.
    v=A**2
    return lowint(v*(D.g-y.h)),upint(v*(D.g+D.Gtail+y.h))
@lru_cache(maxsize=3)
def sines(n,k):
    return B(2).sqrt()*sinpi(odd(n)[:,None]*np.arange(n*k+1),2*n*k)
def gridbound(p,step):
    a,b=14,9
    c=p[:,1:].reshape(-1,a,b)
    # product of the two matrices over the spatial indices.
    U=sines(a,step).T@c@sines(b,step)
    v=U+p[:,0,None,None]
    g=pi**2/16*(B(odd(a)[:,None]**2)/(a*step)**2+B(odd(b)**2)/(b*step)**2)
    d=(g*c.abs()).sum(2).sum(1)
    return B(np.min(v.l,axis=(1,2)),np.max(v.u,axis=(1,2)))+B(-d.u,d.u)
def exact_time(M,h):
    # Normalized mass of a continuous affine field by the identity m²+delta²/12.
    return (((M[...,:-1]+M[...,1:])**2/4+M.diff(-1)**2/12)*h).sum(-1)
def inputs(D,E,Y,lo,hi,i,side):
    y=interp(D,E)
    count=len(lo)
    r,p=comparisons(count)
    assert p.dtype==r.dtype==np.int64 and p.shape==(count,len(Y.w),126)
    assert r.shape==(count,) and 0<np.min(r) and np.max(r)<2**18
    assert -2**45<np.min(p) and np.max(p)<2**45
    share=B(r/2**18)
    C=B(np.concatenate([np.broadcast_to(Y.w,(count,len(Y.w)))[:,:,None],p/2**36],2))
    t=1/y.span if side else y.span
    A=B(lo)/S;Z=B(hi)/S
    ar=unite(A,Z)
    w=(ar*t).sqrt()
    d=(ar/t).sqrt()
    assert np.min(d.l)>0 and np.max(d.u)<1.55
    h0=(d*R+F('.3')*w)/2+R*F('.3')
    h1=(d*R+(F('1.55')-d)*w)/2+R*(F('1.55')-d)
    assert min(np.min(h0.l),np.min(h1.l))>0
    V=gridbound(C[:,0],12)
    W=gridbound(C[:,-1],5)
    assert np.min(V.l)>=0,(i,side,np.min(V.l))
    # Bound exact equality lift made in the outlet, its drift, moment and gradient effects.
    b=8/(pi**4*(y.span+1/y.span))
    z=C[:,0]-C[:,-1]
    dx=high((z*D.b).sum(1).abs(),(z*E.b).sum(1).abs())
    delta=ceiling((dx+y.e*mass(z,D.mu).sqrt())/b)
    P0=ceiling(mass(C[:,0],D.mu))
    P1=ceiling(mass(C[:,-1],D.mu).sqrt())
    excess=B(np.maximum(0,(V.abs()**2-B(Y.w[0])**2).u))*water*pi*el/2000
    Bx=C.diff(1)/Y.h.sqrt()[None,:,None]
    nrm=ceiling(mass(Bx,D.mu).sum(-1).sqrt())
    m_sup=norm2(Bx[:,:,0].abs()+2*Bx[:,:,1:].abs().sum(2)).sqrt()
    eq=ceiling(y.e*m_sup+delta/(8*y.a))
    em=ceiling(y.e*nrm+delta*ceiling(b))
    dv=C-C[:,0:1]
    # Integrate the norm squared exactly with endpoint and midpoint values.
    v=mass(dv,D.mu)
    mid=mass((dv[:,:-1]+dv[:,1:])/2,D.mu)
    vr=((v[:,1:]+v[:,:-1]+4*mid)*Y.h/6).sum(-1).sqrt()
    er=ceiling(y.e*vr+delta*ceiling(b)/rt3)
    # Spatial gradient of the balanced trial. First sine-sine mode only changes by a linear lift.
    p2=exact_time(C[:,:,1:].move(1,2),Y.h)
    z0=C[:,:,1]
    adj=((z0[:,:-1]*(2*Y.y[:-1]+Y.y[1:])+z0[:,1:]*(Y.y[:-1]+2*Y.y[1:]))*Y.h/3).sum(1)
    p2[:,0]=p2[:,0]+delta*adj.abs()+delta**2/3
    gradient=ceiling(water*(l*p2+sigma/1000*C[:,0,1:]**2))
    return SimpleNamespace(C=C,p0=P0,p1=P1,nrm=nrm,ax=(nrm+delta)**2,
               V=V.abs(),W=W.abs(),share=share,d=d,w=w,Y=Y,y=y,t=t,A=A,Z=Z,
               grad=gradient,extra=excess,delta=delta,dv=dv,bx=Bx,eq=eq,em=em,er=er,side=side)
def sidework(v,a,j,g,H,m,errh,errm):
    # v is full side length, a the available depth. Coordinates normalized to [0,1/2].
    k=odd(H.shape[-1]);f=pi*k
    J=H*B(2).sqrt()/f
    # F = W + m*(j-g*(1/2-X)); use W's two moments on the half.
    k0=(J*(np.where((k-1)%4==0,1,-1)/f)).sum(2)
    k1=(J/(f**2)).sum(2)
    k2=J.sum(2)
    xx=norm2(m)
    U=norm2(J).sum(-1)/4
    T=(k0*m).sum(-1)
    V=(k1*m).sum(-1)
    # Squared norms are convex in g: take the larger endpoint cost.
    results=[];edge=[]
    for y in (B(g.l),B(g.u)):
        value=U+2*j*T-2*y*V+xx*(j**2/2-j*y/4+y**2/24)
        results.append(value)
        edge.append(norm2(k2+(j-y/2)[:,None]*m))
    tone=high(*results).sqrt()+errh/4+errm*(j.abs()/B(2).sqrt()+g.abs()/B(24).sqrt())
    corner=high(*edge).sqrt()+errh/2+errm*(j.abs()+g.abs()/2)
    direct=norm2(H).sum(1).sqrt()+errh
    return a/(6*v)*direct**2+v/a*tone**2,corner**2
def section_values(u,D):
    y=u.y;d=u.d;w=u.w;C=u.C
    temporal=u.bx
    tail=ceiling(quadratic(temporal[:,:,1:],D.T).sum(1).sqrt()+D.omit*norm2(temporal[:,:,0]).sqrt())
    wet=quadratic(temporal,D.D).sum(1)+tail**2/D.minfreq
    # At each endpoint add a full Dirichlet current for the SAME source defect.
    # Interpolate the corrected currents. Weighted Cauchy applies to the whole cost.
    wet=ceiling(val(1+y.b/y.a*y.r)*(wet.sqrt()+u.eq/y.k.sqrt())**2/(water*l))
    # m is the exact moment derivative of the truncated profile, including all its product modes.
    m=(temporal*D.b).sum(-1)
    H=temporal@D.Flux;V=temporal@D.Flow
    if u.side:H,V=V,H
    eh=ceiling((tail+u.eq)/2)
    b=val(R)
    dry=B(0)
    for z,r in ((val('.3'),u.share),(F('1.55')-d,1-u.share)):
        A=(d*b+w*z)/2+b*z
        j0=B(np.zeros(len(d.l)))
        a1,c1=sidework(w,z,j0,r/(2*A)*z*w,H,m,eh,u.em)
        a2,c2=sidework(d,b,(r-F(1,2))/2,r/(2*A)*b*d,V,m,eh,u.em)
        dry+=2*(a1+a2+c1*b/(3*z)+c2*z/(3*b))/(solid*l)
    r0=ceiling((exact_time((u.dv*D.b).sum(2),u.Y.h).sqrt()+u.er)**2*l*S/solid)
    end=quadratic(C[:,0],D.M)+quadratic(C[:,-1],D.M)
    end+=y.e*(u.V*u.p0.sqrt()+u.W*u.p1)
    end+=2*u.delta*((C[:,-1]*D.M[:,1]).sum(1).abs()+2*y.e*u.p1)+u.delta**2/(8*y.a)
    z=(u.grad*D.K).sum(1)
    return SimpleNamespace(z=z,Y=end,Z=wet+dry,r=r0)
def rows(u,f,D,A,Aint):
    k=u.t.sqrt()
    s=A.sqrt()
    h0=R*F('.3')+s*B((R/k+F('.3')*k).l)/2
    h1=R*F('1.55')-A/2+s*B((F('1.55')*k-R/k).l)/2
    assert np.min(h0.l)>0 and np.min(h1.l)>0 and (F('1.55')*k-R/k).l>0
    az=f.r*(u.share**2/h0+(1-u.share)**2/h1)/2
    t=val(D.t).sqrt()
    m=((u.A+u.Z)/2).sqrt()
    per=(A+m**2)*(t+1/t)/m
    r0=B(u.Y.w[0])**2
    rim=(r0*F('.01012')+u.extra)*per+r0*F('.00034')
    K=f.z+rim+water*A*(u.ax/(S*l)+u.p0/(1000*sigma))
    C=factor*A**2
    low,high0=gcost(A,D,u.y)
    return np.column_stack([Aint,low,high0,upint(K),upint(f.Y*C),upint((f.Z+az)*C**2)])
def block(plan,i,D,E,Y):
    ints=plan['cuts']
    out=[]
    for side in (0,1):
        a,b=partitions(ints[i],ints[i+1],side)
        if not len(a):continue
        u=inputs(D,E,Y,a,b,i,side)
        z=[]
        for f in (D,E):
            e=section_values(u,f)
            for x,int0 in ((u.A,a),(u.Z,b)):z.append(rows(u,e,f,x,int0))
        out.append(np.stack(z,1))
    return np.concatenate(out)

# Global area and pressure estimates

def usage(boxes):
    # All checks in Python arbitrary-precision integers or fractions.
    # G/A and G/A^2 hold throughout the boxes by interpolation in log-aspect and monotonicity in A.
    m=F('.00782');M=F('.03515')
    lows=[];highs=[]
    assert D1/(m*AT)<F('4.7')
    for b in boxes:
        for x,g,h,j,k,l2 in b:
            assert 0<g<=h and min(j,k,l2)>0
            assert g*S*10**5>=782*PRICE*x
            assert h*S*S*10**5<=3515*PRICE*x*x
        z=min(row[0] for row in b)
        y=max(row[0] for row in b)
        assert 231000<=z<=y<=7716000
        g=min(row[1] for row in b)
        h=max(row[2] for row in b)
        lows.append(F(g,PRICE)+m*(AT-F(y,S)))
        highs.append(F(h,PRICE)+M*((AT-F(z,S)-F('.693'))**2+3*F('.231')**2))
    # p in thousandths. At equality the box is always retained.
    return [(math.floor(D0*1000/q),math.ceil(D1*1000/r)) for q,r in zip(highs,lows)]
def bound(data,allow,old,p,d,c,t):
    assert 0<=old<p and d>=0 and c>=0 and all(type(v) is int for v in (old,p,d,c))
    factor0=10**8
    tight=None;count=0
    assert PRICE%(10**6)==0
    for i,box in enumerate(data):
        if allow[i][0]>p or allow[i][1]<old:continue
        count+=1
        for j,(A,gl,g,b0,b1,b2) in enumerate(box):
            z=(b0*factor0+b1*p*10**5+b2*p*p*100+g*c-A*d*(PRICE//S))
            if tight is None or z>tight:tight=z;witness=(i,j)
    assert count>0
    b=F(tight,PRICE*factor0)
    base=t.plate+AT*F(d,factor0)-F(c,factor0)*D0*F(1000,p)
    alln=[]
    for n in range(5,15):
        cost=base+n*b
        assert cost>0
        lower=32*t.mean**2/cost
        simple,extra=floor_probe(n)
        alln.append((lower+extra,n,lower+simple,cost))
    v,n,w,cost=min(alln)
    return dict(bound=v,basic=min(u[2] for u in alln),n=n,cost=cost,offset=b,tight=witness,count=count)


def main():
    global stream_in
    with FILE.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==PIN, "wrong or damaged witness file"
    tables=[]
    constants()
    assert len(CUTS)==192 and CUTS[0]==S and CUTS[-1]==44*S
    assert all(x<y and 10*y<11*x for x,y in zip(CUTS,CUTS[1:]))
    t=axial(dict(y=KNOTS,w=WALL))
    plan=dict(cuts=CUTS)
    with lzma.open(FILE,"rb") as stream_in:
        U=verify(1500)
        assert 0<U<=F("15.58914")
        left=shape(F(CUTS[0],S))
        for i,k in enumerate(CUTS[1:]):
            right=shape(F(k,S))
            tables.append(block(plan,i,left,right,t))
            left=right
            if (i+1)%25==0:print("aspect segments checked",i+1,file=sys.stderr,flush=True)
        assert stream_in.read(1)==b""
    data=np.concatenate(tables).tolist()
    assert len(data)==10655
    # Optional independent cross-check. This digest commits to the regenerated corner rows.
    table_hash=hashlib.sha256()
    for box in data:
        for row in box:
            table_hash.update((",".join(map(str,row))+"\n").encode("ascii"))
    print("regenerated_corners_sha256",table_hash.hexdigest())
    limits=usage(data)
    last=0
    lower={}
    basic={}
    best=plain=None
    for p,d,c in PRICES:
        x=bound(data,limits,last,p,d,c,t)
        best=x["bound"] if best is None else min(best,x["bound"])
        plain=x["basic"] if plain is None else min(plain,x["basic"])
        lower[p]=best
        basic[p]=plain
        last=p
    assert last>=4700 and sorted(lower)==[p for p,_,_ in PRICES]
    # The cap-wise entries are simultaneous outer bounds, not evaluated designs.
    print("continuous boxes",len(data))
    print("power_cap uniform_lower_K worst_mean_ratio_lower")
    for p,v in lower.items():
        print(dec(F(p,1000),3),dec(v),dec(v/U))
    assert basic[800]>U and basic[1000]>F(4,5)*U
    print("taper_only_lower_K",dec(basic[800]),dec(basic[1000]))
    assert lower[800]>=F("15.67237") and lower[1000]>=F("13.53229")
    for p,factor0 in ((800,F(1)),(1000,F(4,5))):
        assert lower[p]>factor0*U
        print("strict exclusion at",dec(F(p,1000),3),"separation_K",dec(lower[p]-factor0*U))
    # Optional scalar summary of the disjunction. The reference gives the upper.
    assert len(PRICES)==56 and lower[805]>=F("15.61904") and lower[1025]>=F("13.29595")
    h=F(1001,1000)
    assert F(4,5)*h<=F(805,1000) and lower[805]>h*U
    assert h<=F(1025,1000) and lower[1025]>F(4,5)*h*U
    print("decision_factor_interval",str(h),str(F(5,4)))
    print("PASS - both target sets excluded")

if __name__=='__main__':
    main()
