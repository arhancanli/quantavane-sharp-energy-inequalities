# Theorem 12 for the electromagnetic field. For a vector v with C(E_0) v = 0, E_0 > 0, the two-form u(x) = c_x(E_0) v vanishes on the worldline,
# but not on the whole wedge W (or Minkowski space): this is what excludes an invariant Hadamard state with the density rho_*.
# Floating point; a test, not a proof. For four motions the program computes C(E) from equation (8) of the paper, its first zero E_0 and v, and
# u(x) from equation (6) as the sum of the residues of e^(-i E_0 s) (y/F^2 - 2 z^(i_z y)/F^3) at the two zeros s_-, s_+ of F(s) = (x - gamma(s))^2. It tests
#   (1) that near gamma(0) the residues give C(E) w up to one constant, for random w and an E that is not special: the two equations agree;
#   (2) that u = 0 on gamma for w = v;  (3) that u is not zero at points off gamma;
#   (4) for motions with a boost part, that (2r)^5 times the residue at s_- = 0 on the horizon is a polynomial of degree at most 8 in the transverse
#       coordinates, for the two components used in the proof.
# Controls: (5) equation (8) with the wrong sign of the block kappa tau (PZ+ZP)/3 fails test (1); (6) a polynomial of degree 6 is not enough in test (4).
import numpy as np, math, sys
ETA=np.diag([1.,-1,-1,-1]); PAIRS=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]; ok=True       # J = (E1,E2,E3,B1,B2,B3) = (F01,F02,F03,F23,F31,F12)
def need(name,cond):
    global ok; ok&=bool(cond); print('   %s %s'%('ok    ' if cond else 'FAILED',name))
def Cem(k,t,u,E,sign=1):
    R=np.array([[0,t,0],[-t,0,u],[0,-u,0]],float); Z=np.array([[0,0,-1],[0,0,0],[1,0,0]],float); P=E*np.eye(3)-1j*R
    A=2/3*(P@P@P+k*k*P); B=sign*k*t/3*(P@Z+Z@P); return np.block([[A,-B],[B,A]])/(2*np.pi)
def frames(K,s):                       # gamma(s) and the tetrad (rows) for complex s, by the Taylor series of the matrix exponential
    s=np.atleast_1d(np.asarray(s,complex)); A=np.zeros((5,5)); A[:4,:4]=K; A[4,0]=1; h=s/64
    M=np.broadcast_to(np.eye(5,dtype=complex),(len(s),5,5)).copy(); T=M.copy()
    for j in range(1,18): T=T@A*(h/j)[:,None,None]; M=M+T
    for _ in range(6): M=M@M
    return M[:,4,:4],M[:,:4,:4]
sq=lambda z: np.einsum('...i,ij,...j->...',z,ETA,z)
def residue(K,x,E,w,s0,m=64,rad=.04):  # contravariant components of the residue of e^(-iEs)(y/F^2 - 2 z^(i_z y)/F^3) at s0, a 4 x 4 antisymmetric matrix
    d=rad*np.exp(2j*np.pi*np.arange(m)/m); g,e=frames(K,s0+d); z=x-g; F=sq(z); y=np.zeros((m,4,4),complex)
    for c,(a,b) in zip(w,PAIRS): y+=c*(e[:,a,:,None]*e[:,b,None,:]-e[:,b,:,None]*e[:,a,None,:])
    iz=np.einsum('ni,ij,njk->nk',z,ETA,y); N=z[:,:,None]*iz[:,None,:]-iz[:,:,None]*z[:,None,:]
    f=np.exp(-1j*E*(s0+d))[:,None,None]*(y/F[:,None,None]**2-2*N/F[:,None,None]**3); return (f*d[:,None,None]).mean(0)
def zeros(K,x):                        # the real zeros of F, by sign changes and bisection
    S=np.linspace(-9,9,1801); f=lambda s: sq(x-frames(K,s)[0]).real; v=f(S); out=[]
    for i in np.nonzero(v[1:]*v[:-1]<0)[0]:
        a,b=S[i],S[i+1]; fa=v[i]
        for _ in range(50):
            c=(a+b)/2; fc=f(c)[0]
            if fa*fc>0: a,fa=c,fc
            else: b=c
        out.append((a+b)/2)
    return out
def u(K,x,E,w): z=zeros(K,x); assert len(z)==2; return sum(residue(K,x,E,w,s) for s in z)
def comp(M): L=ETA@M@ETA; return np.array([L[a,b] for a,b in PAIRS])   # components F_ab in the tetrad at s = 0 (which is the coordinate frame here)
def on_gamma(K,E,w):                   # u at gamma(0): one contour around the double zero s = 0
    return comp(residue(K,np.zeros(4),E,w,0.,rad=.4))
rng=np.random.default_rng(3)
for (k,t,q) in ((1,.5,.5),(1,.5,0),(1,2,0),(1,1,0)):
    K=np.array([[0,k,0,0],[k,0,t,0],[0,-t,0,q],[0,0,-q,0]],float); low=lambda E: np.linalg.eigvalsh(Cem(k,t,q,E))[0]
    G=np.linspace(1e-3,8,1601); L=[low(E) for E in G]; i=next(i for i in range(1600) if L[i]<0<L[i+1]); a,b=G[i],G[i+1]
    for _ in range(60): c=(a+b)/2; a,b=(c,b) if low(c)<0 else (a,c)
    E0=(a+b)/2; v=np.linalg.eigh(Cem(k,t,q,E0))[1][:,0]; print('kappa, tau, upsilon = %g %g %g: E_0 = %.6f'%(k,t,q,E0))
    Et=.37; W=rng.normal(size=(3,6))+1j*rng.normal(size=(3,6)); U=np.array([on_gamma(K,Et,w) for w in W]).ravel()
    def misfit(sign): V=np.array([Cem(k,t,q,Et,sign)@w for w in W]).ravel(); c=np.vdot(V,U)/np.vdot(V,V); return np.linalg.norm(U-c*V)/np.linalg.norm(U)
    need('(1) residues on gamma against C(E) w: relative difference %.1e'%misfit(1),misfit(1)<1e-9); need('(5) control, wrong sign: %.2f'%misfit(-1),misfit(-1)>1e-2)
    r0=np.linalg.norm(on_gamma(K,E0,v)); need('(2) u on gamma for the kernel vector: %.1e'%r0,r0<1e-9)
    big=[np.linalg.norm(u(K,np.array(x,float),E0,v)) for x in ((0,.2,.1,.3),(.1,.1,-.3,.2),(0,-.2,.1,-.3))]
    need('(3) |u| at three points off gamma: %.3f %.3f %.3f'%tuple(big),min(big)>1e-3)
    A=k*k-t*t-q*q; chi=math.sqrt((A+math.sqrt(A*A+4*(k*q)**2))/2)
    if chi<1e-9: continue
    # case (H) in the coordinates of the normal form: tetrad of the worldline at s = 0, transverse coordinates, points x = (a,a,x_perp) of the horizon with s_- = 0
    nu=k*q/chi; C0=math.sqrt((k*k+chi*chi-A)/(2*chi*chi-A)); V=math.sqrt(C0*C0-1); xi=C0/chi
    if q>0: R=V/nu; D=[np.array([C0*chi**j*(j%2==0),C0*chi**j*(j%2==1),V*nu**j*[0,-1,0,1][j%4],V*nu**j*[1,0,-1,0][j%4]]) for j in range(4)]; g0=np.array([0,xi,R,0.])
    else: D=[np.array([C0*chi**j*(j%2==0),C0*chi**j*(j%2==1),V*(j==0),0.]) for j in range(4)]; g0=np.array([0,xi,0,0.])
    e=[D[0],D[1]/k,(D[2]-k*k*D[0])/(k*t)]; e.append((D[3]-(k*k-t*t)*D[1])/(k*t*q) if q>0 else np.array([0,0,0,1.]))    # Frenet-Serret formulas
    T=np.array(e); need('(4) tetrad of the normal form is orthonormal: %.1e'%abs(T@ETA@T.T-ETA).max(),abs(T@ETA@T.T-ETA).max()<1e-9)
    pts=rng.uniform(-1.5,1.5,size=(120,2)); val=[]
    for p in pts:
        d=p-g0[2:]; a=(xi*xi+d@d)/(2*xi); z=np.r_[a,a-xi,d]; zt=ETA@(T@(ETA@z))            # components of x - gamma(0) in the tetrad at s = 0
        r=zt[0]; M=T.T@residue(K,zt,E0,v,0.,rad=.02*min(1,r))@T; val.append((2*r)**5*np.array([M[0,1],M[2,3]]))
    val=np.array(val)
    def fit(deg): B=np.array([[x**i*y**j for i in range(deg+1) for j in range(deg+1-i)] for x,y in pts/1.5]); s=np.linalg.lstsq(B,val,rcond=None)[0]; return np.linalg.norm(B@s-val)/np.linalg.norm(val)
    need('(4) polynomial of degree 8: relative misfit %.1e'%fit(8),fit(8)<1e-7); need('(6) control, degree 6 is not enough: %.1e'%fit(6),fit(6)>1e-4)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT CHECKS FAILED'); sys.exit(0 if ok else 1)
