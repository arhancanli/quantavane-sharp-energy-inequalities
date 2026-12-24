# Theorem 10, Step 2: the operators 1 + i B_j = G_j (1 + i B_*) G_j + 2 H_j P_- H_j for the field J of Theorem 2(a) with w^2 = omega^n, tau = 1.
# Floating point, a test and not a proof. The time axis is replaced by a circle of length T with N points, and the vacuum spectrum omega^n is
# switched off smoothly between OM and 2 OM, below the largest frequency of the grid (without this the two ends of the frequency range touch).
#   (1) c(B_*; f) = X_n/4 for the minimiser B_*; X_n is the number of Theorem 2, computed in constants.py by another method.
#   (2) 1 + i B_j has the real part 1, B_j is antisymmetric, 1 + i B_j >= 0.
#   (3) c(B_j; f) decreases to c(B_*; f) for growing j.
#   (4) For fixed j, c(B_j; f theta_R^2) tends to c(B_j; f) for growing R, theta_R(t) = theta(t/R): from cut off averages to the full average.
# Controls: (5) B = 0 gives a value that is far too large; (6) without the term 2 H_j P_- H_j the real part is not 1;
#           (7) with positive instead of negative frequencies in P_- the values are far too large.
import numpy as np, sys
X={2:0.0807142,3:0.0597620}; ok=True
N,T,OM=600,50.0,17.0; dt=T/N; t=(np.arange(N)-N/2)*dt; om=2*np.pi*np.fft.fftfreq(N,dt); I=np.eye(N)
U=np.exp(1j*np.outer(om,t))/np.sqrt(N); mult=lambda s:(U.conj().T*s)@U      # Fourier multiplier; the vacuum has omega > 0
def step(x):                                                                # smooth, 1 for |x| <= 1 and 0 for |x| >= 2
    x=np.clip(np.abs(x),1,2)-1; a=np.where(x<1,np.exp(-1/np.maximum(1-x,1e-9)),0); b=np.where(x>0,np.exp(-1/np.maximum(x,1e-9)),0); return a/(a+b)
def need(name,cond):
    global ok; ok&=bool(cond); print('   %s %s'%('ok    ' if cond else 'FAILED',name))
a=2*np.pi/T; f=np.sinh(a)/(np.cosh(a)-np.cos(a*t))/T                        # the Lorentzian summed over the translations by T; Fourier coefficients e^(-|omega|)
tr=lambda P,K: np.sum(P*K.T).real; Rs=(1.5,3,6,12); js=(1,2,4,8)
neg=np.where(om<0,1.,0.); neg[0]=neg[N//2]=.5; pos=1-neg
for n in (2,3):
    W0=mult(np.where(om>0,2*np.pi*np.abs(om)**n,0.)*step(om/OM)); cut=lambda q: q[:,None]*W0*q[None,:]
    P=cut(np.sqrt(f)); e,V=np.linalg.eigh(1j*P.imag); iB=(V*(-np.sign(np.where(abs(e)<1e-12*abs(e).max(),0,e))))@V.conj().T
    c=tr(P,I+iB); print('n = %d: c(B_*; f) = %.6f, X_n/4 = %.6f'%(n,c,X[n]/4)); need('(1) agreement to one per cent',abs(c-X[n]/4)<.01*X[n]/4)
    need('(5) control: B = 0 gives %.1f'%tr(P,I+0j),tr(P,I+0j)>10*c)
    Ps=[cut(np.sqrt(f)*step(t/R)) for R in Rs]; full=[]; wrong=[]; good=True; last=[]
    for j in js:
        g=step(om/j); G=mult(g); A=G@(I+iB)@G; K=A+2*mult((1-g*g)*neg); full.append(tr(P,K)); v=[tr(p,K) for p in Ps]; d=[abs(x-full[-1]) for x in v]
        print('   j = %d: c(B_j; f) = %.6f;  with theta_R, R = 1.5, 3, 6, 12: %.6f %.6f %.6f %.6f'%(j,full[-1],*v))
        good&=abs(K.real-I).max()<1e-9 and abs(K.imag+K.imag.T).max()<1e-9 and (j>1 or np.linalg.eigvalsh(K)[0]>-1e-9)
        last.append(d[3]/full[-1]); good4=d[3]<d[2]<d[1]; ok&=good4; wrong.append(tr(P,A+2*mult((1-g*g)*pos))); gap=abs(A.real-I).max()
    need('(2) real part 1, antisymmetric, not negative',good); need('(4) relative difference for R = 12: '+' '.join('%.1e'%x for x in last),max(last)<.02)
    need('(3) c(B_j; f) - c(B_*; f): '+' '.join('%.1e'%(x-c) for x in full),all(x>y for x,y in zip(full,full[1:])) and full[-1]>c-1e-9 and full[-1]-c<.02*c)
    need('(6) control: without the second term the real part differs from 1 by %.2f'%gap,gap>.1)
    need('(7) control: positive frequencies give %.1f %.1f %.1f %.1f'%tuple(wrong),min(wrong)>10*c)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT CHECKS FAILED'); sys.exit(0 if ok else 1)
