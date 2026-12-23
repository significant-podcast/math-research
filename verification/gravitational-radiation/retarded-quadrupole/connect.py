"""Local analytic connection in dimensionless radius rho=z*r.
Run with OPENBLAS_NUM_THREADS=1. Use positive frequency parameter z=1 in the
dimensionless ODE; dependence on the scale is supplied through eta=log(z*r0).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import logm,expm
from scipy.special import factorial2,spherical_in
import radial as rad

def initial(q,R=42.,order=21):
    # Multiply the radial equation by a common denominator. Substitute
    # exp(-r) r^(-k) sum_n f_n/r^n, equating the coefficient of r^(1-n).
    k=1+2*q
    eye=np.eye(7)
    A=np.zeros((order+14,7,7),complex)
    B=A.copy()
    C=A.copy()
    for j,d in enumerate(rad.den):
        C[j+2]=d*q**j*eye
    for i,j,a,b,c in rad.terms:
        if j<7: A[a-b+2,i,j]+=c*q**a
        else: B[a-b+2,i,j-7]+=c*q**a
    rhs=np.zeros((order+2,7,4),complex)
    f=rad.amp+0j
    F=np.zeros_like(f)
    dF=F.copy()
    for n in range(order+1):
        if n: f=-rhs[n+1]/(2*n)
        d=n+k
        U=C*d**2+np.roll(C,-1,axis=0)*(2*d-1)+np.roll(C,-2,axis=0)
        U+=-A+B*d+np.roll(B,-1,axis=0)
        assert np.max(abs(U[0]))<1.e-12 and np.max(abs(U[1]-eye*(2*n)))<1.e-12
        rhs[n+2:]+=U[2:order-n+2]@f
        F+=f/R**n
        dF-=n*f/R**n
    return np.vstack((F,dF-(R+k)*F))

def rhs(r,q,Y):
    return np.vstack((Y[7:],rad.lower(q/r,r)@Y))

def outgoing(q,a,tol):
    # Integrate a scaled solution to avoid large exponentials.
    R=42.
    def ode(r,y):
        Y=y.reshape(14,4)
        return ((rhs(r,q,Y)+(r+1+2*q)*Y)/r).ravel()
    sol=solve_ivp(ode,(R,a),initial(q,R).ravel(),rtol=tol,atol=tol*.1,method='DOP853')
    assert sol.success
    return sol.y[:,-1].reshape(14,4)*(np.exp(-a)*a**(-1-2*q))

def rows(r):
    result=np.zeros((4,14),complex)
    # Flat regular function j_l ~ r^l. Use W before removing logs.
    for i,j in enumerate([0,3,2,6]):
        l=rad.ells[j]
        c=factorial2(2*l+1)/(2*l+1)
        result[i,j]=c*r*r*spherical_in(l,r,derivative=True)
        result[i,j+7]=-c*r*spherical_in(l,r)
    return result

def monodromy(q,a,tol,N):
    def ode(t,y):
        return 1j*rhs(a*np.exp(1j*t),q,y.reshape(14,14)).ravel()
    ts=np.linspace(0,2*np.pi,N+1)
    sol=solve_ivp(ode,(0,ts[-1]),np.eye(14,dtype=complex).ravel(),
                  t_eval=ts,rtol=tol,atol=tol*.1,method='DOP853')
    assert sol.success
    Y=sol.y.T.reshape(-1,14,14)
    L=logm(Y[-1])/(2j*np.pi)
    C=sum(rows(a*np.exp(1j*t))@Y[j]@expm(-L*(np.log(a)+1j*t))
          for j,t in enumerate(ts[:-1]))/N
    return C,L

def transfer(q,etas=(0.,),a=1.4,tol=3e-13,N=48):
    C,L=monodromy(q,a,tol,N)
    O=outgoing(q,a,tol)
    return np.array([rad.news@rad.amp@np.linalg.solve(C@expm(L*eta)@O,[-6.,0.,0.,0.])
                   for eta in etas])

def logseries(radius=.055,count=20,a=1.4,tol=3e-13,etas=(0.,1.,2.),N=48,order=5):
    # Real etas give conjugate symmetry around real masses.
    assert count%2==0 and np.all(np.isreal(etas))
    q=radius*np.exp(2j*np.pi*np.arange(count//2+1)/count)
    values=np.array([transfer(v,etas,a,tol,N) for v in q])
    values=np.vstack((values,values[-2:0:-1].conj()))
    assert (values.real>0).all()
    return (np.fft.fft(np.log(values),axis=0)[:order+1]/count/
            radius**np.arange(order+1)[:,None]).real
if __name__=='__main__':
    import sys
    np.set_printoptions(precision=11,suppress=True)
    print('Transfer at q=0:',transfer(0.),flush=True)
    coef=logseries(*map(float,sys.argv[1:2]))
    print(coef)
    print('Successive differences in eta:')
    print(np.diff(coef))
