"""Direct check of the low-frequency exterior transfer via the real Dirichlet solution.
Integrate dY/dx = P, dP/dx = (V-kappa^2)Y in areal r, with x = r_*.
R_tube = 1. No fitting to interior matter data or radiation measurements.
"""
from math import sqrt
from scipy.integrate import solve_ivp

M = .03


def scaled_energy(ell, freq, outer, tol):
    L = ell*(ell+1)
    u = L-2
    def ode(r, value):
        y,p = value
        w = M/r
        f = 1-2*w
        V = f*(u*u*(L+6*w)+36*w*w*(u+2*w))/(r*(u+6*w))**2
        return [p/f, (V-freq**2)*y/f]
    sol = solve_ivp(ode, (1., outer/freq), [0.,1.], method="DOP853",
                    rtol=tol, atol=tol*.01)
    if not sol.success:
        raise RuntimeError(sol.message)
    y,p = sol.y[:,-1]
    return freq**ell * sqrt((freq*y)**2+p*p)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print("Exterior scaled amplitudes at kappa*r = 400 and 600.")
    for ell in (2,4):
        rows = []
        for power in (4,6,8,10):
            freq=2.**(-power)
            a=scaled_energy(ell,freq,400.,3.e-10)
            b=scaled_energy(ell,freq,600.,3.e-12)
            print("%d    1/%d    %.9f    %.9f"%(ell,2**power,a,b))
            rows.append(b)
            assert abs(a/b-1) < .0002
        assert abs(rows[-1]/rows[-2]-1) < .002
    print("Two exterior harmonics checked. Finite-radius diagnostics only.")

