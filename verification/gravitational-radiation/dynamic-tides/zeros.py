"""Prove the two cancellations below omega R=3 by rational bounds.
Use with ttmatter.py, Python 3.12, assertions enabled.
"""
from ttmatter import F, s, cramer, conv, HJL, bernstein, count, interval, majorant

def numerator(n=125):
    """Taylor polynomial for det(traction matrix)*F(P). All signs exact."""
    h,j,l=HJL(n+2)
    det,_,_,surface=cramer(n+2)
    assert det[0]==F(59,140)
    ang=[(a+8*b+8*c)/5 for a,b,c in zip(conv(h,h),conv(j,j),conv(l,l))]
    contact=[-12*s*v/(2*j+3) for j,v in enumerate(ang)]
    potential=[F(0)]+[12*v/((2*j+2)*(2*j+3)*(2*j+5)) for j,v in enumerate(ang[:-1])]
    poly=conv(det,[a+b for a,b in zip(contact,potential)])
    poly=[a-16*s*b/5 for a,b in zip(poly,surface)]
    assert poly[:2]==[0,0] and poly[2]/det[0]==F(309,826)
    # Cauchy bound on the |P|=36 circle. The majorant in ttmatter
    # gives |H|,|J|,|L| < 10^7, same uniformly inside the radial integrals.
    majorant(n)
    d0=2*6*96*10**14
    ang_bound=4*10**14
    sup=10**37
    assert ((4*36+12*s)*d0*ang_bound+16*s*10**32/5)/36**2 < sup
    err=F(sup*(3*n+10),4**(n+1))
    return [(-1)**i*t for i,t in enumerate(poly[2:])],err

if __name__=='__main__':
    poly,err=numerator()
    bp,den=bernstein(poly)
    assert count(bp,den,err)==2
    radius=F(1,10**17)
    for w in ('1.717263497645896127','2.996987928488476679'):
        u=F(w)
        a,b=(u-radius)**2,(u+radius)**2
        la,ha=interval(poly,a,a,err)
        lb,hb=interval(poly,b,b,err)
        assert ha<0<lb or hb<0<la
        print("Response zero in omega R =",w,"+/- 1e-17")
    print("Both zeros simple. The pole enclosures in ttmatter are disjoint.")
