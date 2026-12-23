"""Interval test of the signed condition via the spectral equations.

Requires Python 3.10+, a C++17 compiler and the adjacent gaps.py and sweep.cpp.
The table entries are validated by outward interval enclosures. Keep assertions on.
"""
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
import sys
from gaps import S, I, Q, halfpi, il, it, root, trig, value, absolute, refine, bracket, ratio

PI=2*halfpi
A=il
B=root(Q(10,3))
Y=B-A
R2=root(Q(2))
ONE=I(S,S)
MAX_N=20_000_000_000
DEN=2**14
SCALE=2**40

def atan(r):
    # Use 32 terms of the alternating series for |r|<1/4.
    assert 4*absolute(r).h<S
    assert S<65*4**65
    u=r*r
    a=ONE/63
    for i in range(30,-1,-1):
        a=ONE/(2*i+1)-u*a
    return r*a+I(-1,1)

def correction(x):
    # x in radians, t=x/pi. f(t)=t+1/2+delta(t), delta periodic.
    s,c=trig(x)
    y=s*s
    j=(R2-1)*s*c*(1+(R2-1)*y).inv()
    return atan(j)*PI.inv(),y

def offset(n):
    # Return the centered residue, target numerator, and center frequency.
    x=n*PI*A
    delta,y=correction(x)
    h=(14+9*y)*((1+y)*PI*PI*B).inv()
    assert h.l>0 and h.h<S
    t=n*Y-ONE/2-delta
    t=t-(t.l+S//2)//S
    assert -S//2<=t.l<=t.h<S//2
    return t,h,x

def sweep(max_n):
    # < 8e-9 in residue scale: derivative bound |delta'|<=1,
    # |delta''| <=5 by the displayed derivative in the paper.
    err=Q(5,8*DEN**2)+Q(3,SCALE)+Q(1,DEN*2**20)+Q(3*MAX_N,2**64)
    assert err<Q(8,10**9)
    assert SCALE*err+1<8800
    step_a=isqrt(5*2**128//12)
    step_b=Y.l*2**64//S
    assert step_b*S<=Y.l*2**64<=Y.h*2**64<(step_b+1)*S
    data=[max_n,step_a,step_b%2**64]
    for i in range(DEN+1):
        c=correction(PI*i/DEN)[0]
        v=(SCALE*c.l+S//2)//S
        assert (v-1)*S<=SCALE*c.l<=SCALE*c.h<=(v+1)*S
        data.append(v)
    base=Path(__file__).resolve().parent
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'sweep'
        run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(base/'sweep.cpp'),'-o',str(exe)],check=True)
        reply=run([str(exe)],input='\n'.join(map(str,data)),text=True,capture_output=True,check=True)
    ns=list(map(int,reply.stdout.split()))
    assert ns==sorted(set(ns)) and ns[0]==1 and ns[-1]<=max_n
    return ns

