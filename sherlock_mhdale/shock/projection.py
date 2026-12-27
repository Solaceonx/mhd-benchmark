"""Initial magnetic field on an element cut diagonally by rotated Brio–Wu."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, Legendre

def coefficients(mode):
    if mode=='projected':return -.75,1.25
    # Interpolate |s+t| at the four interior GLL nodes. Boundary
    # values are linear, so only two symmetric bubble modes remain.
    assert mode=='stock'
    q=1/np.sqrt(5)
    return (q-1)/(1-q*q)**2,(1/q-1)/(1-q*q)**2

def grad(s,t,mode):
    c,d=coefficients(mode)
    def derivative(x,y):
        return y+(1-y*y)*(-2*c*x+d*(1-3*x*x)*y)
    return np.stack(np.broadcast_arrays(derivative(s,t),derivative(t,s)),axis=-1)

def normal_error(mode,sub=8):
    x=(np.arange(sub)+.5)/sub
    a=grad(x[:,None],-x[None,:],mode)
    return abs((a[...,0]-a[...,1]).mean())/2

def audit(mode):
    # Split integration at t=-s so the integrands on both sides are polynomials.
    q,w=leggauss(12)
    s=q[:,None]
    val=0.
    residual=np.zeros((2,2))
    for sign in (-1,1):
        t=-s+sign*(1+sign*s)*(q[None,:]+1)/2
        wt=w[:,None]*w[None,:]*(1+sign*s)/2
        diff=grad(s,t,mode)-sign
        val+=np.sum(wt*np.sum(diff**2,axis=-1))/8
        for i in range(2):
            for j in range(2):
                def b(x,k):return (1-x*x)*x**k
                def g(x,k):return -2*x if k==0 else 1-3*x*x
                residual[i,j]+=np.sum(wt*(diff[...,0]*g(s,i)*b(t,j)+diff[...,1]*b(s,i)*g(t,j)))
    if mode=='projected':
        assert abs(residual).max()<1e-12
        for i in (-1,1):
            for j in (-1,1):
                mean=np.einsum('i,j,ijd->d',w,w,grad(i*(q[:,None]+1)/2,j*(q[None,:]+1)/2,mode))/4
                np.testing.assert_allclose(mean,(i+j)/2,atol=1e-13)
    else:
        a=np.r_[-1.,Legendre.basis(3).deriv().roots(),1.]
        c,d=coefficients(mode)
        x,y=np.meshgrid(a,a)
        np.testing.assert_allclose(1+x*y+(1-x*x)*(1-y*y)*(c+d*x*y),abs(x+y),atol=1e-13)
    return np.sqrt(val),normal_error(mode),normal_error(mode,16)

if __name__=='__main__':
    for name in ('stock','projected'):print(name,audit(name))
