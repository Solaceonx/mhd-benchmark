"""Compute GEM flux in B0 d_i using the standard rows and two cross-checks."""
import numpy as np
L=25.6

def measure(u):
    n=u.shape[0]
    assert n%4==0 and u.shape==(n,n,9) and np.isfinite(u[...,:8]).all()
    records=[]
    for j in (n//4,3*n//4):
        by=u[...,6]
        inner=.5*(by[:,j-1]+by[:,j])
        outer=.5*(by[:,j-2]+by[:,j+1])
        # Extrapolate symmetric cell averages to the central face.
        high=(7*inner-outer)/6
        def measurements(x):
            unsigned=.5*L*abs(x).mean()
            # Compare signed half-box integrals, with opposite sheet polarities.
            signed=L*(x[n//2:].sum()-x[:n//2].sum())/(2*n)
            return unsigned,signed
        # For a periodic sheet the integral should close. Remove any mean
        # before measuring the range of the inferred potential on the line.
        span=L*np.ptp(np.cumsum(inner-inner.mean()))/n
        def changes(cut):
            signs=np.sign(inner[abs(inner)>cut*abs(inner).max()])
            return np.count_nonzero(signs!=np.roll(signs,1))
        records.append((*measurements(inner),*measurements(high),span,
                        changes(0),changes(.01),changes(.05),changes(.10),abs(inner.mean())*L))
    a,b=np.array(records)
    mean=(a+b)*.5
    return dict(lower=a[0],upper=b[0],flux=mean[0],signed=.5*(a[1]-b[1]),
                face_flux=mean[2],face_signed=.5*(a[3]-b[3]),sheet_gap=abs(a[0]-b[0]),
                potential_range=mean[4],reversals=mean[5],reversals_01=mean[6],
                reversals_05=mean[7],reversals_10=mean[8],closure=max(a[9],b[9]))

def reported(row):
    a,b=(float(row['recon_flux_'+key])*L for key in ('lower','upper'))
    assert np.isfinite([a,b]).all()
    return (a+b)/2
