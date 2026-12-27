#!/usr/bin/env python3
"""Illustrative tree-level dilaton model and single-channel K-matrix.

The coupling is the one obtained from the LO Lagrangian of Zwicky,
arXiv:2312.13761, Eq. (2.22), with gamma*=1 in the results below.
This example assumes an additional degree of freedom. It does not
modify the IAM denominator or its pole count.
"""
import json
import math
from pathlib import Path

import numpy as np

import analyze_chiral_poles as acp
import su3_chpt_iam as iam

HERE = Path(__file__).resolve().parent
# Colangelo, Gasser & Leutwyler, arXiv:hep-ph/0103088, Sec. 19, column A.
# Dimensionless expansion in k^2/Mpi^2.
EXP_THRESH = {
    "a00": (0.220, 0.005), "b00": (0.276, 0.006),
    "a20": (-0.0444, 0.0010), "b20": (-0.0803, 0.0012),
    "a11": (0.0379, 0.0005),
}


def g_sigma_ab(q2, M2, FD, gamma_star=1.):
    return (q2 + (1.-gamma_star)*M2)/FD


def pipi_threshold_dchpt(F0, FD, mD, Mpi=.13957, gamma_star=1.):
    """Threshold expansion of A(q)=(q-Mpi^2)/F0^2+g(q)^2/(mD^2-q).

    For q=s,t,u and k^2 the center-of-mass momentum squared,
    T0=3A(s)+A(t)+A(u), T2=A(t)+A(u), T1=A(t)-A(u).
    Use s=4(Mpi^2+k^2), t+u=-4k^2, t-u=4k^2 cos(theta) and
    t^I_l = integral P_l T^I dcos(theta)/(64 pi).
    """
    M2 = Mpi**2

    def A(q):
        g = g_sigma_ab(q,M2,FD,gamma_star)
        return (q-M2)/F0**2 + g**2/(mD**2-q)

    def derivative(q):
        g = g_sigma_ab(q,M2,FD,gamma_star)
        return 1/F0**2 + 2*g/(FD*(mD**2-q)) + g**2/(mD**2-q)**2

    return dict(a00=(3*A(4*M2)+2*A(0))/(32*math.pi),
                b00=M2*(12*derivative(4*M2)-4*derivative(0))/(32*math.pi),
                a20=A(0)/(16*math.pi), b20=-M2*derivative(0)/(8*math.pi),
                a11=M2*derivative(0)/(24*math.pi))


def verify_su3_chiral_dchpt(F0=.080,FD=.080):
    """S-wave slopes at M0=mD=0.

    For a,a -> c,c among eight real fields, massless exchange gives
    (-s + delta_ac s)/FD^2. Grouping the fields in sets of d_i=3,4,1
    and using 1/sqrt(2*d_i) per pair gives the matrix below.
    """
    q = np.sqrt([3.,4.,1.])
    dil = (np.eye(3)-np.outer(q,q))/2
    rotated = iam.O_SU3.T @ dil @ iam.O_SU3
    assert np.allclose(rotated,np.diag([-3.5,.5,.5]),atol=1e-14)
    return [1.5,.75,-.5]+np.diag(rotated)*(F0/FD)**2


def check_lec_matching(FD_over_F0,mD_GeV,F0=.0924):
    """Coefficient Delta L1 from a local expansion at |s| << mD^2."""
    return F0**2/(8*FD_over_F0**2*mD_GeV**2)


def dchpt_kmatrix_pole(M0,F0=.080,FD=.080,n_gl=24):
    """Equal positive masses, gamma*=1, mD above threshold.

    t^{-1}=K^{-1}+i sigma_I on the continuation. For a singlet,
    the direct-channel coefficient is 8/2, the two crossed terms
    enter with coefficients 1/2 each and share one angular integral.
    """
    mD = math.sqrt(6)*M0*F0/FD
    assert mD>2*M0>0
    nodes,weights = np.polynomial.legendre.leggauss(n_gl)

    def K(s):
        wt = (1.5*s-M0**2/3)/(16*math.pi*F0**2)
        t = -.5*(s-4*M0**2)*(1-nodes)
        crossed = .5*np.dot(weights,t**2/(mD**2-t))
        return wt+(4*s**2/(mD**2-s)+crossed)/(16*math.pi*FD**2)

    def denominator(E):
        s = E**2
        return 1+1j*iam.sigma_pq(s,M0,M0)*K(s)

    width = mD**3*math.sqrt(1-4*M0**2/mD**2)/(4*math.pi*FD**2)
    pole = acp.find_root_2d(denominator,mD-.5j*width)
    assert pole and pole.real>0>pole.imag and abs(denominator(pole))<1e-9
    return mD,width,pole,abs(denominator(pole))


def main():
    slopes = verify_su3_chiral_dchpt()
    print("Scalar slopes including exchange at F0=FD",slopes)
    for M in (.14,.25):
        a,_ = iam.T2_T4_matrix_I0J0(.6,M,M,M,.08,iam.LEC_SETS["GNP02_fit"]["L"],.77,16)
        v = iam.O_SU3[:,0]
        coeff = ((v@a@v)*16*math.pi*.08**2-1.5*.6)/M**2
        assert abs(coeff+1/3)<1e-12

    f = .0924
    baseline = pipi_threshold_dchpt(f,math.inf,1.)
    scale = math.sqrt(2*(2*.4957**2+.13957**2))
    rows = []
    for label,ratio,mD in ([("mass relation",r,scale/r) for r in (1.,1.5,2.)]+
                           [("fixed mass",r,.450) for r in (1.,1.5,2.)]+
                           [("fixed mass",1.,.280),("fixed mass",1.,.050)]):
        p = pipi_threshold_dchpt(f,f*ratio,mD)
        print(f"{label} FD/Fpi={ratio:.1f}, mD={mD*1000:.1f} MeV,"
              f" a00={p['a00']:.6f}, b00={p['b00']:.6f}")
        rows.append(dict(label=label,FD_over_Fpi=ratio,mD_MeV=mD*1000,**p,
                         dL1_924_1e3=1e3*check_lec_matching(ratio,mD,f),
                         dL1_80_1e3=1e3*check_lec_matching(ratio,mD,.08)))

    traj = []
    for mass in (5,10,20,30,50,70,100,140):
        mD,gam,E,res = dchpt_kmatrix_pole(mass/1000)
        change = 1000*abs(E-dchpt_kmatrix_pole(mass/1000,n_gl=48)[2])
        assert change<1e-7
        print(f"M0={mass} MeV, K-matrix E={E*1000:.6f} MeV")
        traj.append(dict(M0_MeV=mass,mD_MeV=mD*1000,Gam_tree_MeV=gam*1000,
                         m_MeV=E.real*1000,hG_MeV=-E.imag*1000,residual=res,
                         delta_24_48_MeV=change))
    data = dict(scalar_slopes_FD_eq_F0=slopes.tolist(),CGL=EXP_THRESH,
                tree_no_dilaton=baseline,threshold_tests=rows,dchpt_traj_F0_80=traj)
    (HERE/"dchpt_results.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
