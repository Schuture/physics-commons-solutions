"""High-T continuation checks and a form bound on the singlet Hessian."""
from dataclasses import replace
import json
from run_revision import DATA, F2, write
from two_step import (np, temperature_at_fraction, bubble, matched, scaled, slope_T)
from sphaleron_3d import solve_sphaleron_cheb
from washout import cheb_on_grid
from scipy.integrate import simpson
from radial_bound import certificate


def near_coexistence(m,tc):
    extra=[]
    for f in (.89,.90,.91):
        T=temperature_at_fraction(m,tc,f)
        p=matched(m,T)
        s=bubble(p,tol=1.e-6)
        if slope_T(m,T,s)<=0:
            raise RuntimeError("check upper branch")
        extra.append(dict(p=f,T=T,B=s.B,dB_dT=slope_T(m,T,s),
                          virial=s.virial,residual=s.residual))
    # The rational certificate applies wherever the inequalities hold.
    # Here we test the matching trajectory on a finite high-T grid.
    T=np.linspace(T,tc,101)
    vals=[]
    for t in T:
        a,b,d,scale=scaled(matched(m,t))
        vals.append([d/np.sqrt(b),a/np.sqrt(b),scale])
    p,k,scale=np.array(vals).T
    if not (min(np.diff(p))>0 and abs(p[0]-.91)<1.e-9 and abs(p[-1]-1)<1.e-9
            and min(k)>2.6 and min(scale)>2.15):
        raise RuntimeError("outside the box")
    return dict(M_S=m.M_S,extra=extra,grid_start=T[0], grid_end=T[-1],n=len(T),
                p_range=[min(p),max(p)], min_k=min(k),min_scale=min(scale),
                min_increment_p=min(np.diff(p)))


def singlet_form_check(m,Tn):
    """Numerically test int xi V_- dxi < 1 on a separate cooling mesh.
    The integral criterion implies positivity even on the half-line.
    """
    rows=[]
    for f in np.linspace(.3,1.,33):
        p=matched(m,f*Tn)
        res=solve_sphaleron_cheb(p,N=80,R_max=30.,tol=1.e-10)
        xi=np.linspace(0.,30.,3201)
        h=cheb_on_grid(res,xi)
        potential=p.y_S/res.v_phi**2+.5*p.x_HS*h*h
        weighted=xi*np.maximum(-potential,0.)
        test=simpson(weighted,x=xi)
        half=simpson(weighted[::2],x=xi[::2])
        if max(test,half) >= 1 or min(potential[xi>10.])<0.:
            raise RuntimeError("check the singlet stability separately")
        rows.append([float(f*Tn),float(test),float(half)])
    return dict(M_S=m.M_S,columns=["T","integral_3200","integral_1600"],
                rows=rows,maximum=max(row[1] for row in rows))


def run():
    s,b=certificate()
    grid=json.loads((DATA/"bounce_check.json").read_text())
    checks=[near_coexistence(replace(F2,M_S=r["M_S"]),r["T_c"]) for r in grid]
    r=json.loads((DATA/"thresholds.json").read_text())["F2"][0]
    singlet=singlet_form_check(replace(F2,M_S=r["M_S"]),r["T_n"])
    write("branch_checks",dict(tension_lower=float(s), action_lower=float(b),
                               hot_checks=checks,singlet=singlet))


if __name__ == "__main__":
    run()
