#!/usr/bin/env python3
"""Numerical cross-checks and figure generation for PC-012441.

The sampled windings are convergence checks. The separate, interval-based
count and the local bound are documented in CERTIFICATE.md. This file
uses the original double precision GNP02 implementation at positive
masses and re-evaluates the massless poles at 50 decimal digits.
"""
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import su3_chpt_iam as iam
import analyze_chiral_poles as acp
import dchpt_comparison as dch
from trajectories_and_paths import det_I0J0

HERE = Path(__file__).resolve().parent
L = iam.LEC_SETS["GNP02_fit"]["L"]
MU, F0 = .770, .080


def read(file):
    return json.loads((HERE/file).read_text())


def write(file,data):
    (HERE/file).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


def cauchy_winding_count(fn,re_lo,re_hi,im_lo,im_hi,n_per_side=300):
    """Counterclockwise polygon sampling of the determinant on a box."""
    corners = (complex(re_lo,im_lo),complex(re_hi,im_lo),
               complex(re_hi,im_hi),complex(re_lo,im_hi))
    pts = [z for a,b in zip(corners,corners[1:]+corners[:1])
           for z in np.linspace(a,b,n_per_side,endpoint=False)]
    values = np.array([fn(z) for z in pts],dtype=complex)
    increments = np.angle(np.roll(values,-1)/values)
    winding = float(sum(increments)/(2*math.pi))
    max_step = float(max(abs(increments)))
    assert abs(round(winding)-winding) < 1e-10 and max_step<.1
    return dict(winding=round(winding),unrounded=winding,max_dphi=max_step,
                min_abs=float(min(abs(values))),points_per_side=n_per_side)


def winding_all():
    out = {}
    cert = read('massless_certificate.json')
    poles = read('chiral_poles_summary.json')["all_sheets_GNP02_F0_80"]
    for name,eps in acp.SHEETS.items():
        fn = lambda E: acp.chiral_denom_matrix_sheet(E,F0,L,MU,eps)
        row = cauchy_winding_count(fn,.001,1.200,-.700,-.001)
        bits = "".join(map(str,eps))
        assert row["winding"]==cert["outer"]["winding"][bits]==len(poles[str(eps)])
        out[str(eps)] = row
        print(f"{name:4s}  count {row['winding']}, max phase step {row['max_dphi']:.5f}")
        if name=="V":
            near = cauchy_winding_count(fn,.0001,.2,-.2,-.0001)
            assert near["winding"]==cert["near_origin_V"]["winding"][bits]==0
    return out,near

def mpmath_verify_chiral_poles():
    """Independent 50-digit mpmath evaluation of exact closed-form singlet, 8_s, 8_a poles."""
    mp.mp.dps = 50
    F0 = mp.mpf("0.080")
    mu = mp.mpf("0.770")
    L1 = mp.mpf("0.56e-3")
    L2 = mp.mpf("1.21e-3")
    L3 = mp.mpf("-2.79e-3")
    pi = mp.pi

    res = {}
    for rep, guess in [("1", mp.mpc("0.312", "-0.145")), ("8_s", mp.mpc("0.422", "-0.325")), ("8_a", mp.mpc("0.678", "-0.130"))]:
        # Exact rational coefficients
        rats = {
            "1": (mp.mpf(3)/2, mp.mpf(9)/4, mp.mpf(7)/8, mp.mpf(104)/3, mp.mpf(16), mp.mpf(124)/9, mp.mpf(51)/16),
            "8_s": (mp.mpf(3)/4, mp.mpf(9)/16, mp.mpf(1)/16, mp.mpf(8)/3, mp.mpf(16)/3, mp.mpf(32)/9, mp.mpf(17)/32),
            "8_a": (mp.mpf(1)/4, mp.mpf(1)/16, -mp.mpf(1)/16, -mp.mpf(4)/3, mp.mpf(2)/3, -mp.mpf(1), mp.mpf(1)/24),
        }[rep]
        al, bR, bL, c1, c2, c3, d = rats
        A = d + 16 * pi**2 * (c1 * L1 + c2 * L2 + c3 * L3)
        def f(E):
            s = E**2
            t2 = al * s / (16 * pi * F0**2)
            LR = mp.log(-s / mu**2)
            LL = mp.log(s / mu**2)
            t4 = s**2 / (pi * (16 * pi * F0**2)**2) * (A - bR * LR - bL * LL)
            return 1 - t4 / t2 - 2j * t2
        root = mp.findroot(f, guess)
        # Use the same pole at a second scale, mu2=1.5 GeV.
        mu2 = mp.mpf("1.500")
        fac = mp.log(mu2 / mu) / (16 * pi**2)
        A2 = d + 16 * pi**2 * (c1 * (L1 - mp.mpf(3)/32 * fac) + c2 * (L2 - mp.mpf(3)/16 * fac) + c3 * L3)
        def f2(E):
            s = E**2
            t2 = al * s / (16 * pi * F0**2)
            t4 = s**2 / (pi * (16 * pi * F0**2)**2) * (A2 - bR * mp.log(-s / mu2**2) - bL * mp.log(s / mu2**2))
            return 1 - t4 / t2 - 2j * t2
        mu_err = abs(f2(root))
        assert max(abs(f(root)),mu_err)<mp.mpf("1e-45")
        res[rep] = (str(mp.nstr(root.real * 1000, 15)), str(mp.nstr(-root.imag * 1000, 15)), float(mu_err))
        print(f"  mpmath 50-digit {rep:3s}: {mp.nstr(root.real*1000, 12)} - {mp.nstr(-root.imag*1000, 12)}i MeV  (|f_mu2|={float(mu_err):.2e})")

    # Also evaluate the coupled label II (100) pole to 50 digits and verify mu-independence.
    scalar_rats = [
        (mp.mpf(3)/2, mp.mpf(9)/4, mp.mpf(7)/8, mp.mpf(104)/3, mp.mpf(16), mp.mpf(124)/9, mp.mpf(51)/16),
        (mp.mpf(3)/4, mp.mpf(9)/16, mp.mpf(1)/16, mp.mpf(8)/3, mp.mpf(16)/3, mp.mpf(32)/9, mp.mpf(17)/32),
        (mp.mpf(-1)/2, mp.mpf(1)/4, mp.mpf(3)/8, mp.mpf(8)/3, mp.mpf(16)/3, mp.mpf(4)/3, mp.mpf(119)/144),
    ]
    w_pi = (mp.mpf(3)/8, mp.mpf(3)/5, mp.mpf(1)/40)
    mu2 = mp.mpf("1.500")
    fac = mp.log(mu2 / mu) / (16 * pi**2)
    def det_II(E, scale, l1, l2, l3):
        s = E**2
        z = s / (16 * pi**2 * F0**2)
        LR, LL = mp.log(-s / scale**2), mp.log(s / scale**2)
        f_vals, q_vals = [], []
        for al, bR, bL, c1, c2, c3, d in scalar_rats:
            A = d + 16 * pi**2 * (c1 * l1 + c2 * l2 + c3 * l3)
            f_vals.append(1 - (z / al) * (A - bR * LR - bL * LL))
            q_vals.append(-2j * pi * al * z)
        det = f_vals[0] * f_vals[1] * f_vals[2]
        for j in range(3):
            det += w_pi[j] * q_vals[j] * f_vals[(j+1)%3] * f_vals[(j+2)%3]
        return det
    rt_II = mp.findroot(lambda E: det_II(E, mu, L1, L2, L3), mp.mpc("0.415", "-0.218"))
    mu_err_II = abs(det_II(rt_II, mu2, L1 - mp.mpf(3)/32*fac, L2 - mp.mpf(3)/16*fac, L3))
    assert max(abs(det_II(rt_II, mu, L1, L2, L3)), mu_err_II) < mp.mpf("1e-45")
    res["II_light"] = (str(mp.nstr(rt_II.real * 1000, 15)), str(mp.nstr(-rt_II.imag * 1000, 15)), float(mu_err_II))
    print(f"  mpmath 50-digit II : {mp.nstr(rt_II.real*1000, 12)} - {mp.nstr(-rt_II.imag*1000, 12)}i MeV  (|f_mu2|={float(mu_err_II):.2e})")
    return res


def broad_singlet(mass,seed,n_gl=48):
    """Continue the low-mass broad pole toward increasing M0 in MeV."""
    m = mass/1000

    def reduced(E):
        if m==0:
            return acp.chiral_iam_denom_irrep(E,F0,L,MU,"1")
        s = E**2
        a,b = iam.equal_mass_irreps(s,m,F0,L,MU,n_gl)
        return 1-b[0]/a[0]+2j*iam.sigma_pq(s,m,m)*a[0]

    root = acp.find_root_2d(reduced,seed)
    assert root is not None and root.real>0>root.imag, (mass,seed,root)
    assert abs(reduced(root))<1e-10
    return root


def convergence_tables():
    p,k = .13957,.4957
    eta = iam.gmo_eta_mass(p,k)
    quadrature = []
    for n in (8,12,16,24,32,48,64):
        fn = lambda E: det_I0J0(E,p,k,eta,.0924,L,MU,acp.SHEETS["II"],n_gl=n)
        physical = acp.find_root_2d(fn,.443-.219j)
        assert physical is not None and abs(fn(physical))<1e-9
        singlet = broad_singlet(140,.324-.09j,n)
        quadrature.append(dict(n_gl=n,phys_II=acp.coordinates(physical),
                               su3f_V=acp.coordinates(singlet)))
        print(f"n={n:2}   physical II {1000*physical:.7f}   M0=140, V {1000*singlet:.7f}")
    sequence = []
    root0 = broad_singlet(0,.312-.145j)
    root = root0
    for mass in [0,.2,.5,1,2,5]+list(range(10,171,10)):
        previous = root
        root = broad_singlet(mass,root)
        assert abs(previous-root)<.04
        sequence.append(dict(M0_MeV=mass,m_MeV=root.real*1000,
                        hG_MeV=-root.imag*1000,diff_MeV=abs(root-root0)*1000))
        print(f"M0={mass:5.1f}   V singlet {1000*root:.6f} MeV")
    samples = []
    for n in (200,1000,5000,10000):
        row = acp.mc_singlet("GNP02_ChPT",n,np.random.default_rng(123))
        assert row["found"]==n
        samples.append(dict(N=n,**row))
    return quadrature,sequence,samples


def calculate():
    counts,near = winding_all()
    mproots = mpmath_verify_chiral_poles()
    gl,masses,mc = convergence_tables()
    A,ef = acp.stationary_singlet()
    A_values = {name:acp.A_at_4piF(d["L"],d["mu"],F0)
                for name,d in iam.LEC_SETS.items()}
    su2 = read("nnlo_su2_results.json")
    su2_conv = {name:data["Mpi2MeV_F86_n24_vs_n48_abs_MeV"] for name,data in su2.items()}
    result = dict(inputs="GNP02_fit at 770 MeV, F0=80 MeV except physical II with fpi=92.4 MeV. MC uses GNP02_ChPT, seed 123.",
                  convention="Energies [m, half-width] in MeV. mpmath triples add the absolute residual at mu=1500 MeV.",
                  winding_all_8_sheets=counts,near_origin_V=near,mpmath_50digit=mproots,
                  conv_gl=gl,conv_m0=masses,conv_mc=mc,conv_su2=su2_conv,
                  lec_A1_4pi80=A_values,singlet_maximum=dict(A1_4piF0=A,
                  Re_E_over_F0=ef.real,minus_Im_E_over_F0=-ef.imag),
                  sheet_V_global_maxima={rep:acp.sheet_v_global_extrema(rep) for rep in ("1","8_s")})
    print("Singlet stationary point",result["singlet_maximum"])
    write("rigor_summary.json",result)
    write("su3f_pure_singlet.json",masses)


BLUE, TEAL, RED, GRAY = "#225092", "#067966", "#b64921", "#526072"


def panels(left,right):
    fig,axes = plt.subplots(1,2,figsize=(10.6,4.6),layout="constrained")
    for ax,title in zip(axes,(left,right)):
        ax.set_title(title,loc="left",weight="bold",pad=12,fontsize=12)
        ax.grid(True,color="#e4eaf0",linewidth=.7)
        ax.set_axisbelow(True)
        ax.spines[["right","top"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#acb9c9")
        ax.tick_params(length=3,color="#acb9c9",labelsize=9)
    return fig,*axes


def save(fig,file):
    fig.savefig(HERE/file,dpi=155,bbox_inches="tight")
    plt.close(fig)


def figure1():
    tr = read("trajectories_data.json")["running"]
    rows = read("review_checks.json")["equal_mass"][::-1]
    fig,a,b = panels("A    From the physical mass point","B    At equal positive masses")
    for label,color in [("II",BLUE),("V",TEAL)]:
        for path,style in [("PathA_2606","-"),("PathB_ray","--")]:
            series = tr[f"{path}_sigma_{label}"]
            xy = np.array([[r["m_MeV"],r["hG_MeV"]] for r in series])
            a.plot(*xy.T,style,lw=2,color=color)
            # Show the ordering through the bend on V without smoothing
            # the actual root samples.
            arrows = {("II","-"):[(10,14),(39,41)],("II","--"):[(5,9)],
                      ("V","-"):[(21,22),(25,26),(27,28)],
                      ("V","--"):[(23,24)]}
            for first,last in arrows[label,style]:
                a.annotate("",xy=xy[last],xytext=xy[first],
                           arrowprops=dict(arrowstyle="-|>",color=color,lw=1.4,
                                           shrinkA=0,shrinkB=0,mutation_scale=11))
        a.scatter(*xy[0],facecolor="white",edgecolor=color,s=57,linewidth=1.8,zorder=4)
        a.scatter(*xy[-1],color=color,marker="D",s=40,zorder=5)
        a.annotate("Sheet "+label,xy[-1],xytext=(0,10),ha="center",
                   textcoords="offset points",color=color,weight="bold",fontsize=10)
    a.set(xlabel=r"Pole mass $m$  (MeV)",ylabel=r"Half-width $\Gamma/2$  (MeV)",
          xlim=(282,476),ylim=(32,261))
    a.legend(handles=[Line2D([],[],color=GRAY,label="Path A"),
                      Line2D([],[],ls="--",color=GRAY,label="Path B"),
                      Line2D([],[],marker="o",mfc="white",ls="",color=GRAY,label="Start"),
                      Line2D([],[],marker="D",ls="",color=GRAY,label="Chiral limit")],
             loc="upper left",fontsize=9,frameon=False,ncol=2,columnspacing=1,
             handlelength=1.8)
    m = np.array([r["M0_MeV"] for r in rows])
    b.loglog(m,[r["broad_V_m_hG_MeV"][0] for r in rows],"o-",color=TEAL,
             label="Broad singlet mass on V",lw=2,ms=5)
    b.loglog(m,2*m,"--",color=GRAY,label=r"Threshold $2M_0$")
    b.loglog(m,[r["subthreshold"]["V"]["E_MeV"] for r in rows],"s-",
             color=RED,label="Adler artifact on V",lw=2,ms=5)
    b.set(xlabel=r"Common pseudoscalar mass $M_0$  (MeV)",
          ylabel=r"Real part of $E$  (MeV)",ylim=(.32,520))
    b.set_xticks(m,labels=[str(int(q)) for q in m])
    b.set_yticks([.5,1,2,5,10,20,50,100,300],labels=["0.5",1,2,5,10,20,50,100,300])
    b.minorticks_off()
    b.legend(fontsize=9,frameon=False,loc="lower right")
    save(fig,"fig1_trajectories_su3.png")


def figure2():
    sources = read("chiral_poles_summary.json")["lec_sets_F0_80"]
    prior = read("review_checks.json")["Oller_Oset"]
    fig,a,b = panels("A    Singlet mass across ten LEC sets","B    Poles at zero quark mass")
    A = np.linspace(-1.2,3.2,401)
    a.plot(A,[80*acp.pole_at_A(x).real for x in A],color=TEAL,lw=2,label="Sheet V equation")
    a.scatter([r["A1_4piF0"] for r in sources.values()],[r["1_V"][0] for r in sources.values()],
              s=32,facecolor="white",edgecolor=TEAL,lw=1.3,zorder=4,label="Central inputs")
    g = sources["GNP02_fit"]
    a.scatter(g["A1_4piF0"],g["1_V"][0],color=RED,marker="D",s=32,zorder=5,label="GNP02 fit")
    a.set(xlabel=r"$A_1(4\pi F_0)$",ylabel=r"Pole mass $m$  (MeV)",ylim=(304.5,313.25))
    a.legend(loc="lower right",fontsize=9,frameon=False)
    for rep,marker,label,color in [("1","o","Singlet",TEAL),("8_s","s","Scalar octet",BLUE)]:
        row = prior[rep]
        start = row["iam_V_m_hG_MeV"]
        end = row["oller_review_approx_m_hG_MeV"]
        b.plot([start[0],end[0]],[start[1],end[1]],ls=":",lw=1.5,color=color)
        b.scatter(*start,color=color,s=55,marker=marker,zorder=3)
        b.scatter(*end,facecolor="white",edgecolor=color,linewidth=1.7,s=55,marker=marker,zorder=3)
        b.annotate(label,start,xytext=(8,-4 if rep=="1" else -17),
                   textcoords="offset points",weight="bold",color=color,fontsize=10)
    b.set(xlabel=r"Pole mass $m$  (MeV)",ylabel=r"Half-width $\Gamma/2$  (MeV)",
          xlim=(285,530),ylim=(100,388))
    b.legend(handles=[Line2D([],[],color=GRAY,ls="",marker="o",label=r"IAM V, GNP02, $F_0=80$ MeV"),
                      Line2D([],[],color=GRAY,mfc="white",ls="",marker="o",
                             label=r"Oller–Oset, approximate $N/D$")],
             loc="upper left",fontsize=9,frameon=False)
    save(fig,"fig2_chiral_poles_and_A1.png")


def figure3():
    fig,a,b = panels("A    Scattering length","B    Threshold slope")
    r = np.linspace(.94,2.4,201)
    f = .0924
    scale = math.sqrt(2*(2*.4957**2+.13957**2))
    for ax,name,ylabel in [(a,"a00",r"$a_0^0$"),(b,"b00",r"$M_\pi^2 b_0^0$")]:
        mean,err = dch.EXP_THRESH[name]
        ax.axhspan(mean-err,mean+err,color=TEAL,alpha=.16,label="CGL interval")
        for lab,m,color in [(r"Fixed $m_D=450$ MeV",lambda x:.450,RED),
                            (r"$m_D\propto F_\pi/F_D$",lambda x:scale/x,BLUE)]:
            y = [dch.pipi_threshold_dchpt(f,x*f,m(x))[name] for x in r]
            ax.plot(r,y,color=color,lw=2,label=lab)
        base = dch.pipi_threshold_dchpt(f,math.inf,1.)[name]
        ax.axhline(base,ls="--",color=GRAY,label="LO without dilaton")
        ax.set(xlabel=r"$F_D/F_\pi$",ylabel=ylabel,xlim=(.94,2.40))
        ax.legend(loc="upper right",frameon=False,fontsize=9)
    save(fig,"fig3_dchpt_vs_uchpt.png")


def figures():
    plt.rcParams.update({"text.color":"#192f46","axes.labelcolor":"#192f46",
                        "xtick.color":GRAY,"ytick.color":GRAY,"font.size":10,
                        "axes.labelpad":7,"legend.handlelength":2.2})
    figure1()
    figure2()
    figure3()


if __name__=="__main__":
    calculate()
    figures()
