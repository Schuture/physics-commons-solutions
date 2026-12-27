"""Reconstruct densities, clustered-vacancy volume fractions and loss budgets.

No integration required. The state files give every explicit bin and each
tail and counter in m^-3. An empty ratio denotes an absent denominator.
"""
import csv
import math
from pathlib import Path
from resolve import KAVG, WIDTH, BASE_GRID, AUX, BINDINGS, STATES, DATA

A = 0.287e-9
OMEGA = A**3/2
KB = 8.617333262e-5


def read(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    if not rows:
        raise ValueError(f"No rows for {path}")
    def printable(x):
        if isinstance(x, float):
            if not math.isfinite(x):
                raise ValueError(x)
            return format(x, ".12g")
        return x
    with Path(path).open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: printable(v) for k, v in row.items()})


def ratio(num, den):
    return num / den if num is not None and den is not None and den > 0 else None


def bins(row):
    """Yield explicit bins and lumped tails, including mean sizes for tails."""
    def radius(n):
        return 0.5 * A * (3*n/math.pi)**(1/3)
    def radius_he(n):
        return 0.30e-9 + (3/(4*math.pi)*0.1*A**3)**(1/3)*(n**(1/3)-1)
    for key in list(row)[list(row).index("I1"):]:
        if key in AUX:
            break
        he, v, i = 0, 0, 0
        if key.startswith("I"):
            i = int(key[1:])
            typ, r = 0, radius(i)
        elif key.startswith("V"):
            v = int(key[1:])
            typ, r = 1, radius(v)
        elif "V" not in key:
            he = int(key[2:])
            typ, r = 2, radius_he(he)
        else:
            he, v = map(int, key[2:].split("V"))
            typ, r = 3, radius(v)
        yield dict(type=typ, he=he, v=v, i=i, r_nm=r*1e9, conc_m3=float(row[key]))
    for typ, suffix in ((10, "I"), (11, "V"), (12, "HV")):
        count = float(row["tail_N"+suffix])
        if count > 0:
            mean = lambda field: float(row["tail_"+field]) / count
            yield dict(type=typ, he=mean("HeHV") if typ == 12 else 0,
                       v=mean("MV") if typ == 11 else mean("VHV") if typ == 12 else 0,
                       i=mean("MI") if typ == 10 else 0, r_nm=0., conc_m3=count)


def measure(row, tag):
    b = list(bins(row))
    p = int(row["pulsed"])
    f, dose = float(row["f"]), float(row["dpa"])
    he_appm, eb = BINDINGS[row["kind"]]
    if eb < 0:
        eb = 1.73-2.59+2.5*math.log(2.)
    fields = {name: float(row[name]) for name in AUX}
    def sum_bins(typ, key=None, start=1):
        return math.fsum(item["conc_m3"]*(item[key] if key else 1)
                         for item in b if item["type"] == typ and
                         max(item["i"],item["v"],item["he"]) >= start)
    ni = sum_bins(0,start=2) + fields["tail_NI"]
    nv = sum_bins(1,start=2) + fields["tail_NV"]
    nh = sum_bins(3) + fields["tail_NHV"]
    mi = sum_bins(0,"i",2) + fields["tail_MI"]
    mv = sum_bins(1,"v",2) + fields["tail_MV"]
    mhv = sum_bins(3,"v") + fields["tail_VHV"]
    mhe = sum_bins(3,"he") + fields["tail_HeHV"]
    strict = math.fsum(item["conc_m3"] for item in b
                       if item["type"]==3 and min(item["v"],item["he"])>=2)
    counts = [float(row[k]) for k in ("I1","V1","He1")]
    total_i = mi + counts[0]
    total_v = mv + mhv + counts[1]
    total_he = mhe + sum_bins(2,"he")
    si, sv, sh, riv = (fields[k] for k in ("S_I","S_V","S_He","R_IV"))
    def residual(total, name, sinks, tm=True):
        injected = fields["Inj_"+name] + (fields["TM"] if tm else 0.)
        return abs(total + sinks - injected)/max(injected,1.)
    # Preserve signed traces in raw states and in balances. Suppress unresolved
    # bare cluster counts, mean sizes and their separate contribution in reports.
    resolved_v = nv > float(row["atol"]) and mv > float(row["atol"])
    return dict(
        tag=tag, T0=int(row["T0"]), pulsed=p, tau_p=WIDTH, t_off=1/f-WIDTH,
        K_avg=KAVG, K_inst=KAVG/(WIDTH*f) if p else KAVG, t_end=float(row["t_end"]),
        dpa=dose, C_I1=counts[0], C_V1=counts[1], C_He1=counts[2],
        N_Icl=ni, mean_Icl=ratio(mi,ni), N_Vcl=nv if resolved_v else None, mean_Vcl=ratio(mv,nv) if resolved_v else None, N_HV=nh,
        mean_V_HV=ratio(mhv,nh), mean_He_HV=ratio(mhe,nh), swelling=OMEGA*(mv+mhv),
        f_tail_I=ratio(fields["tail_MI"],mi), f_tail_V=ratio(fields["tail_MV"],mv) if resolved_v else None,
        f_tail_HV=ratio(fields["tail_VHV"],mhv), cons_I=residual(total_i,"I",si+riv),
        cons_V=residual(total_v,"V",sv+riv), cons_He=residual(total_he,"He",sh,False),
        R_IV=riv,S_I=si,S_V=sv,S_He=sh, n_steps=int(row["n_steps"]),
        n_exact=int(row["n_exact"]), n_macro=int(row["n_macro"]), solver="LSODA",
        rtol=float(row["rtol"]),atol=float(row["atol"]), he_appm_dpa=he_appm,
        Eb_eV=eb if he_appm else None, f=f, cycle=int(row["cycle"]), delay_s=row["delay_s"],
        N_He1V1=float(row["He1V1"]), N_He1V2=float(row["He1V2"]), N_HV_strict=strict,
        N_HV_tail=fields["tail_NHV"], M_Vcl=mv if resolved_v else None,M_V_HV=mhv,
        sw_bare=OMEGA*mv if resolved_v else None, sw_HV=OMEGA*mhv, recomb_pct=100*riv/(riv+sv),
        sink_pct=100*sv/(riv+sv), He_sink_pct=ratio(100*sh,fields["Inj_He"]),
        source_V_err=abs(fields["Inj_V"]/(0.327*dose/OMEGA)-1.),
        source_He_err=abs(fields["Inj_He"]/(he_appm*1.e-6*dose/OMEGA)-1.) if he_appm else 0.,
        tail_HV_per_injected_I=fields["tail_NHV"]/fields["Inj_I"],
        min_y=float(row["min_y"]))


def endpoint(rows, i, pulse):
    selected = [r for r in rows if int(r["cycle"])==i and int(r["pulsed"])==pulse and
                (not pulse or math.isclose(float(r["delay_s"]),1./float(r["f"])-WIDTH))]
    row, = selected
    return row


def paired(c, p):
    assert c["pulsed"]==0 and p["pulsed"]==1
    for k in ("T0","he_appm_dpa","Eb_eV","K_avg","dpa"):
        assert c[k]==p[k], (k,c[k],p[k])
    return dict(tag=p["tag"], reference=c["tag"], T0=p["T0"], f=p["f"],
                he_appm_dpa=p["he_appm_dpa"], Eb_eV=p["Eb_eV"], dpa=p["dpa"],
                t_pulsed=p["t_end"], t_cont=c["t_end"], delay_s=p["delay_s"],
                C_I1_pc=ratio(p["C_I1"],c["C_I1"]), C_V1_pc=ratio(p["C_V1"],c["C_V1"]),
                C_He1_pc=ratio(p["C_He1"],c["C_He1"]),
                Icl_pc=ratio(p["N_Icl"],c["N_Icl"]), Vcl_pc=ratio(p["N_Vcl"],c["N_Vcl"]),
                HV_pc=ratio(p["N_HV"],c["N_HV"]), sw_pc=ratio(p["swelling"],c["swelling"]),
                sw_p=p["swelling"], sw_c=c["swelling"],
                sw_bare_p=p["sw_bare"], sw_bare_c=c["sw_bare"],
                sw_HV_p=p["sw_HV"], sw_HV_c=c["sw_HV"],
                recomb_pct_p=p["recomb_pct"],recomb_pct_c=c["recomb_pct"])


def rates(T):
    thermal = KB*T
    dv,di,dh = [1e-7*math.exp(-em/thermal) for em in (.60,.27,.08)]
    khv = 4*math.pi*(.30e-9 + .5*A*(3/math.pi)**(1/3))*(dv+dh)
    kd = lambda e: khv/OMEGA*math.exp(-e/thermal)
    life = lambda d,z: 1/(d*(z*1.5e15+24/(50e-6)**2))
    weak = 1.73-2.59+2.5*math.log(2.)
    def tau_emit(m):
        # V_m -> V_{m-1} + V1, same channel as Network::build.
        radius = lambda n: A/2*(3*n/math.pi)**(1/3)
        n = m-1
        em = {1:.60,2:.62,3:.37,4:.48}
        d = 1.e-7/n*math.exp(-em[n]/thermal) if n in em else 0.
        eb = 1.73-2.59*(m**(2/3)-n**(2/3))
        return OMEGA*math.exp(eb/thermal)/(4*math.pi*(radius(n)+radius(1))*(d+dv))
    xi_example = (1.-.286)*(15500./(2.*40./.8))**(-.568)+.286
    return dict(T=T, Omega_a=OMEGA, rho_a=1/OMEGA, xi_example=xi_example,
                shot_He_in_1e_18=8.8e-6*KAVG/OMEGA*1.e-18,shot_I=0.327*KAVG/OMEGA,
                shot_V=0.327*KAVG/OMEGA, shot_He=8.8e-6*KAVG/OMEGA,
                tau_He=life(dh,1),tau_I=life(di,1.15),tau_V=life(dv,1.),
                tau_emit_V2=tau_emit(2),tau_emit_V3=tau_emit(3),
                tau_emit_V6=tau_emit(6),tau_emit_V8=tau_emit(8),
                k_HeV=khv, Eb_weak=weak, kd_strong=kd(2.3),kd_weak=kd(weak),
                tau_strong=1/kd(2.3),tau_weak=1/kd(weak))
