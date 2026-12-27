"""State-level fits for PC-011568. Fold membership is the interaction label.
The loss used for fitting and the logarithmic error used for evaluation differ.
"""
import numpy as np

MODELS = ("IPL12", "IPL8", "IPL6", "KALJ")
NAN = float("nan")


def r2(y, pred):
    ss = ((y - y.mean()) ** 2).sum()
    return float(1 - ((y - pred) ** 2).sum() / ss) if ss > 0 else NAN


def log_errors(y, pred):
    # Nonpositive predictions make the log score undefined. Never clip or
    # silently exclude them from an error average.
    d = np.full(y.shape, np.nan)
    good = (y > 0) & (pred > 0)
    d[good] = np.log10(pred[good] / y[good])
    return d


def power(x, y):
    keep = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    n = int(keep.sum())
    if n < 3:
        return dict(n=n, slope=NAN, slope_se=NAN, intercept=NAN, R2_log=NAN, rms_dex=NAN)
    a, b = np.log10(x[keep]), np.log10(y[keep])
    z = a - a.mean()
    slope = (z @ (b - b.mean())) / (z @ z)
    intercept = b.mean() - slope * a.mean()
    fitted = slope * a + intercept
    res = fitted - b
    se = np.sqrt(res @ res / (n - 2) / (z @ z))
    return dict(n=n, slope=slope, slope_se=se, intercept=intercept,
                R2_log=r2(b, fitted), rms_dex=np.sqrt((res**2).mean()))


def coefficients(y, p, x, objective):
    """Return (a,b) for a*p + b*x. All arguments contain training rows ONLY."""
    if objective in ("relative", "absolute"):
        X = np.column_stack((p, x))
        # Relative least squares: scale each row by 1/y, including the response.
        w = 1.0 / y if objective == "relative" else np.ones_like(y)
        sol, _, rank, _ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
        return sol if rank == 2 else np.array([NAN, NAN])
    if objective == "fixed_one":  # sensitivity to the posted code's constraint
        return 1., (x @ (y - p)) / (x @ x)
    if objective == "geometric":
        return 0., 10. ** np.mean(np.log10(y / x)) if np.all(x > 0) else NAN
    if objective == "single_relative":
        q = x / y
        return 0., q.sum() / (q @ q) if q @ q else NAN
    if objective == "single_absolute":
        return 0., x @ y / (x @ x) if x @ x else NAN
    if objective == "no_fit":
        return 0., 1.
    raise ValueError(objective)


def model_fit(y, p, x, labels, objective):
    """Fit on all states and refit from scratch with each interaction held out."""
    a, b = coefficients(y, p, x, objective)
    pred = a * p + b * x
    held = np.full(len(x), np.nan)
    folds = []
    for label in MODELS:
        test = labels == label
        if not test.any():
            continue
        train = ~test
        aa, bb = coefficients(y[train], p[train], x[train], objective)
        held[test] = aa * p[test] + bb * x[test]
        folds.append(dict(held=label, ntrain=int(train.sum()), ntest=int(test.sum()),
                          a=aa, b=bb, mae_dex=np.abs(log_errors(y[test], held[test])).mean()))
    scores = log_errors(y, pred)
    cv = np.abs(log_errors(y, held))
    info = dict(n=len(y), a=a, b=b, R2_log=r2(np.log10(y), np.log10(y) + scores),
                rms_dex=np.sqrt(np.mean(scores**2)), R2_linear=r2(y, pred),
                lomo_dex=cv.mean(), macro_dex=np.mean([f["mae_dex"] for f in folds]),
                invalid_lomo=int((~np.isfinite(cv)).sum()))
    return info, folds, pred, held


def evaluate(d, name, fits, folds, predictions, slopes, *, pw="B3_pw_dl", controls=False):
    """Append results with an explicit sample label. d contains one row/state."""
    y = np.asarray(d.B3_dl, float)
    p = np.asarray(d[pw], float)
    labels = np.asarray(d.model)
    if not (np.all(y > 0) and np.isfinite(p).all()):
        raise ValueError("invalid damping data")
    series = [("n_qlm", "n"), ("Ag4_dl", "A4"), (pw, "PW")]
    if controls:
        series += [("gam_G_iso", "Gvar"), ("gam_G_iqr", "Giqr"),
                   ("gam_G_bh", "Gbh"), ("gam_G_qlm", "Gqlm")]
    for key, var in series:
        x = np.asarray(d[key], float)
        if not np.isfinite(x).all():
            raise ValueError("nonfinite " + var)
        for target, yy in [("total", y), ("excess", y - p)]:
            if target == "excess" and var not in ("n", "A4"):
                continue
            for subset in ("all", "IPL12") if controls else ("all",):
                mask = labels == subset if subset != "all" else np.ones(len(y), bool)
                slopes.append(dict(sample=name, target=target, predictor=var, subset=subset,
                                   **power(x[mask], yy[mask])))
        obj = ["geometric", "single_relative"]
        if var in ("n", "A4"):
            obj += ["relative", "absolute", "fixed_one"]
        if var == "PW":
            obj += ["no_fit"]
        for method in obj:
            result, fold, pred, held = model_fit(y, p, x, labels, method)
            desc = dict(sample=name, predictor=var, objective=method)
            fits.append({**desc, **result})
            folds.extend([{**desc, **f} for f in fold])
            if name in ("full", "clip2", "posted"):
                for j, (_, r) in enumerate(d.iterrows()):
                    predictions.append(dict(**desc, model=r.model, Tp=r.Tp, y=y[j], x=x[j], p=p[j],
                                            fitted=pred[j], held_out=held[j],
                                            abs_dex=abs(log_errors(y, held)[j])))
