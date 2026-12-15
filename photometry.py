"""Pixel projection and channel definitions retained from the unfinished v2, with repaired baseline and validation."""
import glob
import hashlib
import json
import math
import os
import re
import sys
from datetime import datetime, timedelta

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.optimize import least_squares, nnls
from sklearn.covariance import LedoitWolf

BUNDLE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(BUNDLE, "raw_data")
RES = os.path.join(BUNDLE, "results")
FIG = os.path.join(BUNDLE, "figures")
MANIFEST = os.path.join(BUNDLE, "manifest.sha256")
OUTPUTS = [
    "results/bd05_4868_ab_reanalysis_v2.json",
    "figures/fig1_spectrum_and_family_ranking.png",
    "figures/fig2_chromatic_timing_and_color_trend.png",
    "figures/fig3_detector_controls_nulls_and_systematics.png",
]

P_ORB = 1.271869                 # d, Hon et al. (2025)
T0_MINLIGHT = 2460556.2892       # BJD_TDB, Hon et al. (2025) epoch of minimum light
T0_CONJ_OBERG = 2460556.2584     # BJD_TDB, conjunction in Oberg et al. (2026) footnote 3 (sensitivity only)
GAIA_A = "2700378125204437760"
GAIA_B = "2700378125203895808"
TIC_A = "466376085"
T_STAR = 4540.0                  # K, used only for the optically thin emission sensitivity term

EDGES = np.array(list(np.round(np.arange(5.0, 11.75 + 1e-9, 0.25), 4)) + [12.30, 12.65])
NCH = len(EDGES) - 1             # 29 spectral channels
MIDS = 0.5 * (EDGES[:-1] + EDGES[1:])
EXTRA_BAND = (11.75, 12.00)      # completes the 8-12 um eclipse band
BLUE = np.arange(0, 6)           # 5.00-6.50 um, six channels
RED = np.arange(23, 27)          # 10.75-11.75 um, four channels
I9 = int(np.argmin(np.abs(MIDS - 9.125)))
I11 = np.array([24, 25])         # 11.125 and 11.375 um
OOT = np.arange(10, 33)          # nominal interior out-of-transit segments
ANCHOR = np.r_[0, OOT]           # exponential ramp anchor
TR = np.array([4, 5, 37, 38])
WIN_T1, WIN_T2, WIN_T1X, WIN_T1F = np.arange(2, 7), np.arange(35, 40), np.arange(2, 9), np.arange(1, 10)

def sha256(fp):
    h = hashlib.sha256()
    with open(fp, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def r2(x, nd=2):
    return float(round(float(x), nd)) + 0.0


def mjd_to_iso(mjd):
    t = datetime(1858, 11, 17) + timedelta(milliseconds=10*round(float(mjd)*8640000))
    return t.strftime("%Y-%m-%dT%H:%M:%S.") + f"{t.microsecond // 10000:02d}Z"


def seg_key(fp):
    m = re.search(r"_(\d{5})-seg(\d{3})_", os.path.basename(fp))
    return int(m.group(1)), int(m.group(2))


# ----------------------------------------------------------------------------- 2D extraction
def finite_median_2d(cube, y0, y1, x0=10, x1=70):
    out = np.full((416, 72), np.nan)
    for y in range(y0, y1):
        for x in range(x0, x1):
            v = cube[:, y, x]
            ok = np.isfinite(v)
            if np.any(ok):
                out[y, x] = float(np.median(v[ok]))
    return out


def extract_2d(sci_sub, sci_clean, med_sub, c0):
    fit_cols = np.arange(c0, 69)
    xA = np.full(416, 35.8)
    xB = np.full(416, 46.5)
    sg = np.full(416, 1.4)
    for y in range(100, 395):
        row = med_sub[y, fit_cols]
        ok = np.isfinite(row)
        if np.sum(ok) < 30:
            continue
        xc, yc = fit_cols[ok].astype(float), row[ok]
        sk = float(np.median(yc[(xc <= 24) | (xc >= 58)]))
        aA = max(5.0, float(np.max(yc[(xc >= 33) & (xc <= 39)])) - sk)
        aB = max(2.0, float(np.max(yc[(xc >= 44) & (xc <= 49)])) - sk)
        sol = least_squares(lambda p: (p[0] * np.exp(-0.5 * ((xc - p[1]) / p[4]) ** 2)
                                       + p[2] * np.exp(-0.5 * ((xc - p[3]) / p[4]) ** 2) + p[5]) - yc,
                            [aA, 35.8, aB, 46.5, 1.4, sk],
                            bounds=([0, 34.0, 0, 44.5, 0.7, -1e4], [1e7, 37.5, 1e7, 48.5, 5.0, 1e5]), max_nfev=150)
        xA[y], xB[y], sg[y] = sol.x[1], sol.x[3], sol.x[4]
    yv = np.arange(140, 388)
    pA = np.poly1d(np.polyfit(yv, xA[yv], 1))
    pB = np.poly1d(np.polyfit(yv, xB[yv], 1))
    pS = np.poly1d(np.polyfit(yv, sg[yv], 1))
    dx = np.linspace(0.0, 18.0, 181)
    prof = np.zeros((416, dx.size))
    for y in range(95, 396):
        skx = np.r_[c0:24, 59:69]
        sv = med_sub[y, skx]
        oks = np.isfinite(sv)
        if np.sum(oks) < 8:
            continue
        ps = np.polyfit(skx[oks] - 40.0, sv[oks], 1)
        xa = float(pA(y))
        xl = np.arange(20, int(math.floor(xa)) + 2)
        yl = med_sub[y, xl] - np.polyval(ps, xl - 40.0)
        okl = np.isfinite(yl)
        if np.sum(okl) < 8:
            continue
        d = np.abs(xl[okl] - xa)
        o = np.argsort(d)
        p = np.interp(dx, d[o], np.maximum(0.0, yl[okl][o]), left=float(yl[okl][o][0]), right=0.0)
        if p.sum() > 0:
            prof[y] = p / p.sum()
    sm = np.copy(prof)
    for y in range(100, 392):
        blk = prof[y - 3:y + 4]
        val = blk.sum(axis=1) > 0
        if np.any(val):
            sm[y] = np.median(blk[val], axis=0)
    ns = sci_sub.shape[0]
    out = {k: np.full((ns, 416), np.nan) for k in ["A", "B", "gauss", "box3", "box4", "skyL", "skyR"]}
    for y in range(100, 393):
        if sm[y].sum() <= 0:
            continue
        xc = fit_cols.astype(float)
        tA = np.interp(np.abs(xc - pA(y)), dx, sm[y], right=0.0)
        tA /= tA.sum()
        tB = np.interp(np.abs(xc - pB(y)), dx, sm[y], right=0.0)
        tB /= tB.sum()
        X1 = np.column_stack([tA, tB, np.ones_like(xc), (xc - 40.0) / 30.0])
        s = max(0.8, float(pS(y)))
        gA = np.exp(-0.5 * ((xc - pA(y)) / s) ** 2)
        gA /= gA.sum()
        gB = np.exp(-0.5 * ((xc - pB(y)) / s) ** 2)
        gB /= gB.sum()
        X2 = np.column_stack([gA, gB, np.ones_like(xc), (xc - 40.0) / 30.0])
        cA = int(round(float(pA(y))))
        b3, b4 = np.arange(cA - 3, cA + 4), np.arange(cA - 4, cA + 5)
        lc, rc = np.arange(18, 26), np.arange(58, 67)
        for k in range(ns):
            rv = sci_sub[k, y, fit_cols]
            ok = np.isfinite(rv)
            if np.sum(ok) < 30:
                continue
            c1 = np.linalg.lstsq(X1[ok], rv[ok], rcond=None)[0]
            out["A"][k, y], out["B"][k, y] = c1[0], c1[1]
            out["gauss"][k, y] = np.linalg.lstsq(X2[ok], rv[ok], rcond=None)[0][0]
            lv, rvv = sci_clean[k, y, lc], sci_clean[k, y, rc]
            okl, okr = np.isfinite(lv), np.isfinite(rvv)
            if okl.sum() >= 4 and okr.sum() >= 4:
                out["skyL"][k, y] = float(np.median(lv[okl]))
                out["skyR"][k, y] = float(np.median(rvv[okr]))
                ls, rs = sci_sub[k, y, lc], sci_sub[k, y, rc]
                skv = 0.5 * (float(np.median(ls[np.isfinite(ls)])) + float(np.median(rs[np.isfinite(rs)])))
                v3, v4 = sci_sub[k, y, b3], sci_sub[k, y, b4]
                if np.all(np.isfinite(v3)):
                    out["box3"][k, y] = float(np.sum(v3 - skv))
                if np.all(np.isfinite(v4)):
                    out["box4"][k, y] = float(np.sum(v4 - skv))
    out["pA"], out["pB"] = pA, pB
    return out


def channel_lc(flux, wave_row, extra=False):
    good = np.all(np.isfinite(flux), axis=0) & np.isfinite(wave_row)
    edges = [(EDGES[i], EDGES[i + 1]) for i in range(NCH)]
    if extra:
        edges = edges + [EXTRA_BAND]
    F = np.zeros((flux.shape[0], len(edges)))
    for j, (lo, hi) in enumerate(edges):
        m = good & (wave_row >= lo) & (wave_row < hi)
        F[:, j] = flux[:, m].sum(axis=1)
    return F


# ----------------------------------------------------------------------------- baselines
TAUS = np.geomspace(0.2, 25.0, 96)


def profile_expline(F, hr, sel, taus=TAUS):
    """Per-column profiled fit of c0 + c1 (h - 20) + c2 exp(-h / tau) on rows sel, exact OLS at each tau,
    bounds |c1| <= 0.01, |c2| <= 0.1 enforced by rejecting grid solutions. Returns baseline (rows x cols)."""
    x = hr - 20.0
    best_loss = np.full(F.shape[1], np.inf)
    base = np.zeros_like(F)
    for t in taus:
        G = np.column_stack([np.ones_like(hr), x, np.exp(-hr / t)])
        coef = np.linalg.lstsq(G[sel], F[sel], rcond=None)[0]
        fit = G @ coef
        loss = ((fit[sel] - F[sel]) ** 2).sum(axis=0)
        loss[(np.abs(coef[1]) > 0.01) | (np.abs(coef[2]) > 0.1)] = np.inf
        upd = loss < best_loss
        best_loss[upd] = loss[upd]
        base[:, upd] = fit[:, upd]
    assert np.isfinite(best_loss).all() and (base > 0).all()
    return base


def detrend(F, hr, mode="exp", oot=OOT, anchor=None):
    n = F / np.median(F[oot], axis=0)
    if mode == "exp":
        sel = np.r_[0, oot] if anchor is None else anchor
        b = bounded(n, hr, sel)
        ddof = 4
    elif mode in ("lin", "quad"):
        deg = 1 if mode == "lin" else 2
        V = np.vander(hr - 20.0, deg + 1)
        b = V @ np.linalg.lstsq(V[oot], n[oot], rcond=None)[0]
        ddof = deg + 1
    elif mode == "local":
        b = np.ones_like(n)
        for idx, rng_ in [(np.r_[0, 10:14], slice(0, 16)), (np.arange(28, 33), slice(16, None))]:
            V = np.vander(hr, 2)
            b[rng_] = (V @ np.linalg.lstsq(V[idx], n[idx], rcond=None)[0])[rng_]
        ddof = 2
    D = 1e6 * (1.0 - n / b)
    sig = np.std(D[oot], axis=0, ddof=ddof)
    return D, sig, ddof


def contrast(D):
    return D[..., I11].mean(axis=-1) - D[..., I9]


def contrast_stats(D, oot=OOT, ddof=4):
    J = D[TR].mean(axis=0)
    c = float(contrast(J))
    e = float(np.std(contrast(D[oot]), ddof=ddof) / 2.0)
    return c, e


def two_band(D):
    return np.stack([D[:, BLUE].mean(axis=1), D[:, RED].mean(axis=1)], axis=-1)


def lw_cov(R, npar=4):
    lw = LedoitWolf(assume_centered=True).fit(R)
    return lw.covariance_ * R.shape[0] / (R.shape[0] - npar), float(lw.shrinkage_)


def chol_inv(C):
    return np.linalg.cholesky(np.linalg.inv(C))


def sym_white(C):
    w, v = np.linalg.eigh(C)
    return v @ np.diag(1.0 / np.sqrt(w)) @ v.T


A_GRID = np.logspace(math.log10(0.08), math.log10(50.0), 26)
LN_A = np.log(A_GRID)


def lognormal_templates(K, sig=0.35, idx=None):
    idx = range(len(A_GRID)) if idx is None else idx
    T = []
    for i in idx:
        w = np.exp(-0.5 * ((LN_A - LN_A[i]) / sig) ** 2) * A_GRID ** 3
        T.append((w / w.sum()) @ K)
    return np.array(T)



def bounded(n, hr, sel):
    # Reproduce the reference local fit. A separately profiled grid checks alternate time scales.
    def trend(p):
        return p[0] + p[1]*(hr-20.) + p[2]*np.exp(-hr/p[3])
    return np.stack([trend(least_squares(lambda p:(trend(p)-y)[sel], [1.,0.,.002,2.],
                    bounds=([.9,-.01,-.1,.2],[1.1,.01,.1,25.])).x) for y in n.T],axis=1)


def photometry():
    # --- frozen inputs
    with open(os.path.join(RAW, "x1dints_compact", "x1dints_provenance.json"), encoding="utf-8") as f:
        xprov = json.load(f)
    ystr, ystp = xprov["extract1d_extrystr_extrystp_one_based"]
    lam_rows = np.load(os.path.join(RAW, "x1dints_compact", "x1d_wavelength_rows.npy"))
    wave_row = np.full(416, np.nan)
    wave_row[ystr - 1:ystp] = lam_rows                    # FITS one-based inclusive -> Python rows 7..394
    assert (ystr, ystp) == (8,395) and np.array_equal(wave_row[7:395],lam_rows)
    wave_row_v1 = np.full(416, np.nan)
    wave_row_v1[ystr:ystp + 1] = lam_rows                 # v1 convention (one row off), kept for the parity check
    disp = np.abs(np.gradient(lam_rows))

    wht = Table.read(os.path.join(RAW, "jw08739-o001_t001_miri_p750l-slitlessprism_whtlt.ecsv"), format="ascii.ecsv")
    bjd = np.array(wht["BJD_TDB"], float) + 2400000.5
    mjd_utc = np.array(wht["MJD_UTC"], float)
    wflux = np.array(wht["whitelight_flux"], float)
    rate_files = sorted(glob.glob(os.path.join(RAW, "rate_2d", "*04103_*_mirimage_rate.fits")), key=seg_key)
    bkg_files = sorted(glob.glob(os.path.join(RAW, "bkg_2d", "*_rate.fits")))
    assert len(rate_files) == 40 and len(bkg_files) == 5
    sci, dq, hr, ph, ph_conj, cuts = [], [], [], [], [], []
    cum = 0
    for fp in rate_files:
        with fits.open(fp, memmap=False) as h:
            n = int(h[0].header["INTEND"]) - int(h[0].header["INTSTART"]) + 1
            tm = float(np.median(bjd[cum:cum + n]))
            cuts.append((cum, cum + n))
            cum += n
            sci.append(np.array(h["SCI"].data, float))
            dq.append(np.array(h["DQ"].data, np.uint32))
            hr.append((tm - bjd[0]) * 24.0)
            ph.append(((tm - T0_MINLIGHT) / P_ORB + 0.5) % 1.0 - 0.5)
            ph_conj.append(((tm - T0_CONJ_OBERG) / P_ORB + 0.5) % 1.0 - 0.5)
    assert cum == bjd.size
    sci, dq, hr, ph, ph_conj = np.array(sci), np.array(dq), np.array(hr), np.array(ph), np.array(ph_conj)
    bk = np.array([np.array(fits.getdata(f, "SCI"), float) for f in bkg_files])
    med_bkg = finite_median_2d(bk, 0, 416)
    med_bkg = np.where(np.isfinite(med_bkg), med_bkg, 0.0)
    clean = np.where((dq & 1) == 0, sci, np.nan)
    sub = clean - med_bkg[None]
    med_sub = finite_median_2d(sub[OOT], 100, 396)

    print("[1] 2D extraction (primary columns 18-68, sensitivity 12-68)", flush=True)
    e18 = extract_2d(sub, clean, med_sub, 18)
    e12 = extract_2d(sub, clean, med_sub, 12)
    xA185, xB185 = float(e18["pA"](185)), float(e18["pB"](185))

    rows_12 = np.where((wave_row >= 11.4) & (wave_row <= 12.5))[0]
    bkg_prof = np.array([float(np.median(med_bkg[rows_12, x])) for x in range(10, 70)])
    sky_left_pipe = float(np.mean(bkg_prof[0:8]))      # x = 10..17
    sky_right_pipe = float(np.mean(bkg_prof[44:52]))   # x = 54..61
    starA_bkg = float(np.mean(bkg_prof[22:31]))        # x = 32..40
    coldiff = {x: float(np.median((clean[4, 150:250, x] - clean[10, 150:250, x])[np.isfinite(clean[4, 150:250, x] - clean[10, 150:250, x])])) for x in range(10, 69)}
    col1617 = 0.5 * (coldiff[16] + coldiff[17])
    colclean = float(np.median([coldiff[x] for x in list(range(18, 28)) + list(range(54, 68))]))
    cent = np.zeros(40)
    for s in range(40):
        xs = np.arange(31, 42)
        pr = np.array([float(np.median(sub[s, 320:380, x][np.isfinite(sub[s, 320:380, x])])) for x in xs])
        pr = np.maximum(0.0, pr - pr.min())
        cent[s] = float((xs * pr).sum() / pr.sum())
    cmed = float(np.median(cent[OOT]))

    # --- channel light curves
    FA = channel_lc(e18["A"], wave_row, extra=True)
    FA_v1 = channel_lc(e18["A"], wave_row_v1)
    lcs = {
        "A": FA[:, :NCH], "A_cols12": channel_lc(e12["A"], wave_row), "gauss": channel_lc(e18["gauss"], wave_row),
        "box3": channel_lc(e18["box3"], wave_row), "box4": channel_lc(e18["box4"], wave_row),
        "B": channel_lc(e18["B"], wave_row),
    }
    good = np.all(np.isfinite(e18["A"]), axis=0)
    skyL = np.zeros((40, NCH))
    skyR = np.zeros((40, NCH))
    for j in range(NCH):
        m = good & np.all(np.isfinite(e18["skyL"]), axis=0) & (wave_row >= EDGES[j]) & (wave_row < EDGES[j + 1])
        skyL[:, j] = 7.0 * e18["skyL"][:, m].sum(axis=1)
        skyR[:, j] = 7.0 * e18["skyR"][:, m].sum(axis=1)

    # --- detrending
    D = {}
    S = {}
    DD = {}
    for k in ["A", "A_cols12", "gauss", "box3", "box4", "B"]:
        D[k], S[k], DD[k] = detrend(lcs[k], hr, "exp")
    for mode in ["lin", "quad", "local"]:
        D[mode], S[mode], DD[mode] = detrend(lcs["A"], hr, mode)
    D["diff"], S["diff"], DD["diff"] = detrend(lcs["A"] / lcs["B"], hr, "exp")
    D["A_v1map"], S["A_v1map"], DD["A_v1map"] = detrend(FA_v1, hr, "exp")
    fA_med = np.median(lcs["A"][OOT], axis=0)
    for nm, sk in [("skyL", skyL), ("skyR", skyR)]:
        pseudo = 1.0 + (sk - np.median(sk[OOT], axis=0)) / fA_med
        D[nm], S[nm], DD[nm] = detrend(pseudo, hr, "exp")
    DA, sA = D["A"], S["A"]
    Dext, _, _ = detrend(FA, hr, "exp")

    # --- spectrum and replication
    T1, T2 = DA[[4, 5]].mean(0), DA[[37, 38]].mean(0)
    eT = sA / math.sqrt(2.0)
    J, eJ = DA[TR].mean(0), sA / 2.0
    r_corr = float(np.corrcoef(T1, T2)[0, 1])
    al = least_squares(lambda a: (T2 - a[0] * T1) / np.sqrt(eT ** 2 + (a[0] * eT) ** 2), [0.85])
    alpha, chi_al = float(al.x[0]), float(np.sum(al.fun ** 2))
    T1v, T2v = D["A_v1map"][[4, 5]].mean(0), D["A_v1map"][[37, 38]].mean(0)
    r_v1map = float(np.corrcoef(T1v, T2v)[0, 1])
    C_main, eC_main = contrast_stats(DA)
    C_T1 = float(contrast(T1))
    C_T2 = float(contrast(T2))
    C_v1, eC_v1 = contrast_stats(D["A_v1map"])
    pairs = np.array([0.5 * (DA[s] + DA[s + 1]) for s in range(10, 32, 2)])
    eC_pair = float(np.std(contrast(pairs), ddof=2) / math.sqrt(2.0))
    adj_diffs = {}
    for a_, b_ in [(16, 17), (20, 21), (24, 25)]:
        v = DA[:, a_] - DA[:, b_]
        adj_diffs[f"{MIDS[a_]:.3f}-{MIDS[b_]:.3f}"] = [r2(v[TR].mean(), 1), r2(np.std(v[OOT], ddof=4) / 2, 1)]

    methods = [("Empirical profile, exp + line (primary)", "A", 4), ("Include columns 12-17", "A_cols12", 4),
               ("Gaussian profile", "gauss", 4), ("Box half-width 3", "box3", 4), ("Box half-width 4", "box4", 4),
               ("Linear baseline (segs 10-32)", "lin", 2), ("Quadratic baseline (segs 10-32)", "quad", 3),
               ("Local linear windows", "local", 2), ("Differential A/B", "diff", 4)]
    method_rows = []
    from timing import timing
    for label, key, ddof in methods:
        c, e = contrast_stats(D[key], ddof=ddof)
        z = two_band(D[key])
        rr = float(np.corrcoef(D[key][[4, 5]].mean(0), D[key][[37, 38]].mean(0))[0, 1])
        lags = timing(z,hr,ph,np.arange(40),bjd,cuts)
        ratios = [z[i, 1] / z[i, 0] for i in range(2, 8) if z[i, 0] > 300]
        ratios2 = [z[i, 1] / z[i, 0] for i in range(34, 40) if z[i, 0] > 300]
        mono = bool(len(ratios)==6 and len(ratios2)==6 and np.all(np.diff(ratios) > 0) and np.all(np.diff(ratios2) > 0))
        method_rows.append({"method": label, "key": key, "timing": lags, "C_ppm": r2(c, 1), "C_err_ppm": r2(e, 1), "C_over_err": r2(c / e),
                            "r_T1_T2": r2(rr, 4), "lag_T1_min": r2(lags["native_T1"]),
                            "lag_T2_min": r2(lags["native_T2"]), "ratio_strictly_increasing_both": mono})
    controls = []
    for label, key in [("Companion B (row-matched, different passband)", "B"), ("Left sky x 18-25", "skyL"), ("Right sky x 58-66", "skyR")]:
        c, e = contrast_stats(D[key])
        controls.append({"control": label, "C_ppm": r2(c, 1), "C_err_ppm": r2(e, 1), "C_over_err": r2(c / e),
                         "blue_transit_ppm": r2(D[key][TR][:, BLUE].mean(), 1), "red_transit_ppm": r2(D[key][TR][:, RED].mean(), 1)})
    b_early = [r2(contrast(D["B"][s]), 1) for s in (2, 9, 10)]

    # --- covariance
    C1, shr1 = lw_cov(DA[OOT])
    CP, shrP = lw_cov(pairs, npar=2)
    CJ, CPJ, CT = C1 / 4.0, CP / 2.0, C1 / 2.0
    L_full, L_pair, L_T = chol_inv(CJ), chol_inv(CPJ), chol_inv(CT)
    pure = np.where(MIDS >= 6.75)[0]
    L_pure = chol_inv(CJ[np.ix_(pure, pure)])
    L_pure_pair = chol_inv(CPJ[np.ix_(pure, pure)])
    L_diag = np.diag(1.0 / eJ)
    Wsym = sym_white(CJ)
    corr = np.corrcoef(DA[OOT], rowvar=False)
    lag1 = np.array([np.corrcoef(DA[OOT][:-1, j], DA[OOT][1:, j])[0, 1] for j in range(NCH)])
    pair_infl = np.std(pairs, axis=0, ddof=2) / (sA / math.sqrt(2.0))

    # --- X1D comparison from the frozen integration table
    xF = np.load(os.path.join(RAW, "x1dints_compact", "x1dints_channel_flux.npy"))
    xseg = np.load(os.path.join(RAW, "x1dints_compact", "x1dints_segment_index.npy"))
    xbjd = np.load(os.path.join(RAW, "x1dints_compact", "x1dints_bjd_tdb.npy"))
    assert np.max(np.abs(xbjd - bjd)) < 1e-8
    x4 = np.nanmedian(xF[xseg == 4], axis=0)
    x10 = np.nanmedian(xF[xseg == 10], axis=0)
    x1d_cmp = []
    for j in range(NCH):
        dx = 1e6 * (1 - x4[j] / x10[j])
        d2 = 1e6 * (1 - FA[4, j] / FA[10, j])
        x1d_cmp.append({"lam_um": r2(MIDS[j], 3), "x1d_seg4_vs_seg10_ppm": r2(dx, 1), "empirical2d_seg4_vs_seg10_ppm": r2(d2, 1), "difference_ppm": r2(dx - d2, 1)})


    assert np.all(np.isfinite(DA))
    return locals()
