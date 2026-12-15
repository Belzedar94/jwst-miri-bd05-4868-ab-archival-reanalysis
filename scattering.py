"""Spherical and hollow particle efficiencies from the supplied v2 recurrence."""
from photometry import RAW, EDGES, MIDS, NCH, A_GRID, np, os, math
def load_nk(fp):
    lam, n, k = [], [], []
    wavn = False
    with open(fp, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            s = ln.strip()
            if s.startswith("#FORMAT=") and "WAVN" in s:
                wavn = True
                continue
            if not s or s[0] in "#!":
                continue
            p = s.split()
            if len(p) != 3:
                continue
            try:
                v0, nv, kv = float(p[0]), float(p[1]), float(p[2])
            except ValueError:
                continue
            if v0 <= 0 or not (math.isfinite(v0) and math.isfinite(nv) and math.isfinite(kv)):
                continue
            lam.append(1e4 / v0 if wavn else v0)
            n.append(nv)
            k.append(max(0.0, kv))
    lam, n, k = np.array(lam), np.array(n), np.array(k)
    o = np.argsort(lam, kind="stable")
    lam, n, k = lam[o], n[o], k[o]
    _, u = np.unique(lam, return_index=True)
    return lam[u], n[u], k[u]


def m_on_grid(fp, lam, anchor=None):
    l, n, k = load_nk(fp)
    no = np.interp(lam, l, n)
    ko = np.maximum(0.0, np.interp(lam, l, k))
    if anchor is not None and l[0] > lam[0]:
        la, na, ka = load_nk(anchor)
        lo = lam < l[0]
        no[lo] = np.interp(lam[lo], la, na) + (n[0] - np.interp(l[0], la, na))
        ko[lo] = np.maximum(0.0, np.interp(lam[lo], la, ka) + (k[0] - np.interp(l[0], la, ka)))
    return no + 1j * ko


def _d1_down(z, nmx):
    D = np.zeros((nmx + 1, z.size), dtype=np.complex128)
    for n in range(nmx - 1, 0, -1):
        rn = (n + 1.0) / z
        D[n] = rn - 1.0 / (D[n + 1] + rn)
    return D


def _nstop(v):
    return np.floor(v + 4.0 * np.cbrt(v) + 2.0).astype(int)


def mie_solid(x0, m0, moment=False):
    ns0 = _nstop(x0)
    o = np.argsort(-ns0, kind="stable")
    x, m, ns = x0[o], m0[o], ns0[o]
    N = int(ns[0])
    D = _d1_down(m * x, int(max(N, int(np.floor(np.max(np.abs(m * x)))))) + 64)
    p0, p1, c0, c1 = np.cos(x), np.sin(x), -np.sin(x), np.cos(x)
    x1 = p1 - 1j * c1
    se, ss = np.zeros(x.size), np.zeros(x.size)
    asym = np.zeros_like(ss)
    ap, bp = np.zeros(len(ss),complex), np.zeros(len(ss),complex)
    for n in range(1, N + 1):
        k = int(np.count_nonzero(ns >= n))
        xs, ms = x[:k], m[:k]
        p0, p1, c0, c1, x1 = p0[:k], p1[:k], c0[:k], c1[:k], x1[:k]
        p = (2 * n - 1) * p1 / xs - p0
        c = (2 * n - 1) * c1 / xs - c0
        xi = p - 1j * c
        tA = D[n, :k] / ms + n / xs
        tB = ms * D[n, :k] + n / xs
        an = (tA * p - p1) / (tA * xi - x1)
        bn = (tB * p - p1) / (tB * xi - x1)
        if moment:
            asym[:k] += ((n*n-1.)/n*(ap[:k]*an.conj()+bp[:k]*bn.conj()).real+
                         (2*n+1.)/(n*(n+1))*(an*bn.conj()).real)
            ap, bp = an, bn
        se[:k] += (2 * n + 1) * np.real(an + bn)
        ss[:k] += (2 * n + 1) * (np.abs(an) ** 2 + np.abs(bn) ** 2)
        p0, p1, c0, c1, x1 = p1, p, c1, c, xi
    qe, qs = np.empty(x.size), np.empty(x.size)
    qe[o], qs[o] = 2.0 / x ** 2 * se, 2.0 / x ** 2 * ss
    if moment:
        gqs = np.empty_like(qe)
        gqs[o] = 4.*asym/x**2
        assert np.all(np.abs(gqs) < qs+1.e-10)
        return qe, qs, gqs
    return qe, qs


def coated(xa, ya, ma, moment=False):
    ns0 = _nstop(ya)
    o = np.argsort(-ns0, kind="stable")
    x, y, mm, ns = xa[o], ya[o], ma[o], ns0[o]
    N = int(ns[0])
    nmx = int(max(N, int(np.floor(np.max(np.maximum(np.abs(x), np.abs(mm * y))))))) + 64
    D11, D12x, D12y = _d1_down(x + 0j, nmx), _d1_down(mm * x, nmx), _d1_down(mm * y, nmx)
    zx, zy = mm * x, mm * y
    D3x = np.full(y.size, 1j, dtype=np.complex128)
    D3y = np.full(y.size, 1j, dtype=np.complex128)
    Cn = ((np.exp(2j * zx) - 1.0) / (np.exp(2j * zy) - 1.0)) * np.exp(2j * (zy - zx))
    p0, p1, c0, c1 = np.cos(y), np.sin(y), -np.sin(y), np.cos(y)
    x1 = p1 - 1j * c1
    se, ss = np.zeros(y.size), np.zeros(y.size)
    asym = np.zeros_like(ss)
    ap, bp = np.zeros(len(ss),complex), np.zeros(len(ss),complex)
    for n in range(1, N + 1):
        k = int(np.count_nonzero(ns >= n))
        ys, a2x, a2y, ms = y[:k], zx[:k], zy[:k], mm[:k]
        D3x, D3y, Cn = D3x[:k], D3y[:k], Cn[:k]
        p0, p1, c0, c1, x1 = p0[:k], p1[:k], c0[:k], c1[:k], x1[:k]
        d11, d2x, d2y = D11[n, :k], D12x[n, :k], D12y[n, :k]
        D3x = -n / a2x + 1.0 / (n / a2x - D3x)
        D3y = -n / a2y + 1.0 / (n / a2y - D3y)
        Cn = Cn * ((d2y + n / a2y) / (d2x + n / a2x)) * ((D3x + n / a2x) / (D3y + n / a2y))
        At = (ms * d11 - d2x) / (ms * d11 - D3x)
        Bt = (d11 - ms * d2x) / (d11 - ms * D3x)
        DA = (d2y - At * Cn * D3y) / (1.0 - At * Cn)
        DB = (d2y - Bt * Cn * D3y) / (1.0 - Bt * Cn)
        p = (2 * n - 1) * p1 / ys - p0
        c = (2 * n - 1) * c1 / ys - c0
        xi = p - 1j * c
        tA = DA / ms + n / ys
        tB = ms * DB + n / ys
        an = (tA * p - p1) / (tA * xi - x1)
        bn = (tB * p - p1) / (tB * xi - x1)
        if moment:
            asym[:k] += ((n*n-1.)/n*(ap[:k]*an.conj()+bp[:k]*bn.conj()).real+
                         (2*n+1.)/(n*(n+1))*(an*bn.conj()).real)
            ap, bp = an, bn
        se[:k] += (2 * n + 1) * np.real(an + bn)
        ss[:k] += (2 * n + 1) * (np.abs(an) ** 2 + np.abs(bn) ** 2)
        p0, p1, c0, c1, x1 = p1, p, c1, c, xi
    qe, qs = np.empty(y.size), np.empty(y.size)
    qe[o], qs[o] = 2.0 / y ** 2 * se, 2.0 / y ** 2 * ss
    if moment:
        gqs = np.empty_like(qe)
        gqs[o] = 4.*asym/y**2
        assert np.all(np.abs(gqs) < qs+1.e-10)
        return qe, qs, gqs
    return qe, qs


def dhs(m, lam, fmax, nf=5):
    if nf < 0:
        nodes, weights = np.polynomial.legendre.leggauss(-nf)
        fv = (1 + nodes) * fmax/2
        weights = weights/2
    else:
        fv = np.linspace(0.0, fmax, nf) if fmax > 0 else np.array([0.0])
        weights = np.ones(len(fv))/len(fv)
    Ke, Ka = np.zeros((A_GRID.size, lam.size)), np.zeros((A_GRID.size, lam.size))
    Kdisk = np.zeros_like(Ke)
    for i, a in enumerate(A_GRID):
        vol = 4.0 / 3.0 * math.pi * a ** 3
        se, sa = np.zeros(lam.size), np.zeros(lam.size)
        for f, wt in zip(fv, weights):
            b = a / (1.0 - f) ** (1.0 / 3.0)
            y = 2.0 * math.pi * b / lam
            if f <= 0:
                qe, qs, ag = mie_solid(y, m, True)
            else:
                qe, qs, ag = coated(2.0 * math.pi * b * f ** (1.0 / 3.0) / lam, y, m, True)
            # Single-scattering, uniform finite disk. Approximate the phase function
            # by Henyey-Greenstein with first angular moment from the Mie coefficients.
            kappa=np.sqrt(1.-1./6.4**2)
            gg=ag/qs
            z=np.sqrt(1.+gg**2-2.*gg*kappa)
            fraction=(1.+gg)*(1.-kappa)/(z*(z+1.-gg))
            assert np.all((fraction>=0.)&(fraction<=1.))
            Kdisk[i]+=wt*math.pi*b*b*(qe-fraction*qs)/vol
            se += wt * math.pi * b * b * qe
            sa += wt * math.pi * b * b * (qe - qs)
        Ke[i], Ka[i] = se / vol, sa / vol
    assert np.all(np.isfinite(Ke+Ka)) and np.min(Ka)>-1e-8 and np.min(Ke)>0
    return Ke, np.maximum(Ka,0.), Kdisk


def species_library():
    ar = os.path.join(RAW, "optical_constants", "aria_zeidler")
    op = os.path.join(RAW, "optical_constants", "optool")
    lx = os.path.join(RAW, "optical_constants", "lxmie")
    zanch = [os.path.join(ar, f"olivine_low-Fe_{a}_Zeidler_2011.ri") for a in "ZYX"]   # reproduce the documented short-wave splice, also test without blue channels
    en_anch = [os.path.join(op, f"pyr-c-mg96-{a}-Jaeger1998.lnk") for a in "xyz"]
    lib = {}
    for T in (300, 551, 738, 928):
        lib[f"Z{T}"] = ([os.path.join(ar, f"olivine_low-Fe_{T}K_{a}_Zeidler_2015.ri") for a in "XYZ"], zanch,
                        "San Carlos olivine Mg1.72Fe0.21SiO4, Zeidler+2015, " + str(T) + " K", "crystalline olivine (Z)")
    lib["Fo95"] = ([os.path.join(op, f"ol-c-mg95-{a}-Fabian2001.lnk") for a in "xyz"], None, "Crystalline olivine Mg1.9Fe0.1, Fabian+2001", "crystalline olivine (other)")
    lib["Fo100"] = ([os.path.join(op, f"ol-c-mg100-{a}-Suto2006.lnk") for a in "xyz"], None, "Forsterite, Suto+2006", "crystalline olivine (other)")
    lib["Fayalite"] = ([os.path.join(op, f"ol-c-mg00-{a}-Fabian2001.lnk") for a in "xyz"], None, "Fayalite, Fabian+2001", "crystalline olivine (other)")
    lib["SiC"] = ([os.path.join(op, "sic-Draine1993.lnk")], None, "SiC, Draine 1993", "non-olivine")
    lib["MgO"] = ([os.path.join(lx, "MgO.dat")], None, "MgO, Roessler and Huffman 1981", "non-olivine")
    lib["Corundum"] = ([os.path.join(ar, f"corundum_928K_{a}_Zeidler_2013.ri") for a in "EO"], [os.path.join(op, "cor-c-Koike1995.lnk")] * 2, "Corundum 928 K, Zeidler+2013", "non-olivine")
    lib["AmOlivine"] = ([os.path.join(op, "ol-mg50-Dorschner1995.lnk")], None, "Amorphous olivine Mg0.5, Dorschner+1995", "non-olivine")
    lib["AmPyroxene"] = ([os.path.join(op, "pyr-mg100-Dorschner1995.lnk")], None, "Amorphous pyroxene Mg1.0, Dorschner+1995", "non-olivine")
    lib["Spinel"] = ([os.path.join(ar, "spinel_928K_Zeidler_2013.ri")], [os.path.join(lx, "MgAl2O4.dat")], "Spinel 928 K, Zeidler+2013", "non-olivine")
    lib["Enstatite"] = ([os.path.join(ar, f"ortho-enstatite_928K_{a}_Zeidler_2015.ri") for a in "XYZ"], en_anch, "Ortho-enstatite 928 K, Zeidler+2015", "non-olivine")
    lib["Quartz"] = ([os.path.join(ar, f"quartz_928K_{a}_Zeidler_2013.ri") for a in "EO"], [os.path.join(op, "sio2-Kitamura2007.lnk")] * 2, "Quartz 928 K, Zeidler+2013", "non-olivine")
    lib["Fe"] = ([os.path.join(op, "fe-c-Henning1996.lnk")], None, "Metallic iron, Henning+1996", "non-olivine")
    return lib


def build_kernels(lam):
    lib = species_library()
    K = {}
    for name, (fps, anch, _, _) in lib.items():
        fmaxes = (0.0, 0.6, 0.8) if name == "Z738" else (0.6, 0.8)
        print("Kernel", name, flush=True)
        for fm in fmaxes:
            Ke = np.zeros((A_GRID.size, lam.size))
            Ka = np.zeros((A_GRID.size, lam.size))
            Ks = np.zeros_like(Ka)
            for j, fp in enumerate(fps):
                m = m_on_grid(fp, lam, None if anch is None else anch[j])
                e, a, d = dhs(m, lam, fm)
                Ke += e
                Ka += a
                Ks += d
            K[f"{name}_{int(round(fm * 10))}"] = (Ke / len(fps), Ka / len(fps), Ks / len(fps))
    return K, lib


def response_matrix(lam, wave_row, row_w, scale_R=1.0):
    """Channel response: count-weighted sum over detector rows of a Gaussian line spread with FWHM lambda/R,
    R = 40, 100, 160 at 5.0, 7.5, 10 um (held at 160 longward), integrated on the fine model grid."""
    M = np.zeros((NCH, lam.size))
    dl = lam[1] - lam[0]
    for j in range(NCH):
        rows = np.where((wave_row >= EDGES[j]) & (wave_row < EDGES[j + 1]) & np.isfinite(row_w))[0]
        acc = np.zeros(lam.size)
        wsum = 0.0
        for r in rows:
            lr = wave_row[r]
            R = scale_R * float(np.interp(lr, [5.0, 7.5, 10.0], [40.0, 100.0, 160.0]))
            s = lr / R / 2.354820045
            g = np.exp(-0.5 * ((lam - lr) / s) ** 2)
            g /= g.sum() * dl
            acc += row_w[r] * g * dl
            wsum += row_w[r]
        M[j] = acc / wsum
    return M


