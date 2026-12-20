# ==============================================================================
# Phy-Lab UV-Vis Optical Analyzer  -  V2.0
# phy-lab.com
#
# What it does
#   1. Reads a transmittance (and, if present, reflectance) spectrum from a text file
#      (.txt .csv .dat, any delimiter, %, fraction or absorbance; nm, µm or cm⁻¹).
#   2. Finds the points where the detector is saturated and leaves them out.
#   3. Absorption: α·d from T (and R when given), with an optional zero in the transparent region;
#      α itself needs the film thickness d.
#   4. Optical band gap Eg from a Tauc plot (direct / indirect, allowed / forbidden), fit window found
#      automatically on the straight, steep part of the edge or set by hand; uncertainty from the fit.
#   5. Urbach energy Eu from the exponential tail just below the edge (also automatic or by hand),
#      with checks that the window really is a tail.
#   6. With R and d: refractive index n (single-surface formula, transparent region only), extinction
#      coefficient k, dielectric function ε1, ε2 and optical conductivity σ in S/cm (SI).
#   7. Exports a branded PDF report (English or Arabic), figures and CSV tables.
#
# Units used everywhere:  λ in nm  ·  E in eV  ·  d in nm  ·  α in cm⁻¹  ·  σ in S/cm
# ==============================================================================

import io, os, re, math, datetime, tempfile
import numpy as np
from scipy import stats

VERSION = "2.0"

HC_EVNM = 1239.841984            # h·c in eV·nm
EPS0 = 8.8541878128e-12          # F/m
C_MS = 2.99792458e8              # m/s
TRANSITIONS = {                  # Tauc exponent m in (α·hν)^m = B (hν − Eg)
    "direct": 2.0, "indirect": 0.5, "direct-forbidden": 2.0 / 3.0, "indirect-forbidden": 1.0 / 3.0}
SAT_ABSORBANCE = 3.5             # A = −log10 T above this is treated as outside the reliable range
TAUC_MIN_R2 = 0.995
URBACH_MIN_R2 = 0.99


# ================================================================= reading ===
class Spectrum:
    """λ (nm, sorted so that E rises), T and R as fractions (R may be None)."""

    def __init__(self, name, wl, T, R=None, notes=None):
        o = np.argsort(-np.asarray(wl, float))                     # long λ first → E rising
        self.name = name
        self.wl = np.asarray(wl, float)[o]
        self.T = np.asarray(T, float)[o]
        self.R = None if R is None else np.asarray(R, float)[o]
        self.notes = list(notes or [])
        self.source = ""
        self.thickness_nm = None
        self.published = []          # [dict(param, value, unc, label, ref)] values to compare with

    @property
    def E(self):
        return HC_EVNM / self.wl


_NUM = re.compile(r"^[+-]?(\d+[.,]?\d*|[.,]\d+)([eE][+-]?\d+)?$")


def _is_num(tok):
    return bool(_NUM.match(tok.strip()))


def _split(line):
    line = line.strip()
    if "\t" in line:
        parts = line.split("\t")
    elif ";" in line:
        parts = line.split(";")
    elif "," in line and not re.search(r"\d,\d+\s+\d", line):
        parts = line.split(",")
    else:
        parts = line.split()
    return [p.strip() for p in parts]


def _role(tok):
    """Column role from a header token: wl, R, T, A or None. Whole-word matching only."""
    t = tok.lower()
    t = re.sub(r"\(.*?\)|\[.*?\]", " ", t).replace("%", " ").strip()
    words = re.findall(r"[a-zλ]+", t)
    if not words:
        return None
    w0 = words[0]
    if w0 in ("wavelength", "wave", "lambda", "λ", "wl", "nm") or t.startswith("wavelength") or w0 == "energy":
        return "wl" if w0 != "energy" else "E"
    if w0 in ("r", "rs", "ref", "refl", "reflectance", "reflectivity") or w0.startswith("reflect"):
        return "R"
    if w0 in ("t", "tr", "trans", "transmittance", "transmission") or w0.startswith("transmi"):
        return "T"
    if w0 in ("a", "abs", "absorbance", "od") or w0.startswith("absorb"):
        return "A"
    return None


def read_spectrum(name, content, wl_unit=None):
    """Text spectrum → Spectrum. content: bytes or str."""
    if isinstance(content, bytes):
        for enc in ("utf-8-sig", "utf-16", "latin-1"):
            try:
                text = content.decode(enc); break
            except UnicodeDecodeError:
                continue
    else:
        text = content
    header, rows = None, []
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = _split(line)
        nums = [p for p in parts if p != ""]
        if len(nums) >= 2 and all(_is_num(p) for p in nums):
            rows.append([float(p.replace(",", ".")) for p in nums])
        elif not rows:
            header = parts
    if len(rows) < 10:
        raise ValueError(f"{name}: fewer than 10 numeric rows; expected columns of wavelength, T (and R)")
    ncol = min(len(r) for r in rows)
    data = np.array([r[:ncol] for r in rows], float)
    notes = []

    # ---- column roles
    roles = {}
    if header:
        h = [p for p in header]
        if len(h) == ncol + 1 and h[0] == "":
            h = h[1:]
        if len(h) == ncol - 1:                         # first column (λ) has no name, e.g. "\tR\tT"
            h = [""] + h
        if len(h) == ncol:
            for i, tok in enumerate(h):
                r = _role(tok)
                if r and r not in roles:
                    roles[r] = i
    if "wl" not in roles and "E" not in roles:
        roles["wl"] = 0
    x_col = roles.get("wl", roles.get("E"))
    others = [i for i in range(ncol) if i != x_col]
    if "T" not in roles and "A" not in roles:
        if len(others) >= 2:
            # no names: the transmittance is the larger of the two in the transparent (long-λ) part
            x = data[:, x_col]; tail = x >= np.percentile(x, 70)
            a, b = others[0], others[1]
            if np.median(data[tail, a]) >= np.median(data[tail, b]):
                roles["T"], roles["R"] = a, b
            else:
                roles["T"], roles["R"] = b, a
            notes.append("columns without names: T and R told apart by their values in the transparent region")
        elif len(others) == 1:
            v = data[:, others[0]]
            roles["A" if v.max() > 1.5 and v.max() < 10 else "T"] = others[0]
            notes.append("one data column without a name: read as " + ("absorbance" if "A" in roles else "transmittance"))
    elif "R" not in roles:
        rest = [i for i in others if i not in roles.values()]
        if rest and "T" in roles:
            roles["R"] = rest[0]
            notes.append("reflectance taken from the unnamed remaining column")

    # ---- x axis and its unit
    x = data[:, x_col].copy()
    if "E" in roles and "wl" not in roles:
        wl = HC_EVNM / x; notes.append("x axis: photon energy (eV) converted to wavelength")
    else:
        unit = (wl_unit or "").lower()
        if not unit:
            unit = "um" if x.max() < 10 else ("cm-1" if x.min() > 3000 else "nm")
            if unit != "nm":
                notes.append(f"wavelength unit guessed: {unit} (range {x.min():g}–{x.max():g})")
        wl = x * 1000 if unit in ("um", "µm") else (1e7 / x if unit in ("cm-1", "1/cm") else x)
    if wl.min() <= 0:
        raise ValueError(f"{name}: wavelengths must be positive")

    def frac(col, what):
        v = data[:, col].astype(float)
        if np.nanmax(v) > 1.5:
            notes.append(f"{what} in percent, converted to a fraction")
            return v / 100.0
        return v

    R = frac(roles["R"], "R") if "R" in roles else None
    if "T" in roles:
        T = frac(roles["T"], "T")
    else:
        A = data[:, roles["A"]]
        T = 10.0 ** (-A); notes.append("absorbance column converted to T = 10^−A")
    notes.insert(0, f"{len(wl)} points, {wl.min():g}–{wl.max():g} nm"
                 + (", T and R" if R is not None else ", T only (no reflectance)"))
    return Spectrum(name, wl, T, R, notes)


# ================================================================ physics ===
def saturation_mask(T, a_max=SAT_ABSORBANCE):
    """True where the transmittance is at the detector floor (flat plateau at the minimum)
    or where the absorbance exceeds a_max."""
    T = np.asarray(T, float)
    bad = ~np.isfinite(T) | (T <= 0) | (T < 10.0 ** (-a_max))
    tmin = np.nanmin(T[T > 0]) if np.any(T > 0) else 0
    plateau = (T <= tmin * 1.5) & (T < 0.01)
    if plateau.sum() >= 3:
        bad |= plateau
    return bad


def absorption(spec, method="auto", baseline="transparent", sat=None):
    """α·d (dimensionless) and its processing record.
    method: 'r-corrected'  αd = ln[(1−R)²/T]   (default when R is present)
            't-only'       αd = −ln T          (default without R; reflection counted as absorption)
    baseline: 'transparent' subtracts the median αd of the longest-wavelength fifth of the spectrum,
              where a wide-gap film absorbs nothing (removes reflection and substrate losses that the
              formula leaves); 'none' keeps it."""
    T = spec.T.copy(); R = spec.R
    sat = saturation_mask(T) if sat is None else sat
    if method == "auto":
        method = "r-corrected" if R is not None else "t-only"
    with np.errstate(divide="ignore", invalid="ignore"):
        if method == "r-corrected":
            if R is None:
                raise ValueError("r-corrected absorption needs a reflectance column")
            ad = np.log(np.clip(1 - R, 1e-6, None) ** 2 / T)
        else:
            ad = -np.log(T)
    ad[sat] = np.nan
    steps = [f"absorption: {method}"]
    good = np.isfinite(ad)
    n_tr = max(10, good.sum() // 5)
    tr = np.zeros_like(good)
    tr[np.nonzero(good)[0][:n_tr]] = True                      # longest wavelengths (E sorted rising)
    level = float(np.nanmedian(ad[tr])); noise = float(np.nanstd(ad[tr]))
    info = dict(method=method, baseline=baseline, level=level, noise=noise,
                tr_range=(float(spec.wl[tr].min()), float(spec.wl[tr].max())), sat=sat)
    if baseline == "transparent":
        ad = ad - level
        steps.append(f"baseline: αd = {level:+.4f} in {info['tr_range'][0]:.0f}–{info['tr_range'][1]:.0f} nm subtracted")
    else:
        steps.append(f"baseline: none (αd = {level:+.4f} in the transparent region)")
    if sat.any():
        steps.append(f"{int(sat.sum())} saturated points left out (λ ≤ {spec.wl[sat].max():.0f} nm)")
    return ad, steps, info


def _linfit(x, y):
    """Least squares y = a x + b with covariance."""
    (a, b), cov = np.polyfit(x, y, 1, cov="unscaled") if len(x) > 2 else (np.polyfit(x, y, 1), np.zeros((2, 2)))
    res = y - (a * x + b)
    dof = max(len(x) - 2, 1)
    s2 = float(res @ res / dof)
    cov = np.asarray(cov) * s2
    ss = float(((y - y.mean()) ** 2).sum())
    r2 = (1 - float(res @ res) / ss if ss > 0 else 0.0) if len(x) > 2 else float("nan")
    return float(a), float(b), cov, r2


def tauc_fit(E, ad, transition="direct", window=None, valid=None):
    """Eg from (αd·E)^m vs E. The scale (thickness) does not change Eg.
    Automatic window: start at the steepest point of the edge and grow it while R² ≥ TAUC_MIN_R2."""
    m = TRANSITIONS[transition]
    ok = np.isfinite(ad) & (ad > 0) if valid is None else valid & np.isfinite(ad) & (ad > 0)
    x = E[ok]; y = (ad[ok] * x) ** m
    out = dict(transition=transition, m=m, x=x, y=y, auto=window is None)
    if len(x) < 6:
        out.update(ok=False, note="too few valid points for a Tauc fit"); return out
    if window is None:
        # candidate windows: contiguous, 0.08–0.6 eV wide, ≥ 5 points, rising, R² ≥ TAUC_MIN_R2,
        # starting above 3 % of the highest Tauc value. Keep the one that starts lowest in energy
        # (the onset of the edge), and among those the widest.
        top = y.max(); n = len(x); best = None
        for i in range(n):
            if y[i] < 0.03 * top:
                continue
            j = i + 4
            last = None
            while j < n and x[j] - x[i] <= 0.6:
                if x[j] - x[i] >= 0.08:
                    a_, b_, _, r2 = _linfit(x[i:j + 1], y[i:j + 1])
                    if a_ > 0 and r2 >= TAUC_MIN_R2 and -b_ / a_ <= x[i]:
                        last = j
                j += 1
            if last is not None:
                best = (i, last); break
        if best is None:                     # no window straight enough: take the straightest one, flagged
            cand = []
            for i in range(n):
                if y[i] < 0.03 * top:
                    continue
                for j in range(i + 4, n):
                    if x[j] - x[i] > 0.4:
                        break
                    if x[j] - x[i] >= 0.08:
                        a_, b_, _, r2 = _linfit(x[i:j + 1], y[i:j + 1])
                        if a_ > 0 and -b_ / a_ <= x[i]:
                            cand.append((r2, i, j))
            if not cand:
                out.update(ok=False, note="no straight part found on the absorption edge; set the Tauc window by hand")
                return out
            r2, i, j = max(cand)
            best = (i, j)
            out["fallback"] = True
        lo, hi = best[0], best[1] + 1
        sel = np.zeros(len(x), bool); sel[lo:hi] = True
    else:
        sel = (x >= window[0]) & (x <= window[1])
    if sel.sum() < 3:
        out.update(ok=False, note="fewer than 3 points in the Tauc window"); return out
    a, b, cov, r2 = _linfit(x[sel], y[sel])
    if a <= 0:
        out.update(ok=False, note="the Tauc window does not rise; move it onto the absorption edge"); return out
    Eg = -b / a
    J = np.array([b / a ** 2, -1 / a])
    sEg = float(math.sqrt(max(J @ cov @ J, 0)))
    w = (float(x[sel].min()), float(x[sel].max()))
    notes = []
    if out.get("fallback"):
        notes.append("no part of the edge is straight enough; Eg comes from the straightest window and is approximate")
    if Eg > w[0]:
        notes.append("Eg lies inside the fit window: the window is not on the straight part of the edge")
    if r2 < TAUC_MIN_R2:
        notes.append(f"Tauc fit R² = {r2:.3f}: the window is not straight")
    out.update(ok=True, Eg=float(Eg), sEg=sEg, slope=a, intercept=b, r2=r2, window=w, sel=sel, n=int(sel.sum()),
               notes=notes)
    return out


def urbach_fit(E, ad, tauc, window=None, noise=0.0, valid=None):
    """Eu from ln(αd) vs E in the tail just below the Tauc window (thickness does not change Eu).
    Automatic: windows 0.10–0.45 eV wide that end within 0.25 eV below the Tauc window, αd above
    10× the transparent-region noise; the straightest one is kept."""
    ok = np.isfinite(ad) & (ad > 0) if valid is None else valid & np.isfinite(ad) & (ad > 0)
    x = E[ok]; y = np.log(ad[ok])
    out = dict(x=x, y=y, auto=window is None)
    floor = max(5 * noise, 0.002)
    if window is None:
        if not tauc.get("ok"):
            out.update(ok=False, note="no Tauc window to place the Urbach tail below"); return out
        # below the straight Tauc window; if the edge is cut by saturation (no straight Tauc part),
        # the measured edge itself is the tail, so the whole measured edge may be used
        top = tauc["window"][1] if tauc.get("fallback") else tauc["window"][0]
        use = np.nonzero((x <= top + 1e-9) & (ad[ok] > floor))[0]
        # straight windows (R² ≥ URBACH_MIN_R2) 0.08–0.45 eV wide; the tail is the one closest to the
        # edge (highest upper end), widest among those. Lower, flatter straight parts are defect bands.
        best = None; straightest = None
        for i in use:
            for j in use:
                if j <= i + 3:
                    continue
                if not (0.08 <= x[j] - x[i] <= 0.45):
                    continue
                if np.any(np.diff(use[(use >= i) & (use <= j)]) != 1):
                    continue
                a_, _, _, r2 = _linfit(x[i:j + 1], y[i:j + 1])
                if a_ <= 0:
                    continue
                if straightest is None or r2 > straightest[0]:
                    straightest = (r2, i, j)
                if r2 >= URBACH_MIN_R2:
                    key = (round(x[j], 6), x[j] - x[i])
                    if best is None or key > best[0]:
                        best = (key, i, j)
        if best is None:
            best = straightest
        if best is None:
            out.update(ok=False, note="no exponential tail found below the edge"); return out
        sel = np.zeros(len(x), bool); sel[best[1]:best[2] + 1] = True
    else:
        sel = (x >= window[0]) & (x <= window[1])
    if sel.sum() < 3:
        out.update(ok=False, note="fewer than 3 points in the Urbach window"); return out
    a, b, cov, r2 = _linfit(x[sel], y[sel])
    if a <= 0:
        out.update(ok=False, note="ln(α) does not rise in the Urbach window; it is not an absorption tail")
        return out
    Eu = 1 / a; sEu = float(math.sqrt(max(cov[0, 0], 0))) / a ** 2
    w = (float(x[sel].min()), float(x[sel].max()))
    notes = []
    Eg = tauc.get("Eg") if tauc.get("ok") else None
    if tauc.get("ok") and not tauc.get("fallback") and w[1] > tauc["window"][0] + 0.02:
        notes.append("the Urbach window overlaps the Tauc window; the tail lies below the straight part of the edge")
    if Eu > 0.5 or (Eg and Eu > Eg / 4):
        notes.append(f"Eu = {Eu * 1000:.0f} meV is too large for an Urbach tail; the window is probably on the "
                     "transparent region or a defect band")
    if np.nanmin(ad[ok][sel]) < 10 * max(noise, 1e-4):
        notes.append("part of the Urbach window is close to the noise of the transparent region")
    if r2 < URBACH_MIN_R2:
        notes.append(f"Urbach fit R² = {r2:.3f}: ln(α) is not straight in this window")
    out.update(ok=True, Eu=float(Eu), sEu=float(sEu), slope=a, intercept=b, r2=r2, window=w, sel=sel,
               n=int(sel.sum()), notes=notes)
    return out


def _fres(a, b):
    return ((a - b) / (a + b)) ** 2


def _stack(Ri, x, Rb, Tb):
    den = 1 - Ri * Rb * x ** 2
    return Ri + (1 - Ri) ** 2 * x ** 2 * Rb / den, (1 - Ri) * x * Tb / den


def film_on_substrate_R(nf, ns):
    """Total reflectance of air | transparent film (nf) | thick substrate (ns) | air, incoherent."""
    R3 = _fres(ns, 1.0)
    Rb, Tb = _stack(_fres(nf, ns), 1.0, R3, 1 - R3)
    return _stack(_fres(1.0, nf), 1.0, Rb, Tb)[0]


def n_from_R(R, model="film-on-substrate", n_sub=1.46):
    """Refractive index from the measured reflectance in the transparent region.
    single-surface:     R of one air|film surface  →  n = X + √(X² − 1),  X = (1+R)/(1−R)
    film-on-substrate:  R of the whole film + substrate (both faces of the substrate included),
                        solved for n ≥ n_sub. Where R is below the bare substrate no such n exists."""
    from scipy.optimize import brentq
    R = np.asarray(R, float)
    if model == "single-surface":
        X = (1 + R) / (1 - R)
        return X + np.sqrt(np.clip(X ** 2 - 1, 0, None))
    out = np.full(R.shape, np.nan)
    r0 = film_on_substrate_R(n_sub, n_sub); r_hi = film_on_substrate_R(6.0, n_sub)
    for i, r in enumerate(R):
        if np.isfinite(r) and r0 < r < r_hi:
            out[i] = brentq(lambda nf: film_on_substrate_R(nf, n_sub) - r, n_sub, 6.0)
    return out


def optical_constants(spec, ad, thickness_nm=None, edge_eV=None, n_model="film-on-substrate", n_sub=1.46):
    """n from R (transparent region only; film-on-substrate or single-surface), k, ε1, ε2, σ (S/cm)."""
    out = dict(wl=spec.wl, E=spec.E)
    d_cm = thickness_nm * 1e-7 if thickness_nm else None
    alpha = ad / d_cm if d_cm else None
    out["alpha"] = alpha
    k = alpha * spec.wl * 1e-7 / (4 * math.pi) if alpha is not None else None
    out["k"] = k
    notes = []
    out["n_model"] = n_model
    if spec.R is not None and n_model != "none":
        transparent = np.ones(len(spec.wl), bool)
        if edge_eV:
            transparent = spec.E < edge_eV - 0.3                    # well below the absorption edge
        R = np.where(transparent, np.clip(spec.R, 1e-4, 0.999), np.nan)
        n = n_from_R(R, n_model, n_sub)
        out["n"] = n
        if n_model == "film-on-substrate":
            r0 = film_on_substrate_R(n_sub, n_sub)
            below = transparent & (spec.R <= r0)
            if below.sum() > 0.2 * transparent.sum():
                notes.append(f"R is below the bare substrate ({r0 * 100:.1f} % for n = {n_sub:g}) at "
                             f"{100 * below.sum() / transparent.sum():.0f} % of the transparent wavelengths: "
                             "there n cannot be found from R (film index below the substrate, a different substrate, "
                             "or R not measured as total reflectance)")
        tr = np.isfinite(n)
        if tr.sum() > 10:
            sl = stats.linregress(spec.wl[tr], n[tr]).slope * 100      # change per 100 nm
            out["dn_100nm"] = float(sl)
            if sl > 0.01:
                notes.append(f"n from R rises with wavelength ({sl:+.3f} per 100 nm) in the transparent region, "
                             "the opposite of normal dispersion: the measured R probably includes the substrate "
                             "or back surface, so n from R is not reliable for this sample")
    else:
        out["n"] = None
    if out["n"] is not None and k is not None and np.isfinite(out["n"]).any():
        n = np.where(np.isfinite(out["n"]), out["n"], np.nanmedian(out["n"]))
        if not np.isfinite(out["n"]).all():
            notes.append(f"near and above the edge n is held at its transparent-region value "
                         f"({np.nanmedian(out['n']):.3f}) for ε and σ")
        out["eps1"] = n ** 2 - k ** 2
        out["eps2"] = 2 * n * k
        omega = 2 * math.pi * C_MS / (spec.wl * 1e-9)
        out["sigma"] = EPS0 * omega * out["eps2"] / 100.0           # S/m → S/cm
    else:
        out["eps1"] = out["eps2"] = out["sigma"] = None
    out["notes"] = notes
    return out


def empirical_n(Eg):
    """Refractive index estimated from the gap by common empirical relations (indicative only)."""
    if not Eg or Eg <= 0:
        return {}
    return {"Moss": (95.0 / Eg) ** 0.25,
            "Ravindra": 4.084 - 0.62 * Eg,
            "Hervé–Vandamme": math.sqrt(1 + (13.6 / (Eg + 3.4)) ** 2)}


# =============================================================== analysis ===
DEFAULTS = dict(transition="direct", absorption="auto", baseline="transparent", thickness_nm=None,
                n_model="film-on-substrate", n_substrate=1.46,
                tauc_window=None, urbach_window=None, sat_absorbance=SAT_ABSORBANCE, substrate="unknown")
SUBSTRATES = ("unknown", "soda-lime", "quartz", "none")   # none = free-standing sample
GLASS_EDGE_EV = 3.7      # ordinary (soda-lime) glass absorbs strongly above about this energy (λ < ~335 nm)


def analyze(spec, **opts):
    o = {**DEFAULTS, **opts}
    d_nm = o["thickness_nm"] or spec.thickness_nm
    sat = saturation_mask(spec.T, o["sat_absorbance"])
    ad, steps, info = absorption(spec, o["absorption"], o["baseline"], sat)
    valid = ~sat & np.isfinite(ad)
    E = spec.E
    tauc = tauc_fit(E, ad, o["transition"], o["tauc_window"], valid)
    urb = urbach_fit(E, ad, tauc, o["urbach_window"], info["noise"], valid)
    edge = tauc["window"][0] if tauc.get("ok") else None
    opt = optical_constants(spec, ad, d_nm, edge, o["n_model"], o["n_substrate"])
    warnings = []
    for blk in (tauc, urb):
        if not blk.get("ok"):
            warnings.append(blk.get("note", ""))
        warnings += blk.get("notes", [])
    warnings += opt["notes"]
    if tauc.get("ok") and sat.any():
        lim = E[valid].max()
        if tauc.get("fallback"):
            warnings.append("the spectrum is saturated above "
                            f"{lim:.2f} eV, so only the foot of the edge is measured; Eg is approximate and "
                            "probably too low (a thinner film would show the whole edge)")
        elif tauc["window"][1] >= lim - 0.03:
            warnings.append("the Tauc window reaches the saturated part of the spectrum; Eg may be underestimated "
                            "(a thinner film or a less absorbing sample would show the whole edge)")
    if abs(info["level"]) > 0.3:
        warnings.append(f"αd = {info['level']:+.2f} in the transparent region: large losses that are not absorption "
                        "(reflection, substrate, scattering)")
    if tauc.get("ok") and tauc["Eg"] > GLASS_EDGE_EV:
        if o["substrate"] == "soda-lime":
            warnings.append(f"the edge at {tauc['Eg']:.2f} eV lies where ordinary (soda-lime) glass itself absorbs: "
                            "Eg and Eu may belong to the glass slide, not the film. Measure a bare slide from the same "
                            "batch as the reference, or deposit the film on quartz")
        elif o["substrate"] == "unknown":
            warnings.append(f"the edge at {tauc['Eg']:.2f} eV lies where ordinary (soda-lime) glass absorbs: if the "
                            "substrate is ordinary glass, the edge may be the glass's own")
    if not d_nm:
        warnings.append("no film thickness: Eg and Eu are given; α, k, ε and σ need the thickness")
    steps.append(f"Tauc: {o['transition']} transition, m = {TRANSITIONS[o['transition']]:.3g}, window "
                 + ("automatic" if o["tauc_window"] is None else "set by user"))
    steps.append("Urbach: window " + ("automatic" if o["urbach_window"] is None else "set by user"))
    res = dict(spec=spec, opts=o, thickness_nm=d_nm, ad=ad, sat=sat, valid=valid, absorption=info,
               tauc=tauc, urbach=urb, optics=opt, steps=steps, warnings=[w for w in warnings if w],
               n_empirical=empirical_n(tauc.get("Eg")) if tauc.get("ok") else {})
    res["summary"] = summary_rows(res)
    return res


def _mean_in(arr, wl, lo, hi):
    if arr is None:
        return float("nan")
    m = (wl >= lo) & (wl <= hi) & np.isfinite(arr)
    return float(np.mean(arr[m])) if m.any() else float("nan")


def summary_rows(res):
    t, u, op = res["tauc"], res["urbach"], res["optics"]
    wl = res["spec"].wl
    rows = []
    if t.get("ok"):
        rows.append(("Eg", t["Eg"], t["sEg"], "eV", f"Tauc ({t['transition']}), "
                     f"{t['window'][0]:.2f}–{t['window'][1]:.2f} eV, R² = {t['r2']:.4f}"))
    if u.get("ok"):
        rows.append(("Eu", u["Eu"] * 1000, u["sEu"] * 1000, "meV",
                     f"ln α, {u['window'][0]:.2f}–{u['window'][1]:.2f} eV, R² = {u['r2']:.4f}"))
    if op.get("n") is not None:
        v = _mean_in(op["n"], wl, 545, 555)
        if np.isfinite(v):
            rows.append(("n(550 nm)", v, float("nan"), "", "from R, " + op["n_model"]
                         + (f" (n_sub = {res['opts']['n_substrate']:g})" if op["n_model"] == "film-on-substrate" else "")))
    if op.get("alpha") is not None and t.get("ok"):
        i = np.nanargmin(abs(res["spec"].E - (t["Eg"] + 0.1)))
        rows.append(("α(Eg + 0.1 eV)", float(op["alpha"][i]), float("nan"), "cm⁻¹", f"d = {res['thickness_nm']:g} nm"))
    if op.get("sigma") is not None and t.get("ok"):
        i = np.nanargmin(abs(res["spec"].E - (t["Eg"] + 0.1)))
        if np.isfinite(op["sigma"][i]):
            rows.append(("σ(Eg + 0.1 eV)", float(op["sigma"][i]), float("nan"), "S/cm", "ε0·ω·ε2"))
    return rows


# ================================================================= tables ===
def spectra_table(res):
    """Columns for CSV/Excel: one row per wavelength."""
    s, op = res["spec"], res["optics"]
    cols = {"wavelength_nm": s.wl, "energy_eV": s.E, "T": s.T}
    if s.R is not None:
        cols["R"] = s.R
    cols["saturated"] = res["sat"].astype(float)
    cols["alpha_d"] = res["ad"]
    for k, name in (("alpha", "alpha_cm-1"), ("n", "n"), ("k", "k"), ("eps1", "eps1"), ("eps2", "eps2"),
                    ("sigma", "sigma_S_per_cm")):
        if op.get(k) is not None:
            cols[name] = op[k]
    m = res["tauc"]["m"] if "m" in res["tauc"] else 2.0
    with np.errstate(divide="ignore", invalid="ignore"):
        pos = np.isfinite(res["ad"]) & (res["ad"] > 0)
        cols[f"tauc_(alpha_d*E)^{m:.3g}"] = np.where(pos, (np.clip(res["ad"], 0, None) * s.E) ** m, np.nan)
        cols["ln_alpha_d"] = np.where(pos, np.log(np.where(pos, res["ad"], 1.0)), np.nan)
    return cols


def write_csv(path, res):
    cols = spectra_table(res)
    keys = list(cols)
    with open(path, "w", encoding="utf-8") as f:
        f.write(",".join(keys) + "\n")
        for i in range(len(cols[keys[0]])):
            f.write(",".join("" if not np.isfinite(float(cols[k][i])) else f"{float(cols[k][i]):.6g}"
                             for k in keys) + "\n")
        f.write("\n# summary\nquantity,value,uncertainty,unit,method\n")
        for q, v, u, unit, how in res["summary"]:
            f.write(f"{q},{v:.6g},{'' if not np.isfinite(u) else f'{u:.3g}'},{unit},\"{how}\"\n")


def write_excel(path, results):
    import pandas as pd
    if isinstance(results, dict):
        results = [results]
    with pd.ExcelWriter(path) as xw:
        rows = []
        for r in results:
            for q, v, u, unit, how in r["summary"]:
                rows.append(dict(sample=r["spec"].name, quantity=q, value=v,
                                 uncertainty=u if np.isfinite(u) else None, unit=unit, method=how))
        pd.DataFrame(rows).to_excel(xw, sheet_name="summary", index=False)
        for r in results:
            pd.DataFrame(spectra_table(r)).to_excel(xw, sheet_name=re.sub(r"[\\/*?:\[\]]", "_", r["spec"].name)[:31],
                                                    index=False)


# ============================================================== comparison ===
_VERDICT = {"agree_unc": ("agrees ± unc.", "متفق ضمن الخطأ"), "agree": ("agrees", "متفق"),
            "close": ("close", "قريب"), "differs": ("differs", "مختلف")}
_VERDICT_COLOR = {"agree_unc": "#2E7D5B", "agree": "#2E7D5B", "close": "#B07A1A", "differs": "#C8553D"}
_VERDICT_KEY = (
    "Verdict: \"agrees ± unc.\" when the difference is within twice the combined uncertainty; otherwise \"agrees\" "
    "up to 2 %, \"close\" up to 5 %, \"differs\" above.",
    "الحكم: «متفق ضمن الخطأ» إذا لم يتجاوز الفرق ضعف الخطأ المشترك، وإلا فهو «متفق» حتى اثنين في المئة، "
    "و«قريب» حتى خمسة في المئة، و«مختلف» فوق ذلك.")


def comparison_rows(res):
    """Tool value against each reference value attached to the spectrum (spec.published)."""
    rows = []
    t, u = res["tauc"], res["urbach"]
    vals = {"Eg": (t.get("Eg") if t.get("ok") else None, t.get("sEg") or 0.0, "eV"),
            "Eu": (u["Eu"] * 1000 if u.get("ok") else None, (u.get("sEu") or 0.0) * 1000, "meV")}
    for p in res["spec"].published:
        tv, tu, unit = vals.get(p["param"], (None, None, ""))
        if tv is None or not np.isfinite(tv):
            continue
        ref, ru = float(p["value"]), float(p.get("unc") or 0.0)
        diff = tv - ref
        rel = diff / ref * 100 if ref else float("nan")
        tol = math.hypot(ru, tu or 0.0)
        if tol and abs(diff) <= 2 * tol:
            v = "agree_unc"
        elif abs(rel) <= 2:
            v = "agree"
        elif abs(rel) <= 5:
            v = "close"
        else:
            v = "differs"
        rows.append(dict(sample=res["spec"].name, param=p["param"], label=p.get("label", p["param"]),
                         label_ar=p.get("label_ar", p.get("label", p["param"])), ref=ref, ref_unc=ru,
                         tool=tv, tool_unc=tu, unit=unit, diff=diff, rel=rel, verdict=v, note=p.get("note", ""),
                         note_ar=p.get("note_ar", "")))
    return rows


def fmt(v, d=4):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "—"
    a = abs(v)
    if a and (a >= 1e5 or a < 1e-3):
        return f"{v:.3e}"
    return f"{v:.{d}g}"


def _pm(v, u, unit=""):
    s = fmt(v) + (f" ± {u:.2g}" if u is not None and np.isfinite(u) and u > 0 else "")
    return s + (f" {unit}" if unit else "")


# ================================================================== plots ===
PHY = dict(ink="#05264B", indigo="#232762", deep="#1D3C70", steel="#4A73A6", sky="#6192C3",
           glow="#6CBADD", mist="#DCE7F2", haze="#EEF3F8", paper="#F7F9FB", white="#FFFFFF",
           slate="#4B5B6E", rule="#B9CADC", warm="#C8553D")
SITE_URL = "https://phy-lab.com"

_PL = {   # plot texts: key → (English, Arabic)
    "spectra": ("Measured spectra", "الطيف المقيس"),
    "wl": ("Wavelength (nm)", "الطول الموجي بالنانومتر"),
    "E": ("Photon energy (eV)", "طاقة الفوتون بالإلكترون فولت"),
    "sat": ("saturated", "مشبّع"),
    "absorb": ("Absorption", "الامتصاص"),
    "tauc": ("Tauc plot", "منحنى تاوك"),
    "urbach": ("Urbach tail", "ذيل أورباخ"),
    "nk": ("Refractive index and extinction", "معامل الانكسار ومعامل الخمود"),
    "sigma": ("Optical conductivity", "الموصلية البصرية"),
    "eps": ("Dielectric function", "دالة العزل"),
}


def _lbl(key, lang):
    return _PL[key][1 if lang == "ar" else 0]


def _style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(True, color=PHY["mist"], lw=0.5)
    ax.tick_params(labelsize=6.8)


def _title(ax, s, lang, fp=None):
    if lang == "ar":
        ax.set_title(_ar(s), loc="right", fontsize=8.5, color=PHY["ink"], fontproperties=fp)
    else:
        ax.set_title(s, loc="left", fontsize=8.5, color=PHY["ink"])


def _axlabel(ax, which, s, lang, fp=None):
    f = ax.set_xlabel if which == "x" else ax.set_ylabel
    if lang == "ar" and _has_ar(s):
        f(_ar(s), fontproperties=fp, fontsize=7.5)
    else:
        f(s, fontsize=7.5)


def _legend(ax, lang, fp):
    leg = ax.legend(fontsize=6.5, frameon=False)
    if lang == "ar" and fp is not None:
        for t in leg.get_texts():
            t.set_fontproperties(fp); t.set_fontsize(6.5)


def plot_spectra(ax, res, lang="en", fp=None):
    s = res["spec"]
    ax.plot(s.wl, s.T * 100, color=PHY["ink"], lw=1.2, label="T")
    if s.R is not None:
        ax.plot(s.wl, s.R * 100, color=PHY["warm"], lw=1.1, label="R")
    if res["sat"].any():
        ax.axvspan(s.wl.min(), s.wl[res["sat"]].max(), color=PHY["mist"], lw=0,
                   label=_ar(_lbl("sat", lang)) if lang == "ar" else _lbl("sat", lang))
    _title(ax, _lbl("spectra", lang), lang, fp)
    _axlabel(ax, "x", _lbl("wl", lang), lang, fp); _axlabel(ax, "y", "T, R (%)", lang, fp)
    _legend(ax, lang, fp); _style(ax)


def plot_absorption(ax, res, lang="en", fp=None):
    s, ad = res["spec"], res["ad"]
    a = res["optics"].get("alpha")
    y = a if a is not None else ad
    ok = np.isfinite(y) & (y > 0)
    if ok.any():
        ax.semilogy(s.E[ok], y[ok], color=PHY["ink"], lw=1.2)
        top = np.nanmax(y[ok])
        ax.set_ylim(max(np.nanmin(y[ok]), top * 1e-3), top * 2)
    lo, hi = res["absorption"]["tr_range"]
    ax.axvspan(HC_EVNM / hi, HC_EVNM / lo, color=PHY["haze"], lw=0)
    _title(ax, _lbl("absorb", lang), lang, fp); _axlabel(ax, "x", _lbl("E", lang), lang, fp)
    _axlabel(ax, "y", "α (cm⁻¹)" if a is not None else "α·d", lang, fp)
    _style(ax)


def plot_tauc(ax, res, lang="en", fp=None):
    t = res["tauc"]
    if "x" not in t or not len(t["x"]):
        ax.axis("off"); return
    ax.plot(t["x"], t["y"], color=PHY["ink"], lw=1.2)
    ax.set_ylim(bottom=0)
    if t.get("ok"):
        w = t["window"]
        ax.axvspan(w[0], w[1], color=PHY["mist"], lw=0)
        xx = np.array([t["Eg"], w[1] + 0.15 * (w[1] - w[0])])
        ax.plot(xx, t["slope"] * xx + t["intercept"], color=PHY["warm"], lw=1.1, ls="--")
        ax.axvline(t["Eg"], color=PHY["glow"], lw=0.8)
        ax.set_xlim(min(t["Eg"], w[0]) - 0.6, t["x"].max() + 0.02)
        ax.text(0.03, 0.9, f"Eg = {t['Eg']:.3f} eV", transform=ax.transAxes, fontsize=7.2, color=PHY["ink"])
    _title(ax, _lbl("tauc", lang), lang, fp); _axlabel(ax, "x", _lbl("E", lang), lang, fp)
    _axlabel(ax, "y", f"(α·d·hν)^{t['m']:.3g}", lang, fp)
    _style(ax)


def plot_urbach(ax, res, lang="en", fp=None):
    u = res["urbach"]
    if "x" not in u or not len(u["x"]):
        ax.axis("off"); return
    ax.plot(u["x"], u["y"], color=PHY["ink"], lw=1.2)
    if u.get("ok"):
        w = u["window"]
        ax.axvspan(w[0], w[1], color=PHY["mist"], lw=0)
        xx = np.linspace(w[0] - 0.1, w[1] + 0.05, 20)
        ax.plot(xx, u["slope"] * xx + u["intercept"], color=PHY["warm"], lw=1.1, ls="--")
        ax.set_xlim(w[0] - 0.9, min(w[1] + 0.5, u["x"].max() + 0.02))
        vis = (u["x"] >= w[0] - 0.9)
        if vis.any():
            ax.set_ylim(u["y"][vis].min() - 0.3, u["y"][vis].max() + 0.3)
        ax.text(0.03, 0.9, f"Eu = {u['Eu'] * 1000:.0f} meV", transform=ax.transAxes, fontsize=7.2, color=PHY["ink"])
    _title(ax, _lbl("urbach", lang), lang, fp); _axlabel(ax, "x", _lbl("E", lang), lang, fp)
    _axlabel(ax, "y", "ln(α·d)", lang, fp)
    _style(ax)


def plot_nk(ax, res, lang="en", fp=None):
    op, s = res["optics"], res["spec"]
    if op.get("n") is None or not np.isfinite(op["n"]).any():
        ax.axis("off"); return
    ax.plot(s.wl, op["n"], color=PHY["ink"], lw=1.2)
    _axlabel(ax, "y", "n", lang, fp)
    if op.get("k") is not None:
        ax2 = ax.twinx()
        ax2.plot(s.wl, op["k"], color=PHY["warm"], lw=1.0)
        ax2.set_ylabel("k", fontsize=7.5, color=PHY["warm"]); ax2.tick_params(labelsize=6.8)
        ax2.spines["top"].set_visible(False)
    _title(ax, _lbl("nk", lang), lang, fp); _axlabel(ax, "x", _lbl("wl", lang), lang, fp)
    _style(ax)


def plot_sigma(ax, res, lang="en", fp=None):
    op, s = res["optics"], res["spec"]
    if op.get("sigma") is None:
        ax.axis("off"); return
    ok = np.isfinite(op["sigma"]) & (op["sigma"] > 0)
    if ok.any():
        ax.semilogy(s.E[ok], op["sigma"][ok], color=PHY["ink"], lw=1.2)
    _title(ax, _lbl("sigma", lang), lang, fp); _axlabel(ax, "x", _lbl("E", lang), lang, fp)
    _axlabel(ax, "y", "σ (S/cm)", lang, fp)
    _style(ax)


def plot_eps(ax, res, lang="en", fp=None):
    op, s = res["optics"], res["spec"]
    if op.get("eps1") is None:
        ax.axis("off"); return
    ax.plot(s.E, op["eps1"], color=PHY["ink"], lw=1.2, label="ε1")
    ax.plot(s.E, op["eps2"], color=PHY["warm"], lw=1.1, label="ε2")
    _title(ax, _lbl("eps", lang), lang, fp); _axlabel(ax, "x", _lbl("E", lang), lang, fp)
    _axlabel(ax, "y", "ε", lang, fp)
    _legend(ax, lang, fp); _style(ax)


def show_figures(res):
    """Figures for the notebook (English labels)."""
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5))
    plot_spectra(axs[0, 0], res); plot_absorption(axs[0, 1], res)
    plot_tauc(axs[1, 0], res); plot_urbach(axs[1, 1], res)
    fig.tight_layout()
    if res["optics"].get("n") is not None or res["optics"].get("sigma") is not None:
        fig2, ax2 = plt.subplots(1, 3, figsize=(14, 3.8))
        plot_nk(ax2[0], res); plot_eps(ax2[1], res); plot_sigma(ax2[2], res)
        fig2.tight_layout()
        return [fig, fig2]
    return [fig]


# ============================================================= PDF pages ===
_AR_CHARS = re.compile(r"[؀-ۿ]")


def _has_ar(s):
    return bool(_AR_CHARS.search(s or ""))


def _native_shaping():
    import matplotlib
    major, minor = (int(v) for v in matplotlib.__version__.split(".")[:2])
    return (major, minor) >= (3, 11)


def _ar(s):
    """Arabic for matplotlib: native on ≥ 3.11 (RLM keeps a line that starts with Latin right-to-left),
    otherwise arabic-reshaper + python-bidi."""
    if not _has_ar(s):
        return s
    if _native_shaping():
        return "‏" + s
    try:
        import arabic_reshaper
        from bidi.algorithm import get_display
    except ImportError:
        return s
    return get_display(arabic_reshaper.reshape(s), base_dir="R")


def _brand_files():
    import base64
    g = globals()
    if "BRAND_ASSETS" in g:
        d = tempfile.mkdtemp(prefix="phylab_"); out = []
        for key, fn in (("tosh_regular", "ToshA-Regular.ttf"), ("tosh_bold", "ToshA-Bold.ttf"),
                        ("logo", "phy-lab-logo.png")):
            p = os.path.join(d, fn)
            with open(p, "wb") as f:
                f.write(base64.b64decode(g["BRAND_ASSETS"][key]))
            out.append(p)
        return tuple(out)
    here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in g else os.getcwd()
    a = os.path.join(here, "assets")
    cand = (os.path.join(a, "ToshA-Regular.ttf"), os.path.join(a, "ToshA-Bold.ttf"),
            os.path.join(a, "phy-lab-logo-720.png"))
    return cand if all(os.path.exists(c) for c in cand) else None


def _report_fonts():
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.font_manager import FontProperties
    brand = _brand_files()
    if brand:
        for p in brand[:2]:
            font_manager.fontManager.addfont(p)
        fam = FontProperties(fname=brand[0]).get_name()
        return (FontProperties(family=[fam, "DejaVu Sans"], weight="regular"),
                FontProperties(family=[fam, "DejaVu Sans"], weight="bold"), plt.imread(brand[2]))
    return FontProperties(family="DejaVu Sans"), FontProperties(family="DejaVu Sans", weight="bold"), None


class _Page:
    W, H, M = 8.27, 11.69, 0.62
    TITLE = "UV-VIS OPTICAL ANALYSIS REPORT"
    rtl = False

    def __init__(self, pdf, fonts, logo, date):
        self.pdf, self.fonts, self.logo, self.date = pdf, fonts, logo, date
        self.pages, self.fig, self.y = [], None, 0.0

    def fx(self, x): return x / self.W
    def fy(self, y): return 1 - y / self.H

    @property
    def R(self): return self.W - self.M

    @property
    def CW(self): return self.W - 2 * self.M

    def start(self, x=0.0):
        """x position where a line starts in reading direction (x measured from that side)."""
        return self.R - x if self.rtl else self.M + x

    @property
    def ha(self): return "right" if self.rtl else "left"

    def new(self):
        import matplotlib.pyplot as plt
        if self.fig is not None:
            self.pages.append(self.fig)
        self.fig = plt.figure(figsize=(self.W, self.H))
        self.fig.patch.set_facecolor(PHY["white"])
        self._header()
        return self

    def text(self, x, y, s, size=9, color=None, weight="regular", ha=None, va="baseline", mono=False, url=None):
        ha = ha or self.ha
        if self.rtl and not mono:
            s = _ar(s)
        kw = dict(fontsize=size, color=color or PHY["ink"], ha=ha, va=va)
        if mono:
            kw["family"] = "DejaVu Sans Mono"
        else:
            kw["fontproperties"] = self.fonts["bold" if weight == "bold" else "regular"]
        t = self.fig.text(self.fx(x), self.fy(y), s, **kw)
        if url:
            t.set_url(url)
        return t

    def rect(self, x, y, w, h, fc, ec="none", lw=0.6):
        from matplotlib.patches import Rectangle
        self.fig.add_artist(Rectangle((self.fx(x), self.fy(y + h)), w / self.W, h / self.H,
                                      transform=self.fig.transFigure, fc=fc, ec=ec, lw=lw))

    def hline(self, x0, x1, y, color=None, lw=0.6):
        from matplotlib.lines import Line2D
        self.fig.add_artist(Line2D([self.fx(x0), self.fx(x1)], [self.fy(y)] * 2,
                                   transform=self.fig.transFigure, color=color or PHY["rule"], lw=lw))

    def axes(self, x, y, w, h, **kw):
        return self.fig.add_axes([self.fx(x), self.fy(y + h), w / self.W, h / self.H], **kw)

    def _logo(self):
        if self.logo is not None:
            h = 0.52; w = h * self.logo.shape[1] / self.logo.shape[0]
            x = self.M if self.rtl else self.W - self.M - w
            ax = self.axes(x, 0.28, w, h); ax.imshow(self.logo); ax.axis("off")

    def _header(self):
        W, M = self.W, self.M
        self.rect(0, 0, W, 0.09, PHY["ink"])
        self.rect(W - M - 1.6 if self.rtl else M, 0.09, 1.6, 0.025, PHY["glow"])
        self._logo()
        self.text(self.start(), 0.47, self.TITLE, 8.5 if not self.rtl else 9, PHY["steel"], "bold")
        self.text(self.start(), 0.67, f"v{VERSION}  ·  {self.date}", 7.5, PHY["slate"], mono=True)
        self.hline(M, W - M, 0.98)
        self.y = 1.25

    def footer(self, i, n):
        W, M = self.W, self.M
        self.hline(M, W - M, self.H - 0.55)
        self.text(M, self.H - 0.36, "phy-lab.com", 8, PHY["steel"], "bold", ha="left", url=SITE_URL)
        self.text(W / 2, self.H - 0.36, f"Phy-Lab UV-Vis Optical Analyzer v{VERSION}", 7, PHY["slate"], ha="center")
        self.text(W - M, self.H - 0.36, f"صفحة {i} من {n}" if self.rtl else f"Page {i} of {n}", 8, PHY["slate"],
                  ha="right")

    def need(self, h):
        if self.y + h > self.H - 0.8:
            self.new()

    def section(self, num, title, keep=0.0):
        self.need(0.6 + keep)
        self.y += 0.18
        self.text(self.start(), self.y + 0.2, f"{num}", 15, PHY["glow"], "bold")
        self.text(self.start(0.34), self.y + 0.2, title, 13, PHY["ink"], "bold")
        self.y += 0.42

    def paragraph(self, s, size=8.6, color=None, width=None, lh=0.19, indent=0.0, weight="regular"):
        import textwrap
        ar = _has_ar(s)
        width = width or (108 if ar else 118)
        for line in textwrap.wrap(s, width) or [""]:
            self.need(lh)
            if ar or not self.rtl:
                self.text(self.start(indent), self.y + 0.13, line, size, color or PHY["slate"], weight)
            else:                                             # an English line inside the Arabic report
                self.text(self.M + indent, self.y + 0.13, line, size - 0.3, color or PHY["slate"], ha="left")
            self.y += lh

    def ltr(self, s, size=7.8, color=None, indent=0.0, lh=0.19):
        import textwrap
        for line in textwrap.wrap(s, 112) or [""]:
            self.need(lh)
            self.text(self.start(indent), self.y + 0.13, line, size, color or PHY["ink"], mono=True)
            self.y += lh

    def bullet(self, ar_or_en, value="", color=None):
        """A note: sentence, then its value on its own monospaced line."""
        self.need(0.22)
        self.text(self.start(0.05), self.y + 0.13, "•", 9, PHY["glow"], "bold")
        self.paragraph(ar_or_en, 8.3, color, indent=0.22)
        if value:
            self.ltr(value, 7.4, PHY["deep"], indent=0.22)
        self.y += 0.04

    def close(self):
        import matplotlib.pyplot as plt
        if self.fig is not None:
            self.pages.append(self.fig); self.fig = None
        n = len(self.pages)
        for i, f in enumerate(self.pages, 1):
            self.fig = f; self.footer(i, n); self.pdf.savefig(f)
        for f in self.pages:
            plt.close(f)


class _PageAr(_Page):
    TITLE = "تقرير التحليل البصري للأطياف"
    rtl = True


def _table(P, heads, rows, widths, mono_from=1, colors=None, size=7.6):
    """Simple table. rows: list of lists of strings. colors: per-row colour of the last cell or None."""
    edges, x = [], 0.0
    for w in widths:
        edges.append(x); x += w

    def X(i):
        return (P.R - edges[i] - 0.08) if P.rtl else (P.M + edges[i] + 0.08)
    P.need(0.6)
    P.rect(P.M, P.y, P.CW, 0.3, PHY["ink"])
    for i, h in enumerate(heads):
        P.text(X(i), P.y + 0.2, h, 7.8, PHY["white"], "bold")
    P.y += 0.3
    for j, r in enumerate(rows):
        P.need(0.27)
        if j % 2 == 0:
            P.rect(P.M, P.y, P.CW, 0.27, PHY["haze"])
        for i, c in enumerate(r):
            last = colors is not None and i == len(r) - 1 and colors[j]
            mono = i >= mono_from and not last and not _has_ar(c)
            P.text(X(i), P.y + 0.185, c, size - (0.4 if mono else 0), last or PHY["ink"],
                   "bold" if i == 0 or last else "regular", mono=mono)
        P.y += 0.27
    P.y += 0.12


# ===================================================== Arabic of the notes ===
_TR_AR = {"direct": "مباشر مسموح", "indirect": "غير مباشر مسموح", "direct-forbidden": "مباشر ممنوع",
          "indirect-forbidden": "غير مباشر ممنوع"}

_NOTE_AR = [   # (regex on the English text, Arabic sentence, LTR value template)
    (r"(\d+) points, (.+), (T and R|T only)(?: \(no reflectance\))?", "عدد النقاط ومدى الطول الموجي والأطياف المقروءة.", r"\1 points,  \2,  \3"),
    (r"columns without names: T and R told apart by their values in the transparent region",
     "الأعمدة بلا أسماء، فمُيّزت النفاذية من الانعكاسية بقيمهما في المنطقة الشفافة.", ""),
    (r"one data column without a name: read as (absorbance|transmittance)",
     "عمود بيانات واحد بلا اسم، فقُرئ حسب مدى قيمه.", r"\1"),
    (r"reflectance taken from the unnamed remaining column", "أُخذت الانعكاسية من العمود الباقي بلا اسم.", ""),
    (r"x axis: photon energy \(eV\) converted to wavelength", "المحور الأفقي طاقة فوتون، فحُوّل إلى طول موجي.", ""),
    (r"wavelength unit guessed: (\S+) \(range (.+)\)", "وحدة الطول الموجي مستنتجة من مدى القيم.", r"\1, \2"),
    (r"(.+) in percent, converted to a fraction", "القيم بالنسبة المئوية، فحُوّلت إلى كسر عشري.", r"\1"),
    (r"absorbance column converted to T = 10\^−A", "عمود الامتصاصية حُوّل إلى نفاذية.", "T = 10^−A"),
    (r"absorption: r-corrected", "حساب الامتصاص مع تصحيح الانعكاس.", "αd = ln[(1−R)²/T]"),
    (r"absorption: t-only", "حساب الامتصاص من النفاذية وحدها، فيُحسب الضوء المنعكس كأنه ممتص.", "αd = −ln T"),
    (r"baseline: αd = (\S+) in (\S+) nm subtracted",
     "طُرح خط الأساس، وهو قيمة الامتصاص في المنطقة الشفافة، من كل الطيف.", r"αd = \1,  \2 nm"),
    (r"baseline: none \(αd = (\S+) in the transparent region\)", "لم يُطرح خط الأساس.", r"αd = \1"),
    (r"(\d+) saturated points left out \(λ ≤ (\d+) nm\)",
     "استُبعدت النقاط المشبّعة التي بلغت فيها النفاذية حد الكاشف.", r"\1 points,  λ ≤ \2 nm"),
    (r"Tauc: (\S+) transition, m = (\S+), window automatic",
     "منحنى تاوك بنوع الانتقال المختار، ونافذة الملاءمة مختارة آلياً.", r"\1,  m = \2"),
    (r"Tauc: (\S+) transition, m = (\S+), window set by user",
     "منحنى تاوك بنوع الانتقال المختار، ونافذة الملاءمة حددها المستخدم.", r"\1,  m = \2"),
    (r"Urbach: window automatic", "ذيل أورباخ: نافذة الملاءمة مختارة آلياً تحت الحافة.", ""),
    (r"Urbach: window set by user", "ذيل أورباخ: نافذة الملاءمة حددها المستخدم.", ""),
    (r"too few valid points for a Tauc fit", "النقاط الصالحة أقل من أن تكفي لملاءمة تاوك.", ""),
    (r"fewer than 3 points in the Tauc window", "نافذة تاوك فيها أقل من ثلاث نقاط.", ""),
    (r"the Tauc window does not rise; move it onto the absorption edge",
     "المنحنى لا يصعد داخل نافذة تاوك، فانقلها إلى حافة الامتصاص.", ""),
    (r"no straight part found on the absorption edge; set the Tauc window by hand",
     "لم يوجد جزء مستقيم على حافة الامتصاص، فحدد نافذة تاوك يدوياً.", ""),
    (r"no part of the edge is straight enough; Eg comes from the straightest window and is approximate",
     "لا يوجد جزء مستقيم بما يكفي على الحافة، فأُخذت فجوة الطاقة من أكثر النوافذ استقامة، وهي تقريبية.", ""),
    (r"Eg lies inside the fit window: the window is not on the straight part of the edge",
     "فجوة الطاقة تقع داخل نافذة الملاءمة، أي أن النافذة ليست على الجزء المستقيم من الحافة.", ""),
    (r"Tauc fit R² = (\S+): the window is not straight", "ملاءمة تاوك ليست مستقيمة في هذه النافذة.", r"R² = \1"),
    (r"no Tauc window to place the Urbach tail below", "لا توجد نافذة تاوك يوضع تحتها ذيل أورباخ.", ""),
    (r"no exponential tail found below the edge", "لم يوجد ذيل أسّي تحت الحافة.", ""),
    (r"fewer than 3 points in the Urbach window", "نافذة أورباخ فيها أقل من ثلاث نقاط.", ""),
    (r"ln\(α\) does not rise in the Urbach window; it is not an absorption tail",
     "لوغاريتم الامتصاص لا يصعد في نافذة أورباخ، فهي ليست ذيل امتصاص.", ""),
    (r"the Urbach window overlaps the Tauc window; the tail lies below the straight part of the edge",
     "نافذة أورباخ تتداخل مع نافذة تاوك، والذيل يقع تحت الجزء المستقيم من الحافة.", ""),
    (r"Eu = (\d+) meV is too large for an Urbach tail; the window is probably on the transparent region or a "
     r"defect band", "طاقة أورباخ أكبر من أن تكون ذيلاً حقيقياً، والنافذة غالباً على المنطقة الشفافة أو على شريط عيوب.",
     r"Eu = \1 meV"),
    (r"part of the Urbach window is close to the noise of the transparent region",
     "جزء من نافذة أورباخ قريب من مستوى الضجيج في المنطقة الشفافة.", ""),
    (r"Urbach fit R² = (\S+): ln\(α\) is not straight in this window",
     "لوغاريتم الامتصاص ليس مستقيماً في نافذة أورباخ.", r"R² = \1"),
    (r"R is below the bare substrate \((\S+) % for n = (\S+)\) at (\d+) % of the transparent wavelengths: .*",
     "الانعكاسية المقيسة أقل من انعكاسية الركيزة وحدها في جزء كبير من المنطقة الشفافة، فلا يمكن حساب معامل الانكسار "
     "منها هناك. الأسباب الممكنة: معامل انكسار الغشاء أقل من الركيزة، أو ركيزة مختلفة، أو أن الانعكاسية لم تُقس "
     "انعكاساً كلياً.", r"R_substrate = \1 %  (n = \2),  \3 % of the transparent range"),
    (r"n from R rises with wavelength \((\S+) per 100 nm\) .*",
     "معامل الانكسار المحسوب من الانعكاسية يزيد مع الطول الموجي في المنطقة الشفافة، وهذا عكس التشتت الطبيعي. "
     "غالباً تشمل الانعكاسية المقيسة الركيزة أو الوجه الخلفي، فمعامل الانكسار من الانعكاسية غير موثوق لهذه العينة.",
     r"dn/dλ = \1 per 100 nm"),
    (r"near and above the edge n is held at its transparent-region value \((\S+)\) for ε and σ",
     "عند الحافة وفوقها ثُبّت معامل الانكسار على قيمته في المنطقة الشفافة لحساب دالة العزل والموصلية.", r"n = \1"),
    (r"the spectrum is saturated above (\S+) eV, so only the foot of the edge is measured; .*",
     "الطيف مشبّع فوق هذه الطاقة، فلم يُقس إلا أسفل الحافة. لذلك فجوة الطاقة تقريبية وغالباً أقل من الحقيقية، "
     "وغشاء أرق يُظهر الحافة كاملة.", r"E > \1 eV"),
    (r"the Tauc window reaches the saturated part of the spectrum; .*",
     "نافذة تاوك تصل إلى الجزء المشبّع من الطيف، فقد تخرج فجوة الطاقة أقل من الحقيقية.", ""),
    (r"αd = (\S+) in the transparent region: large losses that are not absorption .*",
     "في المنطقة الشفافة فقد كبير ليس امتصاصاً: انعكاس أو ركيزة أو تشتت.", r"αd = \1"),
    (r"the edge at (\S+) eV lies where ordinary \(soda-lime\) glass itself absorbs: .*",
     "الحافة تقع حيث يمتص الزجاج العادي نفسه، فقد تكون فجوة الطاقة وطاقة أورباخ للشريحة الزجاجية لا للغشاء. "
     "قِس شريحة زجاج فارغة من الدفعة نفسها واجعلها المرجع، أو ضع الغشاء على كوارتز.", r"Eg = \1 eV"),
    (r"the edge at (\S+) eV lies where ordinary \(soda-lime\) glass absorbs: if the substrate .*",
     "الحافة تقع حيث يمتص الزجاج العادي، فإن كانت الركيزة زجاجاً عادياً فقد تكون الحافة حافة الزجاج نفسه.",
     r"Eg = \1 eV"),
    (r"no film thickness: Eg and Eu are given; α, k, ε and σ need the thickness",
     "لم يُدخل سمك الغشاء: فجوة الطاقة وطاقة أورباخ لا تحتاجانه، أما معامل الامتصاص ومعامل الخمود ودالة العزل "
     "والموصلية فتحتاجه.", ""),
]


def _note_ar(s):
    """English note → (Arabic sentence, LTR value or ''). Unknown notes come back as ('', s)."""
    for pat, ar, val in _NOTE_AR:
        m = re.fullmatch(pat, s)
        if m:
            return ar, (m.expand(val) if val else "")
    return "", s


_Q_AR = {"Eg": "فجوة الطاقة", "Eu": "طاقة أورباخ", "n(550 nm)": "معامل الانكسار عند 550 نانومتر",
         "α(Eg + 0.1 eV)": "معامل الامتصاص فوق الفجوة بعُشر إلكترون فولت",
         "σ(Eg + 0.1 eV)": "الموصلية البصرية فوق الفجوة بعُشر إلكترون فولت"}

_GUIDE = [
    ("Eg", "The optical gap, from the straight part of the Tauc plot extrapolated to zero. It depends on the "
           "transition type chosen (direct or indirect) and not on the thickness.",
     "فجوة الطاقة البصرية، من الجزء المستقيم في منحنى تاوك ممدوداً حتى الصفر. تعتمد على نوع الانتقال المختار "
     "ولا تعتمد على السمك."),
    ("Eu", "The width of the exponential tail just below the edge. Typical films give tens to a few hundred meV; a "
           "larger value means more disorder or defects. It does not depend on the thickness. A value close to Eg "
           "means the window is not on the tail.",
     "عرض الذيل الأسّي تحت الحافة مباشرة. قيمها المعتادة في الأغشية من عشرات إلى بضع مئات من الميلي إلكترون فولت، "
     "والأكبر يعني اضطراباً أو عيوباً أكثر. لا تعتمد على السمك، والقيمة القريبة من فجوة الطاقة تعني أن النافذة "
     "ليست على الذيل."),
    ("Saturation", "Where the transmittance sits at the detector floor the points are not a measurement. They are "
                   "shaded in the spectra and left out of every fit.",
     "حيث تستقر النفاذية على حد الكاشف لا تكون النقاط قياساً. تظهر مظللة في الرسم وتُستبعد من كل الملاءمات."),
    ("α, k, ε, σ", "These scale with 1/thickness, so they are given only when the film thickness is entered.",
     "تتناسب هذه الكميات عكسياً مع السمك، فلا تُعطى إلا إذا أُدخل سمك الغشاء."),
    ("n", "From the reflectance in the transparent region only, for a film on a substrate of known index. It is "
          "valid when R is the total reflectance of the film and its substrate; the tool warns when the data do "
          "not allow it.",
     "يُحسب من الانعكاسية في المنطقة الشفافة فقط، لغشاء على ركيزة معامل انكسارها معروف. يصح إذا كانت الانعكاسية "
     "هي الانعكاس الكلي للغشاء مع ركيزته، وتنبّه الأداة إذا لم تسمح البيانات بذلك."),
]

_TXT = {   # report texts: key → (English, Arabic)
    "title": ("UV-Vis Optical Analysis Report", "تقرير التحليل البصري للأطياف"),
    "subtitle": ("Optical gap (Tauc), Urbach energy, absorption and optical constants from T and R spectra",
                 "فجوة الطاقة بطريقة تاوك، وطاقة أورباخ، والامتصاص والثوابت البصرية من طيفي النفاذية والانعكاسية"),
    "samples": ("Comparison of samples", "مقارنة العينات"),
    "sample": ("Sample", "العينة"),
    "source": ("Source", "المصدر"),
    "data": ("Data", "البيانات"),
    "thickness": ("Film thickness", "سمك الغشاء"),
    "not_given": ("not given", "غير مُدخل"),
    "transition": ("Transition", "نوع الانتقال"),
    "substrate": ("Substrate", "الركيزة"),
    "results": ("Results", "النتائج"),
    "quantity": ("Quantity", "الكمية"), "value": ("Value", "القيمة"), "method": ("Method", "الطريقة"),
    "figures": ("Figures", "الرسوم"),
    "compare": ("Comparison with reference values", "المقارنة بالقيم المرجعية"),
    "parameter": ("Parameter", "المعامل"), "reference": ("Reference", "المرجع"),
    "tool": ("This tool", "قيمة الأداة"), "diff": ("Difference", "الفرق"), "verdict": ("Verdict", "الحكم"),
    "steps": ("Processing steps", "خطوات المعالجة"),
    "warnings": ("Warnings", "التنبيهات"),
    "none": ("No warnings.", "لا توجد تنبيهات."),
    "emp": ("Refractive index from Eg by empirical relations (indicative only)",
            "معامل الانكسار من فجوة الطاقة بعلاقات تجريبية، للاستئناس فقط"),
    "guide": ("How to read the results", "كيف تقرأ النتائج"),
    "about": ("This report was produced by the Phy-Lab UV-Vis Optical Analyzer. More tools at phy-lab.com.",
              "أُعد هذا التقرير بأداة التحليل البصري للأطياف من معامل الفيزياء، والمزيد من الأدوات على phy-lab.com."),
}


_SUB_TXT = {"unknown": ("not specified", "غير محددة"), "soda-lime": ("ordinary glass (soda-lime)", "زجاج عادي"),
            "quartz": ("quartz / fused silica", "كوارتز"), "none": ("none (free-standing)", "بلا ركيزة")}


def _t(key, lang):
    return _TXT[key][1 if lang == "ar" else 0]


def build_pdf_report(path, results, lang="en"):
    """Branded A4 PDF. results: one analyze() output or a list of them. lang: 'en' or 'ar' (right-to-left)."""
    import matplotlib
    from matplotlib.backends.backend_pdf import PdfPages
    if isinstance(results, dict):
        results = [results]
    ar = lang == "ar"
    reg, bold, logo = _report_fonts()
    rc = {"axes.edgecolor": PHY["rule"], "axes.labelcolor": PHY["ink"], "xtick.color": PHY["slate"],
          "ytick.color": PHY["slate"], "axes.linewidth": 0.6, "font.size": 7.5, "pdf.fonttype": 42,
          "font.family": "DejaVu Sans", "axes.unicode_minus": False}
    meta = {"Title": _TXT["title"][0], "Author": "Phy-Lab UV-Vis Optical Analyzer", "Subject": "phy-lab.com",
            "Creator": f"Phy-Lab UV-Vis Optical Analyzer v{VERSION}"}
    with matplotlib.rc_context(rc), PdfPages(path, metadata=meta) as pdf:
        P = (_PageAr if ar else _Page)(pdf, dict(regular=reg, bold=bold), logo,
                                       datetime.date.today().isoformat()).new()
        P.text(P.start(), P.y + 0.3, _t("title", lang), 19, PHY["ink"], "bold")
        P.text(P.start(), P.y + 0.6, _t("subtitle", lang), 9.5, PHY["slate"])
        P.y += 0.85
        sec = 1

        if len(results) > 1:
            P.section(sec, _t("samples", lang)); sec += 1
            heads = [_t("sample", lang), "Eg (eV)", "Eu (meV)", "n(550 nm)"]
            rows = []
            for r in results:
                d = {q: (v, u) for q, v, u, *_ in r["summary"]}
                rows.append([r["spec"].name[:28]] + [_pm(*d[k]) if k in d else "—" for k in ("Eg", "Eu", "n(550 nm)")])
            _table(P, heads, rows, [2.4, 1.6, 1.6, P.CW - 5.6])
            allc = [c for r in results for c in comparison_rows(r)]
            if allc:
                P.text(P.start(), P.y + 0.14, _t("compare", lang), 9, PHY["ink"], "bold"); P.y += 0.28
                _cmp_table(P, allc, lang, with_sample=True)

        for k, r in enumerate(results):
            s = r["spec"]
            if k > 0 or len(results) > 1:
                P.new()
            if ar and not _has_ar(s.name):          # a Latin file name would be reordered inside an Arabic line
                P.section(sec, _t("sample", lang)); sec += 1
                P.ltr(s.name, 10, PHY["ink"], lh=0.3)
            else:
                P.section(sec, f"{_t('sample', lang)}: {s.name}"); sec += 1
            info = [(_t("source", lang), s.source or "—"),
                    (_t("data", lang), f"{len(s.wl)} points,  {s.wl.min():.0f}–{s.wl.max():.0f} nm,  "
                                       + ("T and R" if s.R is not None else "T only")),
                    (_t("thickness", lang), f"{r['thickness_nm']:g} nm" if r["thickness_nm"] else _t("not_given", lang)),
                    (_t("substrate", lang), _SUB_TXT[r["opts"]["substrate"]][1 if ar else 0]),
                    (_t("transition", lang), (_TR_AR.get(r["opts"]["transition"], r["opts"]["transition"]) if ar
                                              else r["opts"]["transition"])
                     + f"   (m = {TRANSITIONS[r['opts']['transition']]:.3g})")]
            for i, (lab, val) in enumerate(info):
                P.need(0.24)
                if i % 2 == 0:
                    P.rect(P.M, P.y, P.CW, 0.24, PHY["haze"])
                P.text(P.start(0.08), P.y + 0.165, lab, 8.2, PHY["slate"])
                if _has_ar(val):
                    P.text(P.start(1.6), P.y + 0.165, val, 8.2, PHY["ink"])
                else:
                    P.text(P.start(1.6), P.y + 0.165, val[:84], 7.6, PHY["ink"], mono=True)
                P.y += 0.24
            P.y += 0.15

            # results table
            P.text(P.start(), P.y + 0.14, _t("results", lang), 9, PHY["ink"], "bold"); P.y += 0.28
            rows = [[(_Q_AR.get(q, q) if ar else q), _pm(v, u, unit), how] for q, v, u, unit, how in r["summary"]]
            _table(P, [_t("quantity", lang), _t("value", lang), _t("method", lang)], rows,
                   [2.3 if ar else 1.5, 1.9, P.CW - (4.2 if ar else 3.4)], size=7.6)

            # figures
            h = 2.25
            P.need(2 * h + 0.6)
            fp = reg if ar else None
            gx = 0.5
            w = (P.CW - gx) / 2
            y0 = P.y + 0.3
            axs = [P.axes(P.M + 0.35, y0, w - 0.4, h - 0.45), P.axes(P.M + w + gx + 0.3, y0, w - 0.4, h - 0.45),
                   P.axes(P.M + 0.35, y0 + h, w - 0.4, h - 0.45), P.axes(P.M + w + gx + 0.3, y0 + h, w - 0.4, h - 0.45)]
            plot_spectra(axs[0], r, lang, fp); plot_absorption(axs[1], r, lang, fp)
            plot_tauc(axs[2], r, lang, fp); plot_urbach(axs[3], r, lang, fp)
            P.y += 2 * h + 0.4
            op = r["optics"]
            have_n = op.get("n") is not None and np.isfinite(op["n"]).any()
            if have_n or op.get("sigma") is not None:
                P.need(h + 0.3)
                y0 = P.y + 0.25
                a1 = P.axes(P.M + 0.35, y0, w - 0.4, h - 0.45)
                a2 = P.axes(P.M + w + gx + 0.3, y0, w - 0.4, h - 0.45)
                plot_nk(a1, r, lang, fp)
                (plot_sigma if op.get("sigma") is not None else plot_eps)(a2, r, lang, fp)
                P.y += h + 0.1

            cmp_rows = comparison_rows(r)
            if cmp_rows and len(results) == 1:
                P.section(sec, _t("compare", lang), keep=0.8); sec += 1
                _cmp_table(P, cmp_rows, lang)

            P.section(sec, _t("steps", lang), keep=0.4); sec += 1
            for st in s.notes + r["steps"]:
                if ar:
                    a, v = _note_ar(st); P.bullet(a or v, v if a else "")
                else:
                    P.bullet(st)

            P.section(sec, _t("warnings", lang), keep=0.4); sec += 1
            if not r["warnings"]:
                P.paragraph(_t("none", lang))
            for wn in r["warnings"]:
                if ar:
                    a, v = _note_ar(wn); P.bullet(a or v, v if a else "", PHY["warm"])
                else:
                    P.bullet(wn, color=PHY["warm"])

            if r["n_empirical"]:
                P.y += 0.1
                P.paragraph(_t("emp", lang), 8.4, PHY["ink"], weight="bold")
                P.ltr("   ".join(f"{k_}: {v_:.2f}" for k_, v_ in r["n_empirical"].items()), 7.8)

        P.section(sec, _t("guide", lang), keep=0.6)
        for key, en, ar_ in _GUIDE:
            P.need(0.5)
            key = {"Saturation": "التشبّع"}.get(key, key) if ar else key
            P.text(P.start(), P.y + 0.14, key, 8.8, PHY["deep"], "bold", mono=False); P.y += 0.22
            P.paragraph(ar_ if ar else en, 8.3, indent=0.15)
            P.y += 0.06
        P.y += 0.1
        if any(comparison_rows(r) for r in results):
            P.paragraph(_VERDICT_KEY[1 if ar else 0], 7.8)
        P.paragraph(_t("about", lang), 7.8, PHY["steel"])
        P.close()
    return path


def _cmp_table(P, rows, lang="en", with_sample=False):
    ar = lang == "ar"
    heads = ([_t("sample", lang)] if with_sample else []) + [_t("parameter", lang), _t("reference", lang),
                                                            _t("tool", lang), _t("diff", lang), _t("verdict", lang)]
    base = [1.6, 0.8, 1.3, 1.25] if with_sample else [1.9, 1.0, 1.4, 1.35]
    widths = ([0.95] if with_sample else []) + base
    widths.append(P.CW - sum(widths))
    body, cols = [], []
    for r in rows:
        u = r["unit"]
        cells = ([r["sample"][:16]] if with_sample else []) + [
            r["label_ar"] if ar else r["label"], f"{fmt(r['ref'])} {u}", _pm(r["tool"], r["tool_unc"], u),
            f"{r['diff']:+.3g} ({r['rel']:+.1f} %)", _VERDICT[r["verdict"]][1 if ar else 0]]
        body.append(cells); cols.append(_VERDICT_COLOR[r["verdict"]])
    _table(P, heads, body, widths, mono_from=2 if with_sample else 1, colors=cols, size=7.4)
    notes = [(r["note_ar"] if ar else r["note"]) for r in rows if (r["note_ar"] if ar else r["note"])]
    for n_ in dict.fromkeys(notes):
        P.paragraph(n_, 7.8)
    P.y += 0.08


# ================================================================ Colab UI ===
def _ensure_arabic():
    """matplotlib < 3.11 does not shape Arabic: install the reshaper and bidi packages once."""
    if _native_shaping():
        return
    try:
        import arabic_reshaper  # noqa: F401
        import bidi  # noqa: F401
    except ImportError:
        import subprocess, sys
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "arabic-reshaper", "python-bidi"], check=False)


def _print_result(r):
    print(f"\n{r['spec'].name}")
    for q, v, u, unit, how in r["summary"]:
        print(f"  {q:<16}{_pm(v, u, unit):>26}   {how}")
    if r["n_empirical"]:
        print("  n from Eg (empirical): " + ",  ".join(f"{k}: {v:.2f}" for k, v in r["n_empirical"].items()))
    for w in r["warnings"]:
        print("  ! " + w)


def _safe(s):
    return re.sub(r"[^A-Za-z0-9_-]+", "_", s.rsplit(".", 1)[0])[:40]


def run_colab_app():
    import ipywidgets as W
    import matplotlib.pyplot as plt
    from IPython.display import display, clear_output
    from google.colab import files

    print(f"Phy-Lab UV-Vis Optical Analyzer v{VERSION}")
    print("Upload one or more spectra (.txt, .csv, .dat, .asc): wavelength with T, or T and R, or absorbance.")
    uploaded = files.upload()
    if not uploaded:
        print("No file uploaded."); return

    st = dict(description_width="170px"); lay = {"width": "460px"}
    thick = W.FloatText(value=0.0, description="Film thickness (nm):", style=st, layout=lay)
    trans = W.Dropdown(options=[("direct allowed (m = 2)", "direct"), ("indirect allowed (m = 1/2)", "indirect"),
                                ("direct forbidden (m = 2/3)", "direct-forbidden"),
                                ("indirect forbidden (m = 1/3)", "indirect-forbidden")],
                       value="direct", description="Transition:", style=st, layout=lay)
    meth = W.Dropdown(options=[("automatic (R-corrected when R is given)", "auto"),
                               ("R-corrected: ln[(1−R)²/T]", "r-corrected"), ("T only: −ln T", "t-only")],
                      value="auto", description="Absorption:", style=st, layout=lay)
    base = W.Dropdown(options=[("subtract transparent region", "transparent"), ("none", "none")],
                      value="transparent", description="Baseline:", style=st, layout=lay)
    nmod = W.Dropdown(options=[("film on substrate", "film-on-substrate"), ("single surface (bulk)", "single-surface"),
                               ("do not compute n", "none")], value="film-on-substrate",
                      description="n from R:", style=st, layout=lay)
    nsub = W.FloatText(value=1.46, description="Substrate index:", style=st, layout=lay)
    subs = W.Dropdown(options=[("not specified", "unknown"), ("ordinary glass (soda-lime)", "soda-lime"),
                               ("quartz / fused silica", "quartz"), ("none (free-standing)", "none")],
                      value="unknown", description="Substrate:", style=st, layout=lay)
    unit = W.Dropdown(options=[("automatic", None), ("nm", "nm"), ("µm", "um")], value=None,
                      description="Wavelength unit:", style=st, layout=lay)
    t_man = W.Checkbox(value=False, description="Set the Tauc window by hand", indent=False)
    t_win = W.FloatRangeSlider(value=(3.0, 3.5), min=0.5, max=6.5, step=0.01, readout_format=".2f",
                               description="Tauc window (eV):", style=st, layout={"width": "640px"})
    u_man = W.Checkbox(value=False, description="Set the Urbach window by hand", indent=False)
    u_win = W.FloatRangeSlider(value=(2.8, 3.1), min=0.5, max=6.5, step=0.01, readout_format=".2f",
                               description="Urbach window (eV):", style=st, layout={"width": "640px"})
    help_ = W.HTML("<small>Thickness 0 = unknown: Eg and Eu do not need it; α, k, ε and σ do. "
                   "The windows are chosen automatically unless set by hand; the chosen windows are printed "
                   "and shaded in the figures.</small>")
    src_tx = {n: W.Text(value="", description=(n if len(n) <= 24 else n[:22] + "…") + ":", style=st,
                        layout={"width": "640px"}, placeholder="optional: material, lab, paper or DOI")
              for n in uploaded}
    pick = W.Dropdown(options=list(uploaded), description="Show file:", style=st, layout={"width": "640px"})
    run_bt = W.Button(description="Analyze", button_style="primary")
    pdf_bt = W.Button(description="Download PDF report", button_style="primary", layout={"width": "220px"})
    pdf_ar_bt = W.Button(description="Arabic PDF report", button_style="primary", layout={"width": "220px"})
    png_bt = W.Button(description="Download figure (300 dpi)", button_style="success", layout={"width": "220px"})
    csv_bt = W.Button(description="Download tables (CSV)", button_style="info", layout={"width": "220px"})
    xls_bt = W.Button(description="Download Excel", button_style="info", layout={"width": "220px"})
    out = W.Output()
    state = {}

    def options():
        return dict(transition=trans.value, absorption=meth.value, baseline=base.value,
                    thickness_nm=thick.value if thick.value and thick.value > 0 else None,
                    n_model=nmod.value, n_substrate=nsub.value or 1.46, substrate=subs.value,
                    tauc_window=tuple(t_win.value) if t_man.value else None,
                    urbach_window=tuple(u_win.value) if u_man.value else None)

    def on_run(_=None):
        with out:
            clear_output(wait=True)
            o = options(); res = {}
            for name, content in uploaded.items():
                try:
                    sp = read_spectrum(name, content, unit.value)
                    sp.source = src_tx[name].value.strip()
                    res[name] = analyze(sp, **o)
                    print(f"✓ {name}: " + "; ".join(sp.notes))
                except Exception as e:  # noqa: BLE001
                    print(f"✗ {name}: {e}")
            if not res:
                return
            state["res"] = res
            r = res.get(pick.value) or next(iter(res.values()))
            figs = show_figures(r); plt.show(); state["fig"] = figs[0]; state["fig_name"] = _safe(r["spec"].name)
            _print_result(r)

    def stem():
        names = list(state["res"])
        return _safe(names[0]) if len(names) == 1 else f"{len(names)}_samples"

    def on_pdf(_, lang="en"):
        if "res" not in state:
            return
        path = f"UVVis_Report_{'AR_' if lang == 'ar' else ''}{stem()}.pdf"
        with out:
            if lang == "ar":
                _ensure_arabic()
            print("Building PDF report …")
            build_pdf_report(path, list(state["res"].values()), lang)
            print(f"Saved {path}")
        files.download(path)

    def on_png(_):
        if "fig" in state:
            p = f"UVVis_{state['fig_name']}.png"
            state["fig"].savefig(p, dpi=300, bbox_inches="tight")
            files.download(p)

    def on_csv(_):
        for name, r in state.get("res", {}).items():
            p = f"UVVis_{_safe(name)}.csv"
            write_csv(p, r); files.download(p)

    def on_xls(_):
        if "res" in state:
            p = f"UVVis_{stem()}.xlsx"
            write_excel(p, list(state["res"].values())); files.download(p)

    run_bt.on_click(on_run); pdf_bt.on_click(on_pdf); pdf_ar_bt.on_click(lambda b: on_pdf(b, "ar"))
    png_bt.on_click(on_png); csv_bt.on_click(on_csv); xls_bt.on_click(on_xls)
    pick.observe(lambda c: on_run(), names="value")
    display(W.VBox([W.HTML("<b>Sample</b>"), thick, subs, trans, help_,
                    W.HTML("<b>Processing</b>"), meth, base, nmod, nsub, unit,
                    W.HTML("<b>Fit windows</b>"), t_man, t_win, u_man, u_win,
                    W.HTML("<b>Sample source (optional, printed in the report)</b>"), *src_tx.values(), pick,
                    W.HBox([run_bt, pdf_bt, pdf_ar_bt]), W.HBox([png_bt, csv_bt, xls_bt])]), out)
    on_run()


# ============================================================ command line ===
def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=f"Phy-Lab UV-Vis Optical Analyzer v{VERSION}")
    ap.add_argument("files", nargs="+")
    ap.add_argument("--thickness", type=float, default=None, help="film thickness in nm")
    ap.add_argument("--transition", default="direct", choices=list(TRANSITIONS))
    ap.add_argument("--absorption", default="auto", choices=["auto", "r-corrected", "t-only"])
    ap.add_argument("--baseline", default="transparent", choices=["transparent", "none"])
    ap.add_argument("--n-model", default="film-on-substrate", choices=["film-on-substrate", "single-surface", "none"])
    ap.add_argument("--n-substrate", type=float, default=1.46)
    ap.add_argument("--substrate", default="unknown", choices=list(SUBSTRATES))
    ap.add_argument("--wl-unit", default=None, choices=["nm", "um"])
    ap.add_argument("--tauc-window", type=float, nargs=2, default=None, metavar=("E1", "E2"))
    ap.add_argument("--urbach-window", type=float, nargs=2, default=None, metavar=("E1", "E2"))
    ap.add_argument("--source", action="append", default=[],
                    help="sample source / reference printed in the report; repeat once per file, in order")
    ap.add_argument("--pdf", default=None, help="write the PDF report here")
    ap.add_argument("--lang", default="en", choices=["en", "ar"], help="report language")
    ap.add_argument("--csv", default=None, help="write the table of the first file here")
    ap.add_argument("--xlsx", default=None, help="write all tables to this Excel file")
    a = ap.parse_args(argv)
    results = []
    for i, p in enumerate(a.files):
        with open(p, "rb") as fh:
            sp = read_spectrum(os.path.basename(p), fh.read(), a.wl_unit)
        if i < len(a.source):
            sp.source = a.source[i]
        r = analyze(sp, thickness_nm=a.thickness, transition=a.transition, absorption=a.absorption,
                    baseline=a.baseline, n_model=a.n_model, n_substrate=a.n_substrate, substrate=a.substrate,
                    tauc_window=tuple(a.tauc_window) if a.tauc_window else None,
                    urbach_window=tuple(a.urbach_window) if a.urbach_window else None)
        results.append(r)
        _print_result(r)
    if a.csv:
        write_csv(a.csv, results[0])
    if a.xlsx:
        write_excel(a.xlsx, results)
    if a.pdf:
        build_pdf_report(a.pdf, results, a.lang); print("PDF:", a.pdf)


try:
    import google.colab  # noqa: F401
    _IN_COLAB = True
except ImportError:
    _IN_COLAB = False

if __name__ == "__main__":
    if _IN_COLAB:
        run_colab_app()
    else:
        main()
