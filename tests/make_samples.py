"""Synthetic UV-Vis spectra with known answers -> tests/data/ (answer key: truth.json).
Optics: incoherent stack air | film (d, n, α) | thick transparent substrate | air, Fresnel intensities
at normal incidence; absorption: direct (or indirect) edge with an Urbach tail joined smoothly below it."""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data")
os.makedirs(OUT, exist_ok=True)
HC = 1239.841984


def alpha_model(E, Eg, Eu, A0, kind="direct"):
    """α (cm⁻¹). Direct: A0·sqrt(E−Eg)/E; indirect: A0·(E−Eg)²/E. Below the join point Ej
    α = α(Ej)·exp((E−Ej)/Eu); Ej chosen where the two logarithmic slopes are equal."""
    if kind == "direct":
        f = lambda e: A0 * np.sqrt(np.clip(e - Eg, 0, None)) / e
        Ej = Eg + Eu / 2 / (1 - Eu / (2 * Eg)) if Eu < Eg else Eg + Eu / 2
    else:
        f = lambda e: A0 * np.clip(e - Eg, 0, None) ** 2 / e
        Ej = Eg + 2 * Eu
    aj = float(f(np.array([Ej]))[0])
    return np.where(E >= Ej, f(E), aj * np.exp((E - Ej) / Eu))


def fres(n1, n2):
    return ((n1 - n2) / (n1 + n2)) ** 2


def stack(R, x, Rb, Tb):
    """Interface (R, T = 1−R, symmetric) + layer transmission x + back stack (Rb, Tb)."""
    den = 1 - R * Rb * x ** 2
    return R + (1 - R) ** 2 * x ** 2 * Rb / den, (1 - R) * x * Tb / den


def film_on_substrate(wl, d_nm, n_f, alpha, n_s=1.46):
    R3 = fres(n_s, 1.0)
    Rb, Tb = stack(fres(n_f, n_s), 1.0, R3, 1 - R3)              # film|substrate, substrate, substrate|air
    x = np.exp(-alpha * d_nm * 1e-7)
    return stack(fres(1.0, n_f), x, Rb, Tb)


wl = np.arange(800, 199, -2.0); E = HC / wl
truth, rng = {}, np.random.default_rng(7)


def save(name, cols, header, sep=",", note=""):
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
        if header:
            f.write(sep.join(header) + "\n")
        for row in zip(*cols):
            f.write(sep.join(f"{v:.5g}" for v in row) + "\n")


def noisy(v, s):
    return v + rng.normal(0, s, v.shape)


# S1: direct gap film on quartz, T and R in %, ordinary header
a = alpha_model(E, 4.30, 0.120, 4.0e5)
R, T = film_on_substrate(wl, 300, 1.90, a)
save("S1_direct_Eg4.30_Eu120_d300nm.csv", [wl, noisy(R * 100, 0.02), noisy(T * 100, 0.03)],
     ["Wavelength (nm)", "R (%)", "T (%)"])
truth["S1"] = dict(Eg=4.30, Eu=120, d=300, n=1.90, transition="direct")

# S2: indirect gap 3.20 eV, T only, fraction, tab separated, no header
a = alpha_model(E, 3.20, 0.060, 6.0e5, "indirect")
R, T = film_on_substrate(wl, 400, 2.30, a)
save("S2_indirect_Eg3.20_Eu60_Tonly.txt", [wl, noisy(T, 0.0003)], None, "\t")
truth["S2"] = dict(Eg=3.20, Eu=60, d=400, transition="indirect")

# S3: thick film: the edge runs into the detector floor (T clipped at 0.0015 %)
a = alpha_model(E, 4.30, 0.120, 4.0e5)
R, T = film_on_substrate(wl, 3000, 1.90, a)
T = np.maximum(T, 1.5e-5)
save("S3_saturated_Eg4.30_Eu120_d3000nm.dat", [wl, R * 100, T * 100], ["", "R", "T"], "\t")
truth["S3"] = dict(Eg=4.30, Eu=120, d=3000, transition="direct")

# S4: absorbance file, µm wavelength, direct gap 2.40 eV (CdS-like), sharp tail 40 meV
a = alpha_model(E, 2.40, 0.040, 1.5e5)
R, T = film_on_substrate(wl, 200, 2.50, a)
save("S4_absorbance_um_Eg2.40_Eu40.csv", [wl / 1000, -np.log10(T)], ["wavelength_um", "Absorbance"])
truth["S4"] = dict(Eg=2.40, Eu=40, d=200, transition="direct")

json.dump(truth, open(os.path.join(OUT, "truth.json"), "w"), indent=1)
print("samples:", sorted(os.listdir(OUT)))
