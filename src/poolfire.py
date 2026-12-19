"""
poolfire.py - Model first principle pool fire (solid flame model) untuk tangki HSD.

Mata kuliah : Analisis Data Keselamatan Proses (ADKP) - Tugas Pengganti UAS
Model       : Solid flame, silinder miring (tilted cylinder), view factor numerik.

Alur perhitungan
    1. Diameter ekuivalen pool dari luas bund
    2. Mass burning flux (Burgess / Babrauskas)
    3. Tinggi api (Thomas) dan kemiringan api (AGA)
    4. Surface emissive power, SEP (Mudan & Croce atau fraksi radiasi)
    5. View factor numerik dari permukaan silinder api ke penerima
    6. Transmisivitas atmosfer (Brzustowski & Sommer)
    7. Fluks radiasi di penerima, q = SEP * tau * F
    8. Probabilitas fatalitas (probit Eisenberg)

Satuan: meter, kg, detik, kW/m2, MJ/kg, kecuali disebut lain.
Sistem koordinat: pusat pool di (0, 0, 0); x ke timur, y ke utara, z ke atas.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

G = 9.81  # m/s2

# --------------------------------------------------------------------------
# Data masukan
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Fuel:
    """Sifat bahan bakar. Nilai default = HSD (diesel); verifikasi dengan sumber."""

    name: str = "HSD (diesel)"
    dHc: float = 44.4          # MJ/kg, kalor pembakaran
    m_inf: float = 0.045       # kg/m2.s, mass burning flux untuk pool berdiameter tak hingga
    k_beta: float = 2.1        # 1/m, konstanta ekstingsi-beam (Burgess/Babrauskas)
    rho_vap: float = 4.4       # kg/m3, densitas uap pada titik didih (untuk bilangan u*)


@dataclass(frozen=True)
class Scenario:
    """Skenario pool fire dalam bund (kasus terburuk: seluruh bund terbakar)."""

    bund_L: float = 50.0       # m, panjang bund
    bund_W: float = 50.0       # m, lebar bund
    fuel: Fuel = field(default_factory=Fuel)
    wind: float = 3.0          # m/s, kecepatan angin
    wind_to_deg: float = 0.0   # derajat, arah angin MENUJU (0 = ke +x/timur, 90 = ke +y/utara)
    T_C: float = 30.0          # suhu udara, derajat C
    RH: float = 0.75           # kelembapan relatif (0-1)
    sep_method: str = "mudan_croce"   # "mudan_croce" atau "fraction"
    rad_fraction: float = 0.15        # dipakai bila sep_method == "fraction"

    def with_(self, **kw) -> "Scenario":
        return replace(self, **kw)


@dataclass(frozen=True)
class Flame:
    """Hasil geometri dan keluaran energi api."""

    D: float          # m, diameter pool ekuivalen
    m_flux: float     # kg/m2.s
    H: float          # m, panjang api (sepanjang sumbu)
    ustar: float      # -, kecepatan angin tanpa dimensi
    tilt: float       # rad, sudut kemiringan dari vertikal
    phi: float        # rad, arah kemiringan (menuju downwind)
    SEP: float        # kW/m2
    Q: float          # MW, laju pelepasan kalor
    tau0: float = 1.0


# --------------------------------------------------------------------------
# Sifat fisik dan korelasi
# --------------------------------------------------------------------------


def pool_diameter(area: float) -> float:
    """Diameter lingkaran ekuivalen dengan luas bund."""
    return math.sqrt(4.0 * area / math.pi)


def air_density(T_C: float) -> float:
    """Densitas udara (gas ideal, 1 atm), kg/m3."""
    return 101325.0 * 0.02897 / (8.314 * (T_C + 273.15))


def water_vapor_pressure(T_C: float, RH: float) -> float:
    """Tekanan parsial uap air (Pa), persamaan Magnus."""
    p_sat = 610.94 * math.exp(17.625 * T_C / (T_C + 243.04))
    return RH * p_sat


def burning_flux(fuel: Fuel, D: float) -> float:
    """Mass burning flux (Burgess/Babrauskas): m'' = m_inf (1 - exp(-k_beta D))."""
    return fuel.m_inf * (1.0 - math.exp(-fuel.k_beta * D))


def thomas_flame(fuel: Fuel, D: float, m_flux: float, wind: float, T_C: float):
    """Panjang api (Thomas) dan u*. Mengembalikan (H, ustar).

    u* < 1  : korelasi Thomas tanpa angin   H/D = 42 [m''/(rho_a sqrt(gD))]^0.61
    u* >= 1 : korelasi Thomas dengan angin  H/D = 55 [m''/(rho_a sqrt(gD))]^0.67 (u*)^-0.21
    u* = u_w / (g m'' D / rho_v)^(1/3)
    """
    rho_a = air_density(T_C)
    ustar = wind / (G * m_flux * D / fuel.rho_vap) ** (1.0 / 3.0)
    x = m_flux / (rho_a * math.sqrt(G * D))
    if ustar < 1.0:
        H = D * 42.0 * x ** 0.61
    else:
        H = D * 55.0 * x ** 0.67 * ustar ** (-0.21)
    return H, ustar


def aga_tilt(ustar: float) -> float:
    """Sudut kemiringan api dari vertikal (rad), korelasi AGA: cos(theta)=1 (u*<1) atau 1/sqrt(u*)."""
    if ustar < 1.0:
        return 0.0
    return math.acos(1.0 / math.sqrt(ustar))


def sep_mudan_croce(D: float, sep_max: float = 140.0, sep_smoke: float = 20.0, s: float = 0.12) -> float:
    """SEP rata-rata (kW/m2), Mudan & Croce: pool besar -> api berasap, SEP menurun."""
    return sep_max * math.exp(-s * D) + sep_smoke * (1.0 - math.exp(-s * D))


def sep_from_fraction(frac: float, m_flux: float, dHc: float, D: float, H: float) -> float:
    """SEP (kW/m2) dari fraksi radiasi: SEP = f * Q / A_permukaan_api (silinder + tutup atas)."""
    A_pool = math.pi * D ** 2 / 4.0
    Q = m_flux * dHc * 1e3 * A_pool           # kW
    A_flame = math.pi * D * H + A_pool
    return frac * Q / A_flame


def compute_flame(scn: Scenario) -> Flame:
    """Hitung geometri dan keluaran api dari skenario."""
    D = pool_diameter(scn.bund_L * scn.bund_W)
    m = burning_flux(scn.fuel, D)
    H, ustar = thomas_flame(scn.fuel, D, m, scn.wind, scn.T_C)
    tilt = aga_tilt(ustar)
    if scn.sep_method == "mudan_croce":
        sep = sep_mudan_croce(D)
    elif scn.sep_method == "fraction":
        sep = sep_from_fraction(scn.rad_fraction, m, scn.fuel.dHc, D, H)
    else:
        raise ValueError("sep_method harus 'mudan_croce' atau 'fraction'")
    Q = m * scn.fuel.dHc * (math.pi * D ** 2 / 4.0)  # MW
    return Flame(D=D, m_flux=m, H=H, ustar=ustar, tilt=tilt,
                 phi=math.radians(scn.wind_to_deg), SEP=sep, Q=Q)


# --------------------------------------------------------------------------
# Geometri permukaan api dan view factor numerik
# --------------------------------------------------------------------------


def _axis(tilt: float, phi: float) -> np.ndarray:
    """Vektor satuan sumbu api (arah dari alas pool menuju puncak api)."""
    return np.array([math.sin(tilt) * math.cos(phi), math.sin(tilt) * math.sin(phi), math.cos(tilt)])


def build_surface(flame: Flame, n_ang: int = 96, n_h: int = 48, n_r: int = 24):
    """Diskretisasi permukaan emisi api menjadi elemen kecil.

    Bentuk api: silinder miring (oblique) - alas berupa lingkaran pool di bidang tanah (z = 0),
    puncak berupa cakram horizontal yang bergeser sejauh H sin(tilt) ke arah downwind pada
    ketinggian H cos(tilt). Seluruh api berada di atas tanah. Bentuk ini cembung.

    Mengembalikan (P, N, dA): titik pusat elemen, normal keluar, dan luas elemen
    (selimut + tutup atas; alas menempel di tanah sehingga tidak memancar).
    """
    R, L = flame.D / 2.0, flame.H
    a = _axis(flame.tilt, flame.phi)
    dal = 2.0 * math.pi / n_ang
    al = (np.arange(n_ang) + 0.5) * dal
    zero = np.zeros_like(al)
    radial = np.stack([np.cos(al), np.sin(al), zero], axis=1)       # (n_ang, 3)
    tang = np.stack([-np.sin(al), np.cos(al), zero], axis=1)

    # selimut: P = R*radial + s*a ; normal = (t x a)/|t x a| diarahkan keluar
    s_ = (np.arange(n_h) + 0.5) * (L / n_h)
    P_side = R * radial[:, None, :] + s_[None, :, None] * a[None, None, :]
    nv = np.cross(tang, a[None, :])
    mag = np.linalg.norm(nv, axis=1)
    nv = nv / mag[:, None]
    nv = np.where(((nv * radial).sum(axis=1) < 0)[:, None], -nv, nv)
    N_side = np.broadcast_to(nv[:, None, :], P_side.shape)
    dA_side = np.broadcast_to((R * dal * (L / n_h) * mag)[:, None], P_side.shape[:2])

    # tutup atas: cakram horizontal pada puncak
    dr = R / n_r
    r = (np.arange(n_r) + 0.5) * dr
    P_top = L * a[None, None, :] + r[None, :, None] * radial[:, None, :]
    N_top = np.broadcast_to(np.array([0.0, 0.0, 1.0])[None, None, :], P_top.shape)
    dA_top = np.broadcast_to((r * dr * dal)[None, :], P_top.shape[:2])

    P = np.concatenate([P_side.reshape(-1, 3), P_top.reshape(-1, 3)])
    N = np.concatenate([N_side.reshape(-1, 3), N_top.reshape(-1, 3)])
    dA = np.concatenate([dA_side.reshape(-1), dA_top.reshape(-1)])
    return P, N, dA


def view_factor(targets: np.ndarray, normals: np.ndarray, surf, chunk: int = 400) -> np.ndarray:
    """View factor diferensial dari permukaan api ke elemen penerima.

    F = sum( cos(th_s) cos(th_t) dA / (pi r^2) ), hanya elemen yang saling berhadapan.
    Silinder bersifat cembung, sehingga elemen yang menghadap penerima pasti terlihat.
    """
    P, N, dA = surf
    targets = np.atleast_2d(targets).astype(float)
    normals = np.atleast_2d(normals).astype(float)
    out = np.empty(len(targets))
    for i in range(0, len(targets), chunk):
        t = targets[i:i + chunk, None, :]
        r = P[None, :, :] - t
        d2 = np.einsum("cnk,cnk->cn", r, r)
        d = np.sqrt(d2)
        cs = -np.einsum("cnk,nk->cn", r, N) / d
        ct = np.einsum("cnk,ck->cn", r, normals[i:i + chunk]) / d
        f = np.clip(cs, 0, None) * np.clip(ct, 0, None) * dA[None, :] / (math.pi * d2)
        out[i:i + chunk] = f.sum(axis=1)
    return out


def view_factor_mc(target, normal, flame: Flame, n_rays: int = 400_000, seed: int = 42) -> float:
    """View factor lewat ray casting Monte Carlo (cosine-weighted) - dipakai HANYA untuk validasi.

    Independen dari integrasi permukaan: F = fraksi sinar berbobot-cosinus dari penerima yang mengenai api.
    """
    rng = np.random.default_rng(seed)
    n = np.asarray(normal, float)
    n /= np.linalg.norm(n)
    ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(n, ref)
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    r1, r2 = rng.random(n_rays), rng.random(n_rays)
    rad, ph = np.sqrt(r1), 2 * math.pi * r2
    d = (rad * np.cos(ph))[:, None] * u + (rad * np.sin(ph))[:, None] * v + np.sqrt(1 - r1)[:, None] * n

    R = flame.D / 2.0
    a = _axis(flame.tilt, flame.phi)
    h = flame.H * a[2]                    # tinggi vertikal api
    sh = a[:2] / a[2]                     # geser (shear): silinder miring -> silinder tegak
    p = np.asarray(target, float)
    ps = np.array([p[0] - p[2] * sh[0], p[1] - p[2] * sh[1], p[2]])
    ds = d.copy()
    ds[:, 0] -= d[:, 2] * sh[0]
    ds[:, 1] -= d[:, 2] * sh[1]
    INF = np.inf

    # selimut silinder tegak (jari-jari R) pada 0 <= z <= h
    A = ds[:, 0] ** 2 + ds[:, 1] ** 2
    B = 2.0 * (ps[0] * ds[:, 0] + ps[1] * ds[:, 1])
    C = ps[0] ** 2 + ps[1] ** 2 - R ** 2
    disc = B ** 2 - 4 * A * C
    ok = (disc >= 0) & (A > 1e-12)
    sq = np.sqrt(np.where(ok, disc, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = (-B - sq) / (2 * A)
        t2 = (-B + sq) / (2 * A)
    t_side = np.full(n_rays, INF)
    for t in (t1, t2):
        z_hit = ps[2] + t * ds[:, 2]
        good = ok & (t > 1e-9) & (z_hit >= 0) & (z_hit <= h)
        t_side = np.where(good & (t < t_side), t, t_side)

    # tutup atas (z = h) dan alas (z = 0)
    def cap(z_plane):
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (z_plane - ps[2]) / ds[:, 2]
        hx = ps[0] + t * ds[:, 0]
        hy = ps[1] + t * ds[:, 1]
        good = (np.abs(ds[:, 2]) > 1e-12) & (t > 1e-9) & (hx ** 2 + hy ** 2 <= R ** 2)
        return np.where(good, t, INF)

    t_top, t_base = cap(h), cap(0.0)
    t_first = np.minimum(t_side, t_top)
    hit = np.isfinite(t_first) & (t_first < t_base - 1e-12)
    return float(hit.mean())


# --------------------------------------------------------------------------
# Transmisivitas, fluks, dan efek ke manusia
# --------------------------------------------------------------------------


def transmissivity(path: np.ndarray, T_C: float, RH: float) -> np.ndarray:
    """Transmisivitas atmosfer (Brzustowski & Sommer): tau = 2.02 (Pw x)^-0.09, dibatasi <= 1."""
    pw = water_vapor_pressure(T_C, RH)
    x = np.maximum(path, 1.0)
    return np.minimum(1.0, 2.02 * (pw * x) ** (-0.09))


def flame_centroid(flame: Flame) -> np.ndarray:
    return 0.5 * flame.H * _axis(flame.tilt, flame.phi)


def radiant_flux(targets: np.ndarray, scn: Scenario, flame: Flame | None = None,
                 surf=None, mesh=(96, 48, 24)) -> dict:
    """Fluks radiasi (kW/m2) di titik-titik penerima.

    Mengembalikan dict: Fv, Fh, Fmax, tau, q_v (penerima vertikal menghadap api),
    q_h (penerima horizontal), q_max (orientasi terburuk, sqrt(Fv^2+Fh^2)).
    """
    flame = flame or compute_flame(scn)
    surf = surf or build_surface(flame, *mesh)
    T = np.atleast_2d(targets).astype(float)
    c = flame_centroid(flame)
    horiz = np.stack([c[0] - T[:, 0], c[1] - T[:, 1], np.zeros(len(T))], axis=1)
    nrm = np.linalg.norm(horiz, axis=1, keepdims=True)
    nrm[nrm == 0] = 1.0
    n_v = horiz / nrm
    n_h = np.tile(np.array([0.0, 0.0, 1.0]), (len(T), 1))
    Fv = view_factor(T, n_v, surf)
    Fh = view_factor(T, n_h, surf)
    Fmax = np.hypot(Fv, Fh)
    path = np.linalg.norm(T - c[None, :], axis=1) - flame.D / 2.0
    tau = transmissivity(path, scn.T_C, scn.RH)
    k = flame.SEP * tau
    return dict(Fv=Fv, Fh=Fh, Fmax=Fmax, tau=tau, q_v=k * Fv, q_h=k * Fh, q_max=k * Fmax)


def fatality_probability(q_kW: np.ndarray, t_s: float = 30.0) -> np.ndarray:
    """Probabilitas fatalitas (probit Eisenberg): Pr = -14.9 + 2.56 ln(t q^(4/3) / 1e4), q [W/m2], t [s]."""
    q = np.asarray(q_kW, float) * 1e3
    with np.errstate(divide="ignore", invalid="ignore"):
        pr = -14.9 + 2.56 * np.log(t_s * q ** (4.0 / 3.0) / 1e4)
    pr = np.where(q > 0, pr, -np.inf)
    from math import erf
    return np.array([0.5 * (1 + erf((p - 5.0) / math.sqrt(2.0))) if np.isfinite(p) else 0.0
                     for p in np.atleast_1d(pr)])


def threshold_distance(scn: Scenario, q_thr: float, direction_deg: float, flame: Flame | None = None,
                       surf=None, z: float = 1.5, d_max: float = 800.0, step: float = 2.0) -> float:
    """Jarak (m) dari TEPI POOL sampai fluks q_max turun di bawah q_thr, sepanjang arah tertentu.

    direction_deg: arah dari pusat pool, 0 = +x, 90 = +y. Mengembalikan 0 bila tidak terlampaui sama sekali,
    dan nan bila masih terlampaui pada d_max.
    """
    flame = flame or compute_flame(scn)
    surf = surf or build_surface(flame)
    R = flame.D / 2.0
    d = np.arange(R + 1.0, d_max, step)
    ang = math.radians(direction_deg)
    T = np.stack([d * math.cos(ang), d * math.sin(ang), np.full_like(d, z)], axis=1)
    q = radiant_flux(T, scn, flame, surf)["q_max"]
    above = np.where(q >= q_thr)[0]
    if len(above) == 0:
        return 0.0
    i = above[-1]
    if i == len(d) - 1:
        return float("nan")
    # interpolasi linear antara titik i (di atas ambang) dan i+1 (di bawah ambang)
    frac = (q[i] - q_thr) / (q[i] - q[i + 1])
    return float(d[i] + frac * step - R)
