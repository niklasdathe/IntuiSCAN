"""Sequential real ray tracer (numpy, vectorised).

Surfaces: conic (sphere k=0, plane c=0) with optional even-asphere terms, low-order
Zernike form error and a sinusoidal ripple; plane / conic mirrors; ideal paraxial lenses;
dummy / stop planes.  Each surface has its own local frame (origin + rotation), so
decenters and tilts of single surfaces, fold mirrors and coordinate breaks are exact.
Apertures (circular, rectangular, elliptical) vignette rays.  Optical path length is
accumulated for wavefront (OPD) calculations.

Conventions
-----------
* Global frame = scanner frame (X radial, Y along the optical path, Z along the
  spindle), mm.
* Local surface frame: local z = surface axis (normal at the vertex), local x, y span
  the vertex tangent plane.  Sag z = s(x, y); curvature c > 0 = centre of curvature on
  the +z side (towards where the light goes for the unfolded axis).
* Refraction: vector form of Snell's law; reflection: d' = d - 2 (d.n) n.
  Reference: e.g. Welford, Aberrations of Optical Systems (1986) ch. 4; Spencer &
  Murty, JOSA 52, 672 (1962) for the conic intersection.

Re-exports the material models from materials.py.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from .materials import Material, MATERIALS, get as get_material, AIR  # noqa: F401  (re-export)
from . import materials  # noqa: F401


# ------------------------------------------------------------------ geometry helpers

def rot_x(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def rot_y(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def rot_z(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def zernike_sag(coeffs, x, y, rnorm):
    """Low-order form error (fringe-Zernike numbering, sag in mm).

    coeffs: dict {name: amplitude_mm} with names
      'power' (2r^2-1), 'astig0' r^2 cos2t, 'astig45' r^2 sin2t, 'coma_x' (3r^3-2r) cos t,
      'coma_y' (3r^3-2r) sin t, 'trefoil_x' r^3 cos3t, 'trefoil_y' r^3 sin3t,
      'sph' 6r^4-6r^2+1.
    """
    u = x / rnorm
    v = y / rnorm
    r2 = u * u + v * v
    out = np.zeros_like(x)
    for k, a in coeffs.items():
        if a == 0:
            continue
        if k == "power":
            out += a * (2 * r2 - 1)
        elif k == "astig0":
            out += a * (u * u - v * v)
        elif k == "astig45":
            out += a * (2 * u * v)
        elif k == "coma_x":
            out += a * (3 * r2 - 2) * u
        elif k == "coma_y":
            out += a * (3 * r2 - 2) * v
        elif k == "trefoil_x":
            out += a * (u ** 3 - 3 * u * v * v)
        elif k == "trefoil_y":
            out += a * (3 * u * u * v - v ** 3)
        elif k == "sph":
            out += a * (6 * r2 * r2 - 6 * r2 + 1)
        else:
            raise KeyError(k)
    return out


def zernike_grad(coeffs, x, y, rnorm, eps=1e-4):
    gx = (zernike_sag(coeffs, x + eps, y, rnorm) - zernike_sag(coeffs, x - eps, y, rnorm)) / (2 * eps)
    gy = (zernike_sag(coeffs, x, y + eps, rnorm) - zernike_sag(coeffs, x, y - eps, rnorm)) / (2 * eps)
    return gx, gy


# ------------------------------------------------------------------ surfaces

@dataclass
class Surface:
    name: str
    origin: np.ndarray                      # (3,) global position of the vertex
    R: np.ndarray                           # (3,3) columns = local x, y, z in global
    c: float = 0.0                          # curvature 1/mm
    k: float = 0.0                          # conic constant
    asph: tuple = ()                        # (A4, A6, ...) even asphere, mm^(1-2i)
    form: dict = field(default_factory=dict)  # Zernike form error (mm)
    form_rnorm: float = 1.0
    ripple: tuple = ()                      # (amplitude_mm, period_mm, angle_rad, phase)
    kind: str = "refract"                   # refract | reflect | dummy | ideal
    f_ideal: float = 0.0                    # focal length for kind == 'ideal'
    material: Material | None = None        # medium AFTER the surface (None = unchanged)
    T_C: float = 20.0                       # temperature of the medium after (for n)
    aperture: tuple | None = None           # ('circ', r) | ('rect', hx, hy) | ('ell', ax, ay)
    ap_offset: tuple = (0.0, 0.0)           # aperture centre in local coords
    is_stop: bool = False
    is_image: bool = False
    normal_fn: object = None                # optional callable(q_local) -> unit normals (Fresnel facets)

    # -- sag and gradient in local coordinates
    def extra(self):
        return bool(self.asph) or bool(self.form) or bool(self.ripple)

    def sag(self, x, y):
        r2 = x * x + y * y
        c, k = self.c, self.k
        arg = np.clip(1 - (1 + k) * c * c * r2, 0, None)
        z = c * r2 / (1 + np.sqrt(arg))
        for i, a in enumerate(self.asph):
            z = z + a * r2 ** (i + 2)
        if self.form:
            z = z + zernike_sag(self.form, x, y, self.form_rnorm)
        if self.ripple:
            A, p, ang, ph = self.ripple
            z = z + A * np.cos(2 * np.pi * (x * np.cos(ang) + y * np.sin(ang)) / p + ph)
        return z

    def grad(self, x, y):
        r2 = x * x + y * y
        c, k = self.c, self.k
        arg = np.clip(1 - (1 + k) * c * c * r2, 1e-12, None)
        dzdr_over_r = c / np.sqrt(arg)
        gx = dzdr_over_r * x
        gy = dzdr_over_r * y
        for i, a in enumerate(self.asph):
            n = i + 2
            g = a * 2 * n * r2 ** (n - 1)
            gx = gx + g * x
            gy = gy + g * y
        if self.form:
            fx, fy = zernike_grad(self.form, x, y, self.form_rnorm)
            gx, gy = gx + fx, gy + fy
        if self.ripple:
            A, p, ang, ph = self.ripple
            w = 2 * np.pi / p
            s = -A * w * np.sin(w * (x * np.cos(ang) + y * np.sin(ang)) + ph)
            gx, gy = gx + s * np.cos(ang), gy + s * np.sin(ang)
        return gx, gy

    def to_local(self, P, D):
        return (P - self.origin) @ self.R, D @ self.R

    def to_global(self, p, d):
        return p @ self.R.T + self.origin, d @ self.R.T

    def intersect(self, p, d):
        """Ray parameter t to the surface (local coords). Returns t (nan if missed)."""
        c, k = self.c, self.k
        dz = d[:, 2]
        if c == 0.0:
            t = -p[:, 2] / dz
        else:
            A = c * (d[:, 0] ** 2 + d[:, 1] ** 2 + (1 + k) * dz ** 2)
            B = c * (p[:, 0] * d[:, 0] + p[:, 1] * d[:, 1] + (1 + k) * p[:, 2] * dz) - dz
            C = c * (p[:, 0] ** 2 + p[:, 1] ** 2 + (1 + k) * p[:, 2] ** 2) - 2 * p[:, 2]
            disc = B * B - A * C
            bad = disc < 0
            disc = np.where(bad, 0, disc)
            den = B - np.sign(dz) * np.sqrt(disc)
            t = -C / den
            t = np.where(bad, np.nan, t)
        if self.extra():
            for _ in range(8):
                q = p + t[:, None] * d
                g = q[:, 2] - self.sag(q[:, 0], q[:, 1])
                gx, gy = self.grad(q[:, 0], q[:, 1])
                dg = d[:, 2] - gx * d[:, 0] - gy * d[:, 1]
                t = t - g / dg
        return t

    def normal(self, q):
        if self.normal_fn is not None:
            return self.normal_fn(q)
        gx, gy = self.grad(q[:, 0], q[:, 1])
        n = np.stack([-gx, -gy, np.ones_like(gx)], axis=1)
        return n / np.linalg.norm(n, axis=1, keepdims=True)

    def inside_aperture(self, q):
        if self.aperture is None:
            return np.ones(len(q), bool)
        x = q[:, 0] - self.ap_offset[0]
        y = q[:, 1] - self.ap_offset[1]
        a = self.aperture
        if a[0] == "circ":
            return x * x + y * y <= a[1] ** 2
        if a[0] == "rect":
            return (np.abs(x) <= a[1]) & (np.abs(y) <= a[2])
        if a[0] == "ell":
            return (x / a[1]) ** 2 + (y / a[2]) ** 2 <= 1
        raise ValueError(a)


# ------------------------------------------------------------------ rays


@dataclass
class Rays:
    P: np.ndarray            # (N,3) global positions
    D: np.ndarray            # (N,3) unit directions
    alive: np.ndarray        # (N,) bool
    opl: np.ndarray          # (N,) accumulated optical path length, mm
    n: np.ndarray            # (N,) current refractive index
    T: np.ndarray = None     # (N,) Fresnel power transmission product (unpolarised)

    @staticmethod
    def make(P, D, n0=1.0):
        P = np.atleast_2d(np.asarray(P, float)).copy()
        D = np.atleast_2d(np.asarray(D, float)).copy()
        P, D = np.broadcast_arrays(P, D)
        P, D = P.copy(), D.copy()
        D /= np.linalg.norm(D, axis=1, keepdims=True)
        N = len(P)
        return Rays(P, D, np.ones(N, bool), np.zeros(N), np.full(N, float(n0)), np.ones(N))


def snell(d, nrm, mu):
    """Vector Snell's law. d (N,3) unit, nrm (N,3) unit, mu = n1/n2 (N,) .

    Reference: Snell's law n1 sin i = n2 sin r with the refracted ray in the plane of
    incidence (Hecht, Optics, 5th ed., 4.4).  Returns (d', tir_mask)."""
    cos_i = np.sum(d * nrm, axis=1)
    nrm = np.where(cos_i[:, None] < 0, -nrm, nrm)
    cos_i = np.abs(cos_i)
    kk = 1 - mu * mu * (1 - cos_i * cos_i)
    tir = kk < 0
    kk = np.where(tir, 0, kk)
    dp = mu[:, None] * d + (np.sqrt(kk) - mu * cos_i)[:, None] * nrm
    return dp, tir


def fresnel_T(d, dp, nrm, n1, n2):
    """Unpolarised Fresnel power transmittance (Hecht, Optics 5th ed., eqs. 4.42-4.43,
    4.60-4.61): T = 1 - (Rs + Rp)/2."""
    ci = np.abs(np.sum(d * nrm, axis=1))
    ct = np.abs(np.sum(dp * nrm, axis=1))
    rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
    rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct)
    return 1 - 0.5 * (rs * rs + rp * rp)


def reflect(d, nrm):
    return d - 2 * np.sum(d * nrm, axis=1)[:, None] * nrm


# ------------------------------------------------------------------ system


class OpticalSystem:
    def __init__(self, surfaces, lam_um=0.525, n_object=1.0, name=""):
        self.surfaces = list(surfaces)
        self.lam_um = lam_um
        self.n_object = n_object
        self.name = name

    def index_after(self, i, n_before, lam_um):
        s = self.surfaces[i]
        if s.kind == "reflect" or s.material is None:
            return n_before
        return np.full_like(n_before, float(s.material.n(lam_um, s.T_C)))

    def stop_index(self):
        for i, s in enumerate(self.surfaces):
            if s.is_stop:
                return i
        raise ValueError("no stop")

    def trace(self, rays: Rays, lam_um=None, upto=None, clip=True, history=False):
        lam = self.lam_um if lam_um is None else lam_um
        hist = [rays.P.copy()] if history else None
        last = len(self.surfaces) if upto is None else upto + 1
        for i in range(last):
            s = self.surfaces[i]
            p, d = s.to_local(rays.P, rays.D)
            t = s.intersect(p, d)
            miss = ~np.isfinite(t)
            t = np.where(miss, 0, t)
            q = p + t[:, None] * d
            rays.opl = rays.opl + rays.n * t
            alive = rays.alive & ~miss
            if clip:
                alive &= s.inside_aperture(q)
            if s.kind == "refract":
                n2 = self.index_after(i, rays.n, lam)
                nrm = s.normal(q)
                d_in = d
                d, tir = snell(d, nrm, rays.n / n2)
                if not np.allclose(n2, rays.n):
                    rays.T = rays.T * fresnel_T(d_in, d, nrm, rays.n, n2)
                alive &= ~tir
                rays.n = n2
            elif s.kind == "reflect":
                nrm = s.normal(q)
                d = reflect(d, nrm)
            elif s.kind == "ideal":
                # ideal thin lens: slopes change by -x/f (paraxial-perfect)
                sx = d[:, 0] / d[:, 2] - q[:, 0] / s.f_ideal
                sy = d[:, 1] / d[:, 2] - q[:, 1] / s.f_ideal
                d = np.stack([sx, sy, np.ones_like(sx)], 1)
                d /= np.linalg.norm(d, axis=1, keepdims=True)
                rays.opl = rays.opl - (q[:, 0] ** 2 + q[:, 1] ** 2) / (2 * s.f_ideal)
            rays.P, rays.D = s.to_global(q, d)
            rays.alive = alive
            if history:
                hist.append(rays.P.copy())
        return (rays, hist) if history else rays

    # -- helpers in the local frame of a surface
    def local_hit(self, rays, i):
        s = self.surfaces[i]
        p, d = s.to_local(rays.P, rays.D)
        return p, d

    def aim(self, P0, targets, surf_index, D0=None, lam_um=None, iters=12, tol=1e-9):
        """Find directions from object points P0 (N,3) so that rays hit surface
        `surf_index` at local (x, y) = targets (N,2).  Damped Newton with a finite
        difference Jacobian on the direction slopes; apertures are ignored."""
        P0 = np.atleast_2d(P0)
        N = len(P0)
        axis = self.surfaces[0].R[:, 2]
        e1 = self.surfaces[0].R[:, 0]
        e2 = self.surfaces[0].R[:, 1]
        if D0 is None:
            a = np.zeros((N, 2))
        else:
            D0 = np.atleast_2d(D0)
            a = np.stack([D0 @ e1 / (D0 @ axis), D0 @ e2 / (D0 @ axis)], 1)

        def dirs(a):
            D = axis[None] + a[:, :1] * e1[None] + a[:, 1:2] * e2[None]
            return D / np.linalg.norm(D, axis=1, keepdims=True)

        def hit(a):
            r = self.trace(Rays.make(P0, dirs(a), self.n_object), lam_um, upto=surf_index, clip=False)
            q, _ = self.surfaces[surf_index].to_local(r.P, r.D)
            return q[:, :2]

        h = 1e-6
        for _ in range(iters):
            q = hit(a)
            err = q - targets
            if np.nanmax(np.abs(err)) < tol:
                break
            qx = hit(a + np.array([h, 0]))
            qy = hit(a + np.array([0, h]))
            J = np.stack([(qx - q) / h, (qy - q) / h], axis=2)   # (N,2,2)
            bad = ~np.all(np.isfinite(J), axis=(1, 2)) | ~np.all(np.isfinite(err), axis=1)
            J = np.where(bad[:, None, None], np.eye(2)[None], J)
            err = np.where(bad[:, None], 0.0, err)
            det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
            J = np.where((np.abs(det) < 1e-300)[:, None, None], np.eye(2)[None], J)
            step = np.linalg.solve(J, err[..., None])[..., 0]
            a = a - step
        return dirs(a)


# ------------------------------------------------------------------ layout builder


class Layout:
    """Walk along the optical axis and place surfaces.

    The current frame (origin o, rotation R) moves by `gap` along its local z before
    each surface.  Per-surface decenter/tilt applies to that surface only (decenter
    and return).  Mirrors rotate the frame for the following surfaces by the NOMINAL
    fold; mirror tilt errors only deviate the rays (the following parts stay where the
    mechanics put them)."""

    def __init__(self, origin, R):
        self.o = np.asarray(origin, float)
        self.R = np.asarray(R, float)
        self.surfaces = []

    def advance(self, gap):
        self.o = self.o + gap * self.R[:, 2]

    def add(self, gap, name, decenter=(0.0, 0.0, 0.0), tilt=(0.0, 0.0, 0.0), **kw):
        self.advance(gap)
        Rs = self.R @ rot_x(tilt[0]) @ rot_y(tilt[1]) @ rot_z(tilt[2])
        o = self.o + self.R @ np.asarray(decenter, float)
        s = Surface(name=name, origin=o, R=Rs, **kw)
        self.surfaces.append(s)
        return s

    def fold(self, gap, name, angle_x, err=(0.0, 0.0), aperture=None):
        """Plane fold mirror rotated by angle_x about local x (fold in the local y-z
        plane).  The new axis is the reflection of the current one.  err = (dtilt_x,
        dtilt_y) mirror angle errors."""
        self.advance(gap)
        Rm = self.R @ rot_x(angle_x)
        Rm_err = Rm @ rot_x(err[0]) @ rot_y(err[1])
        s = Surface(name=name, origin=self.o.copy(), R=Rm_err, kind="reflect", aperture=aperture)
        self.surfaces.append(s)
        # nominal new frame: reflect axis about nominal mirror normal
        nrm = Rm[:, 2]
        z_new = reflect(self.R[:, 2][None], nrm[None])[0]
        x_new = self.R[:, 0]
        y_new = np.cross(z_new, x_new)
        self.R = np.stack([x_new, y_new, z_new], axis=1)
        return s


# ------------------------------------------------------------------ paraxial (ABCD)


def abcd_thick_lens(R1, R2, t, n):
    """System matrix of a thick lens in air for (y, n u) rays.

    Reference: paraxial matrix optics, Hecht, Optics 5th ed., section 6.2.1:
    refraction  [[1, 0], [-(n2-n1)/R, 1]], translation [[1, t/n], [0, 1]].
    Returns (EFL, BFL, FFL)."""
    def refr(n1, n2, R):
        P = 0.0 if not np.isfinite(R) else (n2 - n1) / R
        return np.array([[1, 0], [-P, 1]])
    T = np.array([[1, t / n], [0, 1]])
    M = refr(n, 1.0, R2) @ T @ refr(1.0, n, R1)
    A, B, C, D = M.ravel()
    efl = -1 / C
    bfl = -A / C
    ffl = D / C
    return efl, bfl, -ffl
