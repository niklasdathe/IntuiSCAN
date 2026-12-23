"""Source slit of TLS-2e: how large must it be? (issues #129 and #149)

python -m sim.optics.studies.source_slit

The slit has to light the whole receiver stop from every object point, or the telecentricity
of the *illumination* takes over at the field edges and one side of the field gets dark. The
rays the receiver accepts are followed back through the collimator to the source plane; the
largest distance from the slit centre is the half-size needed (closed form on the axis: the
image of the stop, stop * EFL_collimator / EFL_L1). The rest of the slit is alignment margin.

A slit longer than that along Z brings no light to the sensor. It adds light outside the
receiver aperture (stray light, proportional to the slit area) and blurs shoulders of radius
r by about (sigma_z + 1) NA r (geometric, docs/optics/design.md sec. 5).

Every number is a prediction of the ray-trace model.
"""
from __future__ import annotations

import numpy as np

from .common import plt, savefig, save_json, C
from .. import designs as dz
from .. import transmitter as txm
from ..receiver import load_params
from . import compact as cp
from . import short_path as sp

OLD_SHIFT = -5.567               # source position before issue #129 (Y = -178.07)
CASES = {"2.43 x 2.70 (parameter file before)": (2.43, 2.70, OLD_SHIFT, C["orange"]),
         "2.61 x 2.70 (CAD before)": (2.607, 2.70, OLD_SHIFT, C["red"])}


def lit_fraction(T, rays, nx, ax, az, dx=0.0, dz_=0.0):
    """Smallest lit part of the stop over the field for a slit ax x az that is off centre."""
    q, _, alive = T.source_hit(*rays)
    ok = alive & (np.abs(q[:, 0] - dx) <= ax / 2) & (np.abs(q[:, 1] - dz_) <= az / 2)
    return float(ok.reshape(nx, -1).mean(1).min())


def main():
    p = load_params()
    AX, AZ = p["source"]["aperture_x_mm"]["value"], p["source"]["aperture_z_mm"]["value"]
    c = cp.make_cfg(sp.CANDIDATES[sp.PROPOSED])
    tx = cp.transmitter_metrics(c, "bcx_pair", 100.0, 8.5)
    cases = dict(CASES)
    cases[f"{AX:.2f} x {AZ:.2f} (now)"] = (AX, AZ, tx["source_shift_mm"], C["blue"])
    S = dz.TracedReceiver(None, cfg=c)
    X = np.linspace(*cp.REQUIRED_FIELD, 56)
    rays = cp.stop_rays(S, X, 21)
    t = cp.tx_config(c, "bcx_pair", 100.0, 8.5)
    fc, NA = p["collimator"]["focal_mm"]["value"], p["receiver"]["NA_object"]["value"]
    d = np.linspace(0, 1.2, 49)
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.9))
    out = dict(X_mm=X, decentre_mm=d, transmitter=tx, cases={})
    for name, (ax_, az, sh, col) in cases.items():
        T = txm.Transmitter(t, source_shift=sh)
        hx, hz = cp.slit_need(T, rays, len(X))
        fx = [lit_fraction(T, rays, len(X), ax_, az, dx=v) for v in d]
        fz = [lit_fraction(T, rays, len(X), ax_, az, dz_=v) for v in d]
        sz = az / (2 * NA * fc)
        out["cases"][name] = dict(slit_mm=[ax_, az], half_needed_x_mm=hx, half_needed_z_mm=hz,
                                  margin_x_mm=float(ax_ / 2 - hx.max()), margin_z_mm=float(az / 2 - hz.max()),
                                  lit_vs_dx=fx, lit_vs_dz=fz, sigma_z=sz, area_mm2=ax_ * az,
                                  shoulder_blur_r50_mm=(sz + 1) * NA * 50.0)
        r = out["cases"][name]
        print(name, "margin X %.2f Z %.2f mm" % (r["margin_x_mm"], r["margin_z_mm"]),
              "blur at r 50: %.2f mm, area %.1f mm2" % (r["shoulder_blur_r50_mm"], r["area_mm2"]))
        if "CAD" not in name:            # same source position, same need as the parameter file
            ax[0].plot(X, hx, color=col, label="needed, source at Y %.1f" % T.sys.surfaces[-1].origin[1])
        ax[0].axhline(ax_ / 2, color=col, ls="--", lw=1)
        ax[0].text(23.5, ax_ / 2 + 0.015, name.split(" x")[0] + " mm slit", color=col, fontsize=7, ha="center")
        ax[1].plot(d, 100 * np.array(fx), color=col, label=name)
        ax[2].plot(d, 100 * np.array(fz), color=col, label=name + ": shoulder blur %.2f mm" % r["shoulder_blur_r50_mm"])
    ax[0].set(ylim=(0, 1.75), xlabel="X on the object (mm)", ylabel="half width in the source plane (mm)",
              title="half width needed to light the whole stop")
    ax[0].legend(fontsize=7, loc="lower center")
    for a, q in ((ax[1], "X (radial)"), (ax[2], "Z (along the spindle)")):
        a.axvline(cp.SLIT_DECENTRE_MM, color=C["grey"], ls=":", lw=1)
        a.set(xlabel=f"slit off centre in {q} (mm)", ylabel="stop lit at the worst X (%)", ylim=(0, 145), yticks=range(0, 101, 20),
              title="alignment margin, " + q)
        a.legend(fontsize=7, loc="upper left")
    ax[1].text(cp.SLIT_DECENTRE_MM + 0.01, 60, "0.45 mm\nallowed", fontsize=7, color=C["grey"])
    fig.tight_layout()
    savefig(fig, "source_slit.png")
    save_json(out, "source_slit.json")
    return out


if __name__ == "__main__":
    main()
