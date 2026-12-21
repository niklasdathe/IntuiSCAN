# Certified artifacts v1 (`intuiscan-artifacts-v1`)

Input of `intuiscan calibrate`: the reference artifacts (gauge pins, knife edges) and
which capture shows which artifact. Read by `calib::ArtifactSet::parse`; unknown keys are
ignored, and a wrong `format` is an error. Artifact ids and certificates are copied into
calib-v1 (`artifacts`), so a calibration keeps a record of what it was traced to.

```json
{
  "format": "intuiscan-artifacts-v1",
  "artifacts": [
    {"id": "p4.5", "kind": "pin", "diameter_mm": 4.5012, "u_diameter_um": 0.5,
     "center_x_mm": 0.0, "certificate": "DIN 2269 class 1, cert. 2026-117"},
    {"id": "blade1", "kind": "edge", "x_mm": 41.25, "u_x_um": 1.0, "side": 1,
     "certificate": "measured on CMM"}
  ],
  "captures": {"cal_p4.5": "p4.5"},
  "orientation": 1
}
```

| Key | Type | Default | Meaning |
|---|---|---|---|
| `format` | string | required | `"intuiscan-artifacts-v1"` |
| `artifacts[].id` | string | required | unique id, referenced by `captures` or by a capture's `meta.json` `artifact_id` |
| `artifacts[].kind` | string | `"pin"` | `"pin"` (cylinder on the spindle) or `"edge"` (straight edge at a known X) |
| `artifacts[].diameter_mm` | number | 0 | pin: certified diameter D (mm) |
| `artifacts[].u_diameter_um` | number | 0 | pin: standard uncertainty (k = 1) of D, µm |
| `artifacts[].center_x_mm` | number | 0 | pin: radial position X₀ of the pin axis, 0 = on the spindle axis |
| `artifacts[].x_mm` | number | 0 | edge: known X of the edge (mm) |
| `artifacts[].u_x_um` | number | 0 | edge: standard uncertainty of `x_mm`, µm |
| `artifacts[].side` | integer | 1 | edge: +1 top type (bright side at larger X), −1 bottom type |
| `artifacts[].certificate` | string | `""` | free text: certificate or traceability record |
| `captures` | object | `{}` | capture directory name (last path component) → artifact id; captures not listed use `meta.json` `artifact_id` |
| `orientation` | integer or absent | from data | sign of dX/du (+1: X grows with sensor u) |

Observation equations: a pin's top edge is at `X₀ + D/2`, its bottom edge at `X₀ − D/2`
(both from the θ-mean over full revolutions, so the pin's own run-out cancels); an edge
artifact is at `x_mm`. Standard uncertainties are combined per GUM (JCGM 100:2008) with
the edge noise; see `crates/intuiscan-core/src/calib.rs`.

Gauge pin tolerances: DIN 2269 / ISO 286 class values are **unverified** here (the
standard texts were not checked); use the certificate value of each pin.
