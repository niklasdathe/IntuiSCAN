# Optical stencil: supplier limits, design, and how to check what was cut

Status: design ready to order (not ordered). Generator: `stencil/make_stencil.py`
(one table of sizes → Gerber RS-274X + preview). Test: `stencil/test_make_stencil.py`.
All prices and limits were checked on 2026-12-20 unless a date is given.

![stencil preview](../figures/stencil/stencil-preview.png)

Read back with an independent Gerber parser (gerbonara 1.6.3, Apache-2.0):

![gerbonara read-back](../figures/stencil/stencil-gerbonara-readback.png)

## 1. Supplier limits (verified from the suppliers' own pages)

| Item | JLCPCB | Beta LAYOUT (DE) | multi-circuit-boards (DE) | PCBWay |
|---|---|---|---|---|
| Foil thicknesses | standard 0.10/0.12/0.15/0.18/0.20 mm; special (extra cost) 0.03, 0.04, 0.05, 0.06, 0.08, 0.25, 0.3, 0.4, 0.5 mm [J1] | pool 75–200 µm, non-pool 50–300 µm [B1] | 100–120 µm in base price; 80/150/200/250 µm optional [M1] | 0.1–0.2 mm [P1] |
| Minimum aperture | "> 0.08 mm" [J1] | not stated; laser beam width "about 25–30 µm" [B2] | not stated | not stated [P1] |
| Size tolerance | cutting tolerance "±0.003 mm" [J1] | "accuracy of +/- 2 µm" (kind not stated) [B2] | axial ±2 µm, repeat ±3 µm [M1] | not stated |
| Positional tolerance | not stated | see above | see above | not stated |
| Laser kerf / wall taper | not stated | not stated | not stated | not stated |
| Material | 304 HTA stainless [J1] | stainless [B3] | stainless | stainless |
| Frameless | yes; custom size up to 650 × 580 mm; ~8 mm clamping area in one direction [J1][J2] | yes | for quick-clamp frames | yes [P1] |
| Price | USD 3 for a custom size ≤ 100 × 100 mm [J3]; electropolish USD 4.72 [J4]; special-thickness surcharge exists, amount not readable [J4] | calculator only [B1] | 100 × 120 mm EUR 9.90 net; ships in DE from EUR 6.95; **companies only** [M1] | quote tool only |
| Shipping to DE | computed at checkout only [J5]; plus EU B2C duty EUR 3 per HS code since 2026-07-01 and Union Handling Fee EUR 2 per line from 2026-11-01 (not for EuroPacket) [J6] | not stated | EUR 6.95 | — |

Sources:
[J1] https://jlcpcb.com/capabilities/pcb-stencil-manufacturing ·
[J2] https://jlcpcb.com/help/article/instructions-for-stencil-order ·
[J3] https://jlcpcb.com/resources/small-stencil ·
[J4] https://jlcpcb.com/help/article/extra-charge-for-stencil ·
[J5] https://jlcpcb.com/help/article/how-much-does-shipping-cost ·
[J6] https://jlcpcb.com/help/article/eu-customs-reform-faq ·
[B1] https://eu.beta-layout.com/stencil/ · [B2] https://eu.beta-layout.com/stencil/techniques/production/ ·
[B3] https://us.beta-layout.com/stencil/techniques/presettings/ ·
[M1] https://www.multi-circuit-boards.eu/en/products/smd-stencils.html ·
[P1] https://www.pcbway.com/pcb_prototype/SMT_stencil_and_Laser_Stencil.html

What this means:

- **"±3 µm" is a marketing figure without a definition** (width? position? which
  thickness?). Kerf, taper and positional accuracy are published by nobody. Keep
  `source.aperture_tol_um` = 10 µm (assumed) until the delivered foil is measured
  (section 4).
- **Minimum aperture 80 µm** kills the 30 and 50 µm field-mask slots of the baseline. The
  stencil carries 80 (at the limit), 90, 100 and 120 µm slots. 50 µm needs another part:
  two razor blades set with a gap and measured (cheap; edge straightness of a good
  double-edge blade is the unknown), or a precision air slit (Edmund #12-181, 50 ± 3 µm ×
  3 mm, EUR 279 net, but only 3 mm long = 375 of 3648 pixels). See
  `params-proposals.md`.
- Industry rule for paste release (IPC-7525 aspect ratio W/T ≥ 1.5, **not verified
  against the standard text**) does not apply to optics, but it says the laser shops are
  used to W ≥ 1.5 T: an 80 µm slot in 0.10 mm foil (W/T = 0.8) is beyond normal practice.
  Order the 0.10 mm foil (no surcharge) first; ask for a 0.05 mm quote if the 80/90 µm
  slots come out ragged.
- Thickness also matters optically: a slit of width w in foil of thickness t has walls
  that cut off rays steeper than w/t. For the source (w ≥ 0.5 mm, t = 0.1 mm → ±79°) and
  stops this is irrelevant; for the 80 µm field mask (±39°) it is irrelevant at the
  sensor's f-number too (image-side NA = NA_obj/|m| ≤ 0.012 at m = 0.5) — closed-form geometry.
- Beta LAYOUT and multi-circuit-boards are German alternatives; multi-CB sells to
  companies only. Beta LAYOUT gave no price without the calculator.

## 2. Design (one table in `make_stencil.py`)

100 × 100 mm foil (JLCPCB "customized size", small-stencil price), six strips of
88 × 14 mm held by perforations (0.30 mm cuts, 1.0 mm bridges). Snap a strip out with
flat pliers. Every strip has two Ø2.00 mm alignment holes 82.000 mm apart on the
aperture centre line (M2 screw or Ø2 dowel). Each aperture has a laser-cut 7-segment
ID (strip digit + position digit, 0.20 mm strokes) 4.2 mm below it.

| Strip | Contents (x = across strip, y = along strip height) |
|---|---|
| S1 source, square | 0.50, 0.75, 1.00, 1.20, 1.35, 1.60, 1.80, 2.00 mm squares |
| S2 source, long | 1.35 × 1.0/2.0/3.0/4.5/6.0 mm; 0.50 × 6; 1.00 × 6; 2.00 × 6 mm |
| S3 receiver stops | square side 2·f1·tan(asin NA), f1 = 150 mm: NA 0.0015/0.002/0.0025/0.003/0.0035/0.004/0.005/0.006 → 0.45/0.60/0.75/0.90/1.05/1.20/1.50/1.80 mm |
| S4 field masks | 80 µm × 30 mm, 90 µm × 30 mm (runs along the strip = pixel row; 30 mm > 29.18 mm active row) |
| S5 field masks | 100 µm × 30 mm, 120 µm × 30 mm |
| S6 test | line pairs (5 bars, bar = gap) 80/100/150/200/300 µm × 3 mm; known slots 0.25/0.50/1.00 × 3 mm |

Exact positions: `stencil/out/apertures.csv`. Files to upload:
`stencil/out/intuiscan-tls1-stencil-gerber.zip` (paste top `.GTP` + outline `.GKO`).

Ordering settings (JLCPCB, not placed): Stencil → frameless; customized size Yes,
100 × 100 mm; thickness 0.10 mm; polishing: grinding (free) — electropolish only if the
slit edges show burrs; fiducials none; quantity 1. Expect an engineering question about
"irregular" apertures (label segments) — answer: cut all paste-layer features as drawn.

Regenerate after changing a size: `python3 stencil/make_stencil.py` (needs matplotlib for
the preview); test: `python -m pytest stencil/test_make_stencil.py` (gerbonara optional).

## 3. Owner's existing SolidCraft test strips (inspected)

Parsed from the text STEP blobs (top-face loops; script kept outside the repo):

| File | Foil | Outline | Apertures (x width × y length, mm) at x = |
|---|---|---|---|
| `Intui_Stencil_Test_Strip_10mm` (OCC 7.9 STEP) | 0.10 mm (z −0.05…+0.05) | 90 × 15 mm, V-notches | 0.09 × 0.25 @5, 0.09 × 0.5 @15, 0.09 × 1 @25, 0.09 × 2 @35, 0.09 × 5 @45, 0.09 × 10 @55, 0.15 × 1 @65, 0.15 × 5 @75, 0.25 × 1 @85 |
| `Intui_Test_Strip` | 0.08 mm | 360 × 15 mm, 1 mm-deep V-notch above each slot | same 9 slots at x = 20, 60, …, 340 |

Reuse: **yes as a cut-quality and narrow-slit test** (90 µm is just above JLCPCB's
80 µm minimum, the same family as our field masks; the 0.25–10 mm lengths show how the
laser handles slit ends), and the 90 µm × 10 mm slot can serve as a short (1250-pixel)
field mask for a first sensor test. **No as source or stop**: the TLS-1 needs
0.45–2.0 mm apertures, which these strips lack. The new design keeps the owner's
strip height idea (14 mm here vs 15 mm; change `STRIP_H` to 15.0 if the aperture
holder needs it — the holder STEP shows a 10 × 10 mm window).

## 4. Measuring what was actually cut (cheap first)

Measure before use; write the results into `tests/reference/stencil/` with a SOURCE.md.

1. **Flatbed scanner in transmission** (film unit, backlight through the foil), 4800 dpi
   = 5.29 µm sampling, raw/linear mode (gamma 1.0, no sharpening). Width of a slit by the
   **area method**: w = ∫T(x)dx / T_open, which does not depend on the scanner's blur
   (closed form: integral of a convolution = product of integrals). Scale: from the
   82.000 mm hole pitch on the same scan (also gives the supplier's scale error if the
   scanner is first checked against the stage micrometer). Expect ±2–3 µm on widths
   ≥ 0.25 mm (prediction, scanner-dependent).
2. **USB microscope + stage micrometer** (0.01 mm divisions; graduation accuracy of the
   cheap slide is not certified — compare against a DIN 2269 pin seen in the same
   image). Focus on the top and then the bottom surface of the foil: the difference of
   the two widths is the laser taper; the optically effective width is the narrower one.
3. **The scanner itself**: once the bi-telecentric receiver works, place S6 in the
   object plane; slots of known nominal width and the line pairs give the system
   edge-spread function and check the width read-out against method 1.
4. Line pairs show the smallest web the laser leaves intact (80 µm bars with 80 µm
   webs are deliberately aggressive).
