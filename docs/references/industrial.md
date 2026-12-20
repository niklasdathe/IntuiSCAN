# Industrial reference instruments (specs read on 2026-12-20)

Quoted from the manufacturers' own datasheets/pages; where only a distributor copy of a
manufacturer document was reachable, that is said. **The conditions belong to the
numbers** — none of these figures is an unaveraged single reading.

## Micro-Epsilon optoCONTROL 2700 (ODC2700)

Source: Micro-Epsilon datasheet "optoCONTROL 2700",
https://www.micro-epsilon.com/fileadmin/download/products/dat--optoCONTROL-2700--en.pdf, p. 3.

| | ODC2700-10 | ODC2700-40 |
|---|---|---|
| Measuring range | 10 mm | 40 mm |
| Measuring distance (target to receiver) | 150 (±2.5) mm | 150 (±10) mm; 200 (±10) mm with Option 002 |
| Light source | 508 nm (turquoise LED) | 508 nm |
| Linearity [6][7/8] | ≤ 0.5 µm | ≤ 1 µm |
| Repeatability [6] | ≤ 0.03 µm | ≤ 0.1 µm |
| Resolution [5] | 10 nm (numerical) | 10 nm |
| Measuring rate [3] | 5.0 kHz (values output) | 5.0 kHz |
| Operating temperature | 0…+50 °C | 0…+50 °C |

Conditions: [6] "for diameter measurements with an average of 1024 values over a period
of 5 minutes", "in a temperature-stabilized environment after a warm-up time of
45 minutes", 95 % confidence interval. [7] ODC2700-10 linearity "measured with 2 mm
testing pin at a measurement distance of 150 mm in measuring field 1 (Z = ±0.5 mm)";
field 2 (Z = ±1.5 mm) ≤ 1 µm, field 3 (Z = ±2.5 mm) ≤ 2.5 µm. [8] ODC2700-40: field 1
(Z = ±2.5 mm) ≤ 1 µm, field 2 (Z = ±10 mm) ≤ 3 µm. No temperature coefficient given.

Lesson for TLS-1: the ≤ 0.03 µm is a 1024-sample average (at 5 kHz that is ~0.2 s per
value) in a stabilised room after 45 min; linearity degrades 5× when the part moves
±2.5 mm along the beam — depth of field is the hard part.

## KEYENCE LS-9000

Source: https://www.keyence.com/products/measure/micrometer/ls-9000/specs/ and model page
https://www.keyence.com/products/measure/micrometer/ls-9000/models/ls-9030/.

| Head | Range | Light | Accuracy | Repeatability | Sampling |
|---|---|---|---|---|---|
| LS-9006(M) | 0.04 (0.01 ultra-thin)–6 mm | InGaN green LED | ±0.5 µm | ±0.03 µm | 16 000/s (OD) |
| LS-9030(M) | 0.3 (0.08)–30 mm; Tx–Rx 160 ± 40 mm | InGaN green LED | ±2 µm | ±0.1 µm | 16 000/s |
| LS-9120M | 0.8–120 mm | InGaN green LED | ±8 µm | ±0.3 µm | 16 000/s |
| LS-9006D / 9030D (2-axis) | ø0.04–6 / ø0.3–30 mm | InGaN green LED | ±0.5 / ±2 µm | ±0.03 / ±0.1 µm | 16 000/s |

Conditions (footnotes, paraphrased from the spec page): repeatability = ±2σ, rod at the
centre of the measurement area (ø1 mm for LS-9006, ø10 mm for LS-9030, ø40 mm for
LS-9120M), outer-diameter mode, **average 2048**; accuracy = a **moving** rod (ø1 / ø10 /
ø40 mm) within a 2 × 4 / 10 × 20 / 40 × 120 mm area, outer-diameter mode. Ultra-thin mode
accuracy only on request. No temperature coefficient published; ambient 0…50 °C,
20–85 % RH. LS-9030 position repeatability ±0.2 mm (average 512).

Lesson: accuracy is specified over an area (field × depth), repeatability at the centre
with 2048 averages (~0.13 s at 16 kHz).

## Jenoptik (HOMMEL ETAMIC) Opticline C

Source: "Opticline C technical data en 2020-09", JENOPTIK Industrial Metrology Germany
GmbH — reached only via a distributor copy:
https://www.dcy.co.il/wp-content/uploads/2021/09/opticline-c-technical-data-2020-09-en.pdf
(Jenoptik's own catalogue link returned 404). Product page:
https://jenoptik.com/products/optical-test-measurement-solutions/optical-shaft-metrology/spc-measuring-workstation-wave-measurement
(diameters 50/100/140 mm, lengths 200–900 mm, "cascaded camera system").

- MPE diameter: **(1.0 + D[mm]/200) µm**; MPE length (2.6 + L[mm]/200) µm.
- Repeatability (4s), diameter: **0.3 µm** — footnote: "Typical range over 25 repeat
  measurements on ground part surfaces".
- Resolution 0.1 µm (diameter, length), 0.0006° (rotation).
- Conditions: "Environmental conditions in accordance with VDI/VDE 2617, 18–22 °C,
  class 3 (gradient 1 K/h, 2 K/24h, 0.5 K/m)"; MPE "following EN ISO 10360 / VDI/VDE 2617,
  relating to DAkkS reference standard"; operating temperature +10…+40 °C.
- Model-to-diameter mapping of the max-diameter row (36…140 mm) was not unambiguous in
  the extracted text.

Lesson: an industrial shaft gauge on ground parts in a class-3 room: 1.0 µm + D/200 —
for D = 100 mm, 1.5 µm. TLS-1's 3 µm target on the shop floor is in the same decade, its
0.5 µm unaveraged repeatability target is tighter than Opticline's 0.3 µm (4s range over
25 repeats).

## HAIMER Microset (UNO / VIO tool presetters)

Sources: HAIMER catalogue "Microset DE-EN",
https://haimer.com/shop/catalog/downloads/files/Microset/Microset_DE-EN.pdf (pp. 10–33),
and HAIMER "Microset VIO linear" sheet (v1 2024) hosted by the distributor MSC:
https://cdn.mscdirect.com/global/media/pdf/search/haimer/haimer-microset-vio-linear-v1-2024.pdf.

- Repeatability: UNO smart ± 5 µm; UNO premium / autofocus / automatic drive and VIO
  linear ± 2 µm (catalogue pp. 15–23, table pp. 32–33). **No test conditions stated.**
- Optics (VIO linear sheet, Microvision base system): "Mega-pixel camera with telecentric
  lens and blue light of telecentric lighting", "Resolution about 5.0 µm/pixel, field of
  vision app. 5.2 x 5.2 mm, full screen imaging, 39x magnification", display 0.001 mm.
- Spindle runout 2 µm (premium and up). Ranges: X Ø400 (UNO) / 420–1000 mm (VIO), Z
  400/700 (UNO) and 500–1000 mm (VIO). "Thermally optimised material combination"; no
  temperature range given.
- The catalogue lists incident light as standard; camera, FOV and illumination colour
  are not in the catalogue itself.

Lesson: a commercial presetter uses a telecentric camera with ~5 µm object pixels over a
5 mm field and claims ±2 µm repeatability without stated conditions — TLS-1 has 16 µm
object pixels over 58 mm and must reach sub-pixel edge precision by edge fitting.

## Summary table

| Instrument | Principle | Field | Accuracy (conditions) | Repeatability (conditions) |
|---|---|---|---|---|
| ODC2700-40 | 508 nm LED micrometer (receiver type not read) | 40 mm | ≤ 1 µm linearity (2 mm pin, Z ±2.5 mm; ≤ 3 µm Z ±10 mm) | ≤ 0.1 µm (avg 1024 over 5 min, 45 min warm-up, temp-stabilised, 95 %) |
| LS-9030 | InGaN green LED transmitter/receiver (optics not stated on the spec page) | 30 mm | ±2 µm (moving ø10 rod, 10 × 20 mm area) | ±0.1 µm (±2σ, avg 2048, centre) |
| Opticline C | "cascaded camera system" (principle not stated) | Ø ≤ 140 mm | (1.0 + D/200) µm (VDI/VDE 2617 class 3 room, DAkkS standard) | 0.3 µm (4s, 25 repeats, ground parts) |
| HAIMER Microset VIO | telecentric camera, blue telecentric light | 5.2 × 5.2 mm FOV | — | ± 2 µm (no conditions) |
