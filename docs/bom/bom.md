# TLS-1 bill of materials (sourcing workstream, v0.1, checked 2026-12-20)

**This is the record of TLS-1.** What is built now is in `tls2_bom.csv` (one scanner) and
[v3-cost.md](v3-cost.md) (100 pieces); its electronics are our own boards ([overview](../electronics/design.md)).

Machine-readable list: `bom.csv` (one row per item: supplier, link, part number,
quantity, unit price, net/gross, VAT, MOQ, date checked, availability, confidence).
Totals: `python3 docs/bom/bom_totals.py`. Nothing has been ordered.

Conventions:
- Prices in EUR incl. 19 % German VAT. Net shop prices (Edmund EU, DigiKey, Hoffmann,
  motedis, JLCPCB) are multiplied by 1.19; eBay/AliExpress listings with "import duties
  included" are taken as gross. USD → EUR at 0.912 (eBay's own conversion on 2026-12-20).
- **verified** = price and part read from the supplier's page on 2026-12-20;
  **uncertain** = estimate, page not readable, or availability unclear. AliExpress item
  pages could not be read by the tools at all (robots/empty pages); no AliExpress price
  in this BOM is verified.
- Shipping is counted once per supplier (assumes one order per supplier).
- Since 2026-07-01 every B2C parcel from outside the EU ≤ EUR 150 pays a temporary EU
  customs duty of **EUR 3 per HS code**, and from 2026-11-01 a Union Handling Fee of
  **EUR 2 per line** (not with EuroPacket) — source: JLCPCB EU customs FAQ
  (https://jlcpcb.com/help/article/eu-customs-reform-faq). This erodes the price
  advantage of many small China orders; bundle them.
- The owner has no lathe yet: spindle encoder and Z scale are **proposals**.

## (a) Cheapest useful bench build — chosen parts

| Function | Chosen part | Price incl. VAT | Link | Conf. |
|---|---|---|---|---|
| Line sensor | Toshiba **TCD1304DG(8Z,K)**, DigiKey (the older code (8Z,AW) is discontinued) | 48.56 | [DigiKey](https://www.digikey.de/en/products/detail/toshiba-semiconductor-and-storage/TCD1304DG-8Z-K/16572684) | verified price; **0 in stock, 50 due 29-Dec-2026, lead time 26 wk** |
| Readout | WeAct STM32F401 "black pill" + E. Rossel TCD1304 firmware and breakout (FreeBSD licence) | ~6 + ~2 PCB + ~6 parts | [project](https://hackaday.io/project/9829-linear-ccd-module), [firmware](https://tcd1304.wordpress.com/the-firmware/) | uncertain (prices) |
| LED | Luminus SST-10-G on starboard, 527 nm typ, FWHM 33 nm typ, 1 mm² | 14.49 | [DigiKey](https://www.digikey.at/en/products/detail/new-energy/LST1-01G01-GRN1-00/7926555) | verified |
| LED driver | own linear constant-current sink with strobe input (design.md) | ~8 | — | uncertain |
| Diffuser | Edmund #45-655 50 × 50 mm 220-grit ground glass | 33.92 | [Edmund](https://www.edmundoptics.eu/p/50-x-50mm-220-grit-ground-glass-diffuser/6126/) | verified |
| Source slit, stops, masks | JLCPCB 100 × 100 mm 0.10 mm stencil (`stencil/`) | 3.26 + ship ~17.85 + duty 6 | [JLCPCB](https://jlcpcb.com/resources/small-stencil) | verified price, shipping uncertain |
| Collimator | Edmund #45-369 N-BK7 Ø75 mm EFL 150 mm uncoated | 102.94 | [Edmund family table](https://www.edmundoptics.eu/f/PdfExport/12002) | verified, 20+ in stock |
| Rail | motedis 20 × 40 B-type slot 6, 2 m | 16.66 | [motedis](https://www.motedis.es/en/Profile-20x40-B-Typ-Slot-6) | verified |
| Temperature | 3 × TMP117 breakout (±0.1 °C, 0…85 °C) | 23.85 | [Soldered](https://soldered.com/product/tmp117-temperature-sensor/) | verified |
| Mounts | printed PETG (own printer assumed) | ~10 | — | uncertain |

Sensor and module comparison:

| | TCD1304DG | TCD1703C | Hamamatsu S11639-01 | Sony ILX554B |
|---|---|---|---|---|
| Pixels × pitch | 3648 × 8 µm (×200 µm) | 7500 × 7 µm | 2048 × 14 µm (×200 µm) | 2048 × 14 µm (×56 µm) |
| Active length | 29.18 mm | 52.5 mm | 28.67 mm | 28.67 mm |
| Supply | 3.0–5.5 V | 12 V + 5 V clocks | 5 V | 5 V |
| Max data rate | 1.0 MHz (fM/4, fM ≤ 4 MHz) | 20 MHz clock | 10 MHz | 2 MHz clock |
| Saturation | 600 mV typ (450 min) | 2.0 V typ | 2.0 V typ; 20 µV/e⁻; 0.4 mV rms noise | 1.0 V typ |
| Remarks | cheapest; DIY ecosystem; stock risk | 1.8× field for same pitch; two outputs, 12 V | CMOS, trigger output, low noise; price not checked | discontinued |
| Source | [datasheet](https://www.spectralproducts.com/pdf/ToshibaTCD1304.pdf) | [datasheet](https://static.datasheets.com/doc/22067032-toshiba-tcd1703c-z-c--ds.pdf) | [datasheet](https://www.hamamatsu.com/resources/pdf/ssd/s11639-01_kmpd1163e.pdf) | [datasheet](https://www.physics.muni.cz/~jancely/PPL/Texty/CCD/ILX554.pdf) |

Readout options:

| Option | ADC | Frame rate | Interface / protocol | Sync I/O | Price | Verdict |
|---|---|---|---|---|---|---|
| **E. Rossel firmware on STM32F401 (chosen)** | 12-bit internal, DMA | fM = 2.0 MHz (0.8–4.0), t_int 10 µs…35 min in 0.5 µs steps; ICG ≥ 14776 clocks → ≤ 135 Hz readout; published live view > 10 Hz (USB), ~100 Hz via SPI to a Pi | host sends 12 bytes: `0x45 0x52` ("ER"), SH period (u32), ICG period (u32), continuous flag, averages (≤ 15); returns 7388 bytes = 3694 × u16. Byte order of the u32 fields not published | none documented; FreeBSD licence allows adding strobe/frame-ID | ~14 | open, modifiable, cheapest |
| drmcnelson Teensy 4 design | 12-bit (Teensy) | 8 ms frame-to-frame | ASCII commands over USB serial | trigger/gate input, SYNC and BUSY outputs | Teensy ~25 (unchecked) + PCB | best-documented sync; licence not named on the page |
| Chinese USB module (eBay, Shenzhen) | not stated | not stated; integration 1–100 ms | not stated ("software provided") | not documented | 115.27 + 31.91 shipping | fallback only |

Sources: https://hackaday.io/project/9829-linear-ccd-module ,
https://tcd1304.wordpress.com/ , https://tcd1304.wordpress.com/the-firmware/ ,
https://tcd1304.wordpress.com/licenses/ ,
https://www.github.com/drmcnelson/Linear-CCD-with-LTSpice-KiCAD-Firmware-and-Python-Library ,
https://www.ebay.de/itm/386604193489 .

LED data (Luminus SST-10-G datasheet,
https://www.mouser.com/datasheet/2/245/Luminus_SST-10-G_Datasheet-1650632.pdf):
peak 515/527/540 nm (min/typ/max, p. 4); FWHM 30/33/36 nm (p. 4); radiometric flux
bins 190–350 mW at 350 mA, 25 °C, 20 ms pulse (p. 2); 1.0 mm² emitter (p. 3);
I_F max 1.5 A (p. 4); V_F 2.8/3.4/4.0 V at 350 mA; R_th 5.3 °C/W; 90° or 130° beam.
Radiance (calculated, Lambertian assumption, 130° version): L ≈ Φ/(π·A) =
0.27 W / (π · 1 mm²) ≈ 0.086 W mm⁻² sr⁻¹ = 8.6 × 10⁴ W m⁻² sr⁻¹ (G-bin 270 mW).
The bare emitter SST-10-G-B130-E530 is marked discontinued at DigiKey; the starboard is
active (454 in stock).

Lens availability (Edmund EU family table, net prices, 2026-12-20,
https://www.edmundoptics.eu/f/PdfExport/12002): N-BK7 uncoated plano-convex —
Ø75: EFL 75/100/125/**150**/175/200/250/300/400/500/750 mm, EUR 86.50 (75 mm EFL 89.00),
#45-369 = 150 mm, 20+ in stock; Ø50: 75 (#45-245, "Contact Us")/100/125/150/175/200/250/500,
EUR 49.50–52.50; Ø40: 60/**80** (#33-382, 6 in stock)/100/200/300/400, EUR 47–48.
Other catalogs: Thorlabs LA1002 (Ø75, EFL 150, BFL 141.1, CT 12.7 mm, data from the
3DOptix catalog mirror; price not readable), Newport KPX226 (Ø76.2, EFL 150, CT
13.009 mm, BFL 141.42 mm, USD 141, λ/4 irregularity). Commodity "K9" lenses on
eBay.de at Ø71–75 mm are condenser lenses (EFL 47–73 mm) or magnifiers without a stated
focal length — **no commodity Ø75 f150 K9 lens with a stated EFL was found**; the
cheapest verified one is Edmund's at EUR 102.94.

## (b) Incremental cost of each improvement (incl. VAT)

| Improvement | Part | + EUR | Conf. |
|---|---|---|---|
| Imaging receiver (bi-telecentric 4f) | 2nd Ø75 f150 (L1) + Ø50 f75 L2 (#45-245) | 102.94 + 62.48 = 165.42 | verified (L2 availability uncertain; alt #33-382 Ø40 f80 55.93) |
| Encoder/LED sync | Pico 2 + BerryBase shipping | 10.50 | verified/uncertain |
| Windows | microscope slides (pack of 50) | ~5 | uncertain |
| 50 µm field mask, bought | Edmund #12-181 50 ± 3 µm × 3 mm slit | 332.01 | verified, 1 in stock |
| 50 µm field mask, home-made | razor-blade pair | ~4 | uncertain |
| Cleaner slit edges | JLCPCB electropolish | 5.12 | verified |
| Thinner foil 0.05 mm | special-thickness surcharge | quote needed | uncertain |
| Lower ADC noise | 16-bit ADC front end (own PCB) | ~35 | uncertain |
| Less ghosting | VIS-AR coated singlets | not checked | — |
| Lens temperature control | 2 heater films + MOSFETs | ~8 (eBay) / 181 (2 × RS PRO 798-3769) | uncertain / verified |
| Compact folded head | 2 × Edmund #48-451 first-surface 50 × 75 × 3 mm (45° folds need ≥ 72 / 57 mm, #9) | 108.89 | verified |
| Spindle angle | 600 P/R encoder (E6B2-CWZ6C type) | 25.68 | uncertain (genuineness) |
| Z position | Sino KA300 1 µm TTL glass scale | 99.17 | uncertain (accuracy grade) |

Encoder/scale capability (manufacturer data):
- Omron E6B2-CWZ6C: 5–24 V, NPN open collector, max response 100 kHz, 600 P/R among 21
  resolutions, A/B phase 90° ± 45°, rise/fall ≤ 1 µs, max 6000 r/min
  (https://www.fa.omron.co.jp/data_pdf/cat/e6b2-c_ds_e_6_3_csm491.pdf, p. 2).
  2400 counts/rev in quadrature; 0.15° per count.
- Sino KA series: 20 µm grating pitch, resolution 0.05/1/5 µm, accuracy ±3/±5/±10 µm at
  20 °C (grade to be specified at purchase), TTL A/B/Z and EIA-422 outputs, 60/120 m/min,
  +5 V 80 mA (Sino KA manual,
  https://cheboksary.rustan.ru/sites/default/files/instructions/opisanie-sino-ka_eng.pdf —
  third-party copy of the manual). The eBay listing states only 1 µm, TTL, 5 V,
  60 m/min. **A "1 µm" scale is a 1 µm resolution, not 1 µm accuracy.**

## (c) Reusable equipment (only if not owned)

Stage micrometer 1 mm/100 div (astroshop, USD 24.90 shown, no certificate) · USB
microscope (~30) · flatbed scanner with film unit 4800 dpi (~150 used) · soldering
station, multimeter, calipers (assumed owned). Sum if none owned: ~203 EUR (uncertain).

## (d) Calibration standards

| Standard | Part | EUR incl. VAT | Notes |
|---|---|---|---|
| Gauge pins DIN 2269 tolerance class 1 (±1 µm), Hoffmann | Ø0.50 (16.70 net), Ø1–2.99 (14.30), Ø3–5.99 (17.90), Ø6–9.99 (23.70), Ø10–11.99 (31.80), Ø16–18.99 (64.20), Ø20.01–24.99 (406.00) | ×1.19 | https://hoffmann-group.com/p/483900-2 (and -1, -3, -4, -5, -8, -10) — class 1 = ±0.001 mm on the pages |
| Certificate | DAkkS-accredited 21.66 net/pin; standard 6.07 net/pin (max Ø20) | 25.78 / 7.22 | business customers only, login needed |
| Proposed set | fit: Ø1, 5, 10, 16; unseen test: Ø0.5, 2, 3, 8 | pins 238.95 + 8 × DAkkS 206.20 | E build buys Ø1/5/10 only |
| Width > 20 mm | gauge block steel 50 mm class 2 DIN EN ISO 3650 (23.30 net) + DAkkS (28.20 net), seen edge-on | 61.29 | https://hoffmann-group.com/p/481070-50 ; limit deviations of class 2 **unverified** |
| Stepped reference shaft | turned + ground, measured by a DAkkS lab | ~150 | estimate; tests shoulders, grooves |
| Balls | ISO 3290 grade G10 balls | ~10 | sphere silhouette; grade tolerances **unverified** |
| Private-buyer fallback | eBay UK pins ±0.002 mm, no certificate | 4.78 + 10.55 shipping + ~2.68 fees | https://www.ebay.de/itm/116057339998 |

DIN 2269 tolerance classes 0/2 and ISO 3650 class limits could not be checked against the
standard text: **unverified**. Supply risk: Hoffmann (and multi-CB) sell to businesses;
a private buyer may need a trade account or a local calibration lab.

## (e) Consumables (cast / printed lens option and cleaning)

Clear casting epoxy DD Composite Epox R1/H1, 1.5 kg EUR 21.42 (DE seller, optical data
not stated) · addition-curing silicone 1 kg EUR 35.50 (DE seller, transparency not
stated) · JLC3DP SLA 8001 clear resin (the only clear resin offered; ±0.2 mm under
100 mm; oil-spray finish improves transparency; price per part not published) ·
isopropanol + lens tissue ~12 · PETG ~10.

## Cost summary (from `bom_totals.py`, EUR incl. VAT and shipping)

| Build | Contents | Total | of which uncertain |
|---|---|---|---|
| Initial optical experiment (E) | variant 1 control: LED + diffuser + stencil + collimator + bare TCD1304 + Rossel readout + rail + 3 TMP117 + 3 class-1 pins (uncertified) | **473.50** | 147.67 |
| Functional bench prototype (B = E + …) | + receiver L1/L2, windows, Pico 2 sync MCU, 5 more pins, 8 DAkkS pin certificates, 50 mm gauge block + DAkkS | **1084.69** | 220.14 |
| Integrated lathe prototype (L = B + …) | + 2 fold mirrors, spindle encoder, Z glass scale, heaters, interface parts, cables, enclosure | **1378.43** | 400.20 |
| Equipment (if not owned) | scanner, microscope, stage micrometer | 202.71 | 202.71 |

Of the bench increment (611 EUR), 430 EUR is calibration (pins, block, DAkkS
certificates). With standard (non-accredited) certificates instead of DAkkS the bench
total drops by about 150 EUR to ~935 EUR.

Supply risks: TCD1304DG(8Z,K) out of stock at DigiKey until 29-Dec-2026 (26-week factory lead
time behind it; China eBay units of unknown origin as fallback); Edmund #45-245 Ø50 f75
shows "Contact Us"; bare SST-10-G emitter discontinued at DigiKey; Hoffmann B2B only;
Edmund/JLCPCB/Soldered/BerryBase shipping rates not published on the pages read.
