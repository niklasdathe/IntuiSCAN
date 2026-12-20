# Proposed changes to `params/tls1.yaml` (from sourcing, 2026-12-20)

Not applied: the sourcing workstream does not edit `params/tls1.yaml`. Each line gives
the proposed value, the new tag and the source.

| Key | Now | Proposed | Tag | Source / reason |
|---|---|---|---|---|
| source.wavelength_nm | 525 [515, 535] | **527** [515, 540] | sourced | Luminus SST-10-G datasheet p. 4: peak min/typ/max 515/527/540 nm |
| source.spectral_fwhm_nm | 30 [25, 40] | **33** [30, 36] | sourced | same, p. 4 |
| source.emitter_size_mm | 1.0 | 1.0 (1 mm² emitter) | sourced | same, p. 3 ("1.0 mm2" package code) |
| source.radiant_flux_mW (new) | — | 270 [190, 350] at 350 mA | sourced | same, p. 2 (flux bins E–H, 25 °C, 20 ms pulse) |
| source.aperture_tol_um | 10 | 10 (keep) | assumed | JLCPCB states "±0.003 mm" cutting tolerance without definition; kerf/taper/position unpublished; measure delivered foil |
| collimator.type | K9 D75 f150 or Fresnel | **Edmund #45-369 N-BK7 Ø75 EFL 150 ±1 % uncoated** | sourced | Edmund EU family table; 20+ in stock; EUR 86.50 net |
| collimator/L1 clear_aperture_mm | 72 | 72 (Edmund 75 mm family CA = 73.5 mm) | sourced | #71-836 page (same family) |
| receiver.L1 thickness / BFL (new) | — | CT ≈ 12.7–13.0 mm, BFL ≈ 141.1–141.4 mm | sourced (other vendors) | Thorlabs LA1002 (3DOptix mirror), Newport KPX226; Edmund #45-369 CT not read — confirm on its page |
| receiver.L2_focal_mm | 75 | **75** (Edmund #45-245 Ø50, "Contact Us") — or **80** (Edmund #33-382 Ø40, 6 in stock) | sourced | Edmund EU family table. With 80: m = −0.533, field = 54.7 mm, object pixel 15.0 µm |
| receiver.L2_clear_aperture_mm | 36 | 36 OK for Ø50 (CA not read) / check for Ø40 | assumed | |
| receiver.field_mask_slot_um | 50 | **90** (stencil) — 50 only with razor-blade pair or Edmund #12-181 (50 ± 3 µm × 3 mm) | sourced | JLCPCB minimum aperture "> 0.08 mm". 90 µm → object Z slice 180 µm at m = 0.5 |
| sensor.saturation_mV | 600 | 600 typ, 450 min (VAD = VDD = 3.0 V) | sourced | TCD1304DG datasheet, note 4 |
| sensor.dark_signal_mV (new) | — | 2 typ, 5 max (t_INT = 10 ms, 25 °C) | sourced | datasheet |
| sensor.prnu_pct | 3 [1, 10] | keep 3 [1, 10]; datasheet max 10 % (typ not given) | assumed | datasheet note 2 |
| sensor.register_imbalance_pct (new) | — | ≤ 3 | sourced | datasheet note 3 (odd/even pixels) |
| sensor.dynamic_range (new) | — | 300 typ (= V_SAT / V_MDK) | sourced | datasheet note 6 |
| sensor.master_clock_MHz | 2.0 [0.8, 4.0] | keep; 4.0 max needs VDD ≥ 4.0 V (2.4 MHz max below 4 V) | sourced | datasheet |
| sensor.frame_rate_hz | 125 | keep 125; hard limit 135.3 Hz at fM = 2 MHz (ICG ≥ 14776 clocks) | calculated | Rossel firmware page + 3694 × 4 / fM |
| sensor.adc_bits | 12 | 12 (Rossel STM32 firmware) | sourced | tcd1304.wordpress.com |
| machine.spindle_encoder_counts_per_rev | 2400 | 2400 (600 P/R × 4), max 100 kHz → ≤ 10 000 r/min electrically, 6000 r/min mechanically | sourced (proposal part) | Omron E6B2-C datasheet p. 2 |
| machine.z_scale_resolution_um | 1.0 | 1.0; add z_scale_accuracy_um = 5 [3, 10] at 20 °C | sourced (proposal part) | Sino KA manual (grades ±3/±5/±10 µm) |
