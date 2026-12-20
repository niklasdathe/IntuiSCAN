# Optics workstream — status (2026-12-20)

## Done
- Ray tracer, materials, designs, receiver API (`build_system`, `map`, `pupil_phase`,
  `perturb_thermal`), transmitter; 17 outside-referenced tests pass.
- Receiver options compared (design.md sec. 3); bi-telecentric chosen. L2 = 2 x D50 f150 pair.
- Layout v0.2: object at L1 front focus (L1 at Y=149.1), L2 shift -6 mm, axis X=23.5.
- NA trade (0.003 kept), transmitter (source 3.2 x 2.7 mm at Y=-219.5), thermal
  (K9 +2.6 ppm/K; PMMA -328, epoxy -268 -> rejected), cast-L1 ripple study.
- Tolerance MC + simulated calibration, 200 builds x 3 sets; builds_seed0000-0019.json.
- params/tls1.yaml 0.2.0; docs/optics/design.md written; README updated; run_all.py.

## Next (open items, see design.md sec. 11-12)
- trace the L2 pair gap as a magnification trim (field coverage with +-5 % EFL lenses);
- set DESIGN.field_h to the traced half field and regenerate NOMINAL_CACHE automatically;
- wave-optics check of L1 ripple 0.18-2 mm band (pupil_phase) in the e2e simulation;
- window waviness, ghosts/stray light, folds, shoulder blur from Z illumination angles.
