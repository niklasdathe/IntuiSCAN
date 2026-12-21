#!/usr/bin/env python3
"""Aperture table for the TLS-mini stencil: stop side 2*f*NA (f = 80 mm), source per sigma.
Reuses stencil/make_stencil.py (stop_side); writes nothing. Values from params/tlsmini.yaml 0.1.0.
Reference: closed form of make_stencil.stop_side (paraxial 4f stop, Hecht 5th ed. sec. 5.7)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "stencil"))
import make_stencil as ms
F = 80.0
print(f"f1 = {F} mm; stop side = 2*f*tan(asin NA):")
for na in ms.STOP_NA:
    print(f"  NA {na:.4f}  stop {ms.stop_side(na, F):.3f} mm   (TLS-1 f=150: {ms.stop_side(na, 150.0):.3f})")
na = 0.004
print(f"design NA {na}: stop {ms.stop_side(na, F):.3f} mm (tlsmini.yaml stop_x 0.64)")
for sx, sz in ((1.9, 1.4),):
    print(f"source aperture {sx} x {sz} mm = sigma {sx/(2*na*F):.2f} x {sz/(2*na*F):.2f} (sigma = aperture / (2 NA f_T))")
print("existing source strips S1/S2 hold 1.80/2.00 squares and 1.35 x {1,2,3} slots; 1.9 x 1.4 is NOT in the TLS-1 table:")
print("  add (1.90, 1.40) to SOURCE_LONG when the TLS-mini foil is ordered (make_stencil.py not changed here).")
