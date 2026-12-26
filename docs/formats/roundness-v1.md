# roundness-v1.json: roundness without the spindle's error

Written by `intuiscan roundness` (issue #213). The scanner measures a part in the lathe's own spindle, so a single
reading holds the form of the part **and** the error motion of the spindle. When the same section is read again with the part
turned in the chuck, the part's form turns with it and the spindle's error stays. That tells them apart: at the spindle angle θ a reading is `P(θ − α) + S(θ)`, α is how far the part was turned.

```
intuiscan roundness turned0/ turned20/ turned320/ --turned 0,20,320 --calib calib.json --out roundness.json
```

1. Mark the part and the chuck. Carriage still at the section, one full turn or more, e.g. 250 frames. Record.
2. Open the chuck, turn the part by 20° **against** the direction in which the spindle turns, clamp, record at the same Z.
3. The same at 320° (40° the other way from the first position). Then run the command. If the direction was mixed up, the three
   readings do not fit together and it warns. The chuck may clamp off centre each time, that is taken out.

**Which angles?** Not every set can see everything:

| Part turned to | Cannot separate (undulations per turn) |
|---|---|
| 0°, 180° | 2, 4, 6, … : **every even one, the oval included** |
| 0°, 120°, 240° (one jaw on) | 3, 6, 9, … : what a three-jaw chuck causes |
| 0°, 90° | 4, 8, 12 |
| **0°, 20°, 320°** | none from 2 to 15; the best three on a 5° grid |

![part, spindle and what one reading shows](../figures/sim/roundness_tls2.png)

*Simulated scans, not a measurement.*

| Key | Meaning |
|---|---|
| `format` | `"intuiscan-roundness-v1"` |
| `calibration`, `method`, `source` | as in [profile-v1](edges-v1.md) |
| `z_mm`, `r_mean` | place of the section and its mean radius (mm). The radius is measured from the calibrated axis |
| `turned_deg` | the angles given |
| `part_um` | roundness deviation of the part: peak to valley about the least-squares circle (ISO 12181-1, clause **unverified**), up to 15 undulations |
| `spindle_um` | the same of the error motion that the spindle repeats every turn, in the direction the scanner looks |
| `reading_um` | the same of each reading by itself: part and spindle together |
| `u_part_um` | standard uncertainty (k = 1) of one point of the part's curve, from the noise of the frames or from `misfit_um`, whichever is larger |
| `misfit_um` | what three or more readings disagree by, per undulation; absent with two |
| `not_separated` | undulations these angles cannot tell apart. They are left out of both curves |
| `part`, `spindle` | the curves: `mean_mm` (0), `cos_mm`, `sin_mm` for k = 1, 2, … over the part's own angle and the spindle angle. k = 1 is zero: it is the eccentricity of the clamping |
| `warnings` | what limits the result |

**Limits.** It needs a spindle that repeats: same speed, warm, same load. A part bent by the jaws shows up as spindle error,
because the jaws stay with the spindle. The angle has to be right within a few degrees: an error of δ (rad) moves k undulations of
amplitude A by k·δ·A.
