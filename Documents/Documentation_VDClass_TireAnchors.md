# VDClass: every tire model held to the same physics anchors (card #2, D197, D198)

*Words: an **anchor** is a number every tire should show, whatever its model (a slope at zero slip, a peak, where the peak is, a sliding force, a trail). There is no truth model in VDClass (nothing is validated, D197), so every tire model is fitted to the same anchors, and the differences that remain between the curves are **modeling error**, not parameter error. That difference is what is taught. The template plot itself is described in `Documents/Documentation_VDClass_TireCurves.md`.*

## Review now
- **(Claude to Sean, 2026-12-17, written unattended in its own session)** New: the anchor function, every tire model fitted to it, the table of which anchors each model meets (section 3), the three template plots with the anchors as targets (section 4), and six things that look physically wrong or need Sean's choice (section 5). Section 5.1 matters most: the lateral anchors nearly contradict each other for the front tire.

## 1. The anchors (D198)

`Functions/TireModels/fcn_VD_tireAnchors.m` returns, per tire (one normal force Fz and its axle):

| # | Anchor | Value | Source |
|---|---|---|---|
| A1 | Zero slip gives zero Fx, Fy, Mz | 0 | D198 (Sean) |
| A2 | Cornering coefficient C&alpha;/Fz (slope of Fy at zero slip angle, per Fz) | 10.2 front, 14.2 rear [1/rad] at low load; straight down to 0.8 of that at the rated load | parameter file; D197, D198 (Sean) |
| A3 | Longitudinal stiffness coefficient Cx/Fz | 22.9, front and rear | D198 (Claude's proposal, approved) |
| A4 | Sliding force | &mu; Fz, &mu; = 0.75 | D198 |
| A5 | Peak force | 1.15 &times; sliding (lateral and longitudinal) | D197 (Sean) |
| A6 | Slip angle at the lateral peak | 0.11 rad | D198 |
| A7 | Slip ratio at the longitudinal peak | 0.12 | D198 |
| A8 | Aligning-moment zero crossing | 0.11 rad | D198 |
| A9 | Near zero slip, Mz = -Fy &times; pneumatic trail | trail 0.030 m (`TireFrontPneumaticTrail`, `TireRearPneumaticTrail`) | D196 (Sean); parameter file |
| A10 | About the steering (kingpin) axis, trail = pneumatic + mechanical | 0.030 + 0.0165 m (`SteeringMechanicalTrail`) | D198; returned as `SteeringTrail`, not checked on the tire models (it belongs to the steering moment) |
| A11 | Rated load | 6033 N (load index 91, assumed) | D198; see section 5.3 |

**How the load sensitivity is read (A2).** Sean's words (D197): "roughly ratiometric 1:1 for low loads and drops, mostly linearly, to 1:0.8 near tire's rated peak load". Coded as: the coefficient is the file's value up to the axle's **static load per tire**, then a straight line down to 0.8 of it at the rated load (extended beyond). The static load is where the file's value is used today (`fcn_VD_brushModelParameters`, D052). This reading puts a kink at the static load; section 5.4 says why a smooth curve may be better. The start of the drop is an option (`LoadSensitivityStart`).

![The cornering coefficient against load: the anchors (black) and the one-coefficient-set Magic Formula 1989 fit (orange)](../Images/TireAnchors_loadSensitivity.png)

## 2. How each model gets its parameters from the anchors

`Functions/TireModels/fcn_VD_tireFromAnchors.m` (one list of models, in its `EDIT HERE` block). Each model is given the anchors it has room for:

| Model | Code it runs | Parameters from the anchors |
|---|---|---|
| linear | (inline) | C&alpha;, Cx; Mz = t C&alpha; &alpha; |
| saturatedLinear | `fcn_VD_tireSaturatedLinear` | C&alpha;, Cx, clipped at the **sliding** force; Mz = -t Fy |
| brush | `fcn_VD_st5dofTireForcesBrush`, `fcn_VD_dt7dofAligningMomentsBrush` (the vehicle models' own code) | C&alpha;, Cx, one &mu; = sliding; patch length 6t, so its trail a/3 = t |
| dugoff | `fcn_VD_tireDugoff` | C&alpha;, Cx, &mu; = sliding; it has no moment |
| mfSine, mfShape, mfCurvature, mfShifts | `fcn_VD_tireMagicFormula`, stages 0 to 3 | D = peak; sin(C&pi;/2) = sliding/peak; BCD = stiffness; E puts the peak at the anchor's slip; shifts 0. Moment: C = 2.4, B from the zero crossing, BCD = t C&alpha;, E = 0 |
| mf1989 | `fcn_VD_tireMagicFormulaCoefficients1989` (lateral) | **one** coefficient set a0..a8 for every load: a3..a5 fitted to C&alpha;(Fz) from 0.1 to 1.2 &times; rated, a6..a8 a quadratic through the E each load needs. Lateral force only |

Not here: MF 5.2 (its coefficient function exists, but fitting it to the anchors is its own piece of work), the 1989 form's Fx and Mz, and LuGre (no LuGre tire in the repo yet).

## 3. The result: which anchors each model meets

Measured by `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` on each model's curves (slip angles to 1.2 rad, braking slip ratios to -0.99; "meets" = within 5 percent). The pattern at the front tire's static load is a kept test: TEST case 20002 of `script_test_fcn_VD_tireMeasureAnchors.m`, so a change in any model shows there. The tables are printed by `Functions/TireModels/script_compare_tireModelsToAnchors.m`.

Marks: **ok** meets; **miss** misses (measured value, error); **no peak**: still rising at the largest slip; **none**: no zero crossing; "-": the model has no such output.

#### Summary (front tire, static load 4086 N)

| Model | Meets | Misses |
|---|---|---|
| linear | zero, both slopes, trail | no peak, no sliding (it never saturates), no moment zero crossing |
| saturatedLinear | zero, both slopes, both sliding forces, trail | peak = sliding (-13%); its "peak" comes early (0.074 rad, -33%; 0.033 slip, -72%); moment never returns to zero |
| brush | zero, both slopes, both sliding forces, trail | peak = sliding (-13%: one &mu;); peak late (0.217 rad, +98%), early in slip ratio (0.0895, -25%); moment zero at 0.217 rad (+98%) |
| dugoff | zero, both slopes, both sliding forces (approached from below) | no peak at all (rises toward &mu;Fz); no moment |
| mfSine (stage 0) | zero, both slopes, both peaks, trail, moment zero | peak slips (0.133 rad, 0.059 slip); never slides: it swings back through zero (falls to -0.81 Fz at 1.2 rad at the rated load) |
| mfShape (stage 1) | all but two | lateral peak late (0.275 rad, +150%); lateral sliding +6% |
| mfCurvature (stage 2) | **all 11** | none (at every load and both axles: TEST case 20001) |
| mfShifts (stage 3) | all 11 | none; the same curve as stage 2, since any shift breaks the zero-slip anchor |
| mf1989 (one set for all loads) | zero, lateral peak, its slip, lateral sliding | cornering coefficient at the static load 9.51 (-7%): one smooth curve cannot follow the kink (section 5.4); within 2% at half load and at the rated load |

#### Front, half static load (Fz = 2043 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 10.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 |
| linear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 12.2 (+1532%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** |
| saturatedLinear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **miss** 0.75 (-13%) | **miss** 0.074 (-33%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.033 (-72%) | ok 0.75 (+0%) | ok 0.03 (+0%) | **none** |
| brush | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.217 (+98%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.217 (+98%) |
| dugoff | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.745 (-1%) | **no peak** | **no peak** | ok 0.738 (-2%) | - | - |
| mfSine | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.133 (+21%) | **miss** 0.861 (+15%) | ok 0.862 (-0%) | **miss** 0.059 (-51%) | **miss** 0.788 (+5%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShape | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.275 (+150%) | **miss** 0.797 (+6%) | ok 0.862 (-0%) | ok 0.122 (+2%) | ok 0.777 (+4%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfCurvature | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShifts | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mf1989 | ok | ok 10.4 (+2%) | - | ok 0.862 (-0%) | ok 0.112 (+1%) | ok 0.758 (+1%) | - | - | - | - | - |

#### Front, static load (Fz = 4086 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 10.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 |
| linear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 12.2 (+1532%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** |
| saturatedLinear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **miss** 0.75 (-13%) | **miss** 0.074 (-33%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.033 (-72%) | ok 0.75 (+0%) | ok 0.03 (+0%) | **none** |
| brush | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.217 (+98%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.217 (+98%) |
| dugoff | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.745 (-1%) | **no peak** | **no peak** | ok 0.738 (-2%) | - | - |
| mfSine | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.133 (+21%) | **miss** 0.861 (+15%) | ok 0.862 (-0%) | **miss** 0.059 (-51%) | **miss** 0.788 (+5%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShape | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.275 (+150%) | **miss** 0.797 (+6%) | ok 0.862 (-0%) | ok 0.122 (+2%) | ok 0.777 (+4%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfCurvature | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShifts | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mf1989 | ok | **miss** 9.51 (-7%) | - | ok 0.862 (-0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | - | - | - | - | - |

#### Front, rated load (Fz = 6033 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 8.16 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 |
| linear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 9.79 (+1206%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** |
| saturatedLinear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | **miss** 0.75 (-13%) | **miss** 0.092 (-16%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.033 (-72%) | ok 0.75 (+0%) | ok 0.03 (+0%) | **none** |
| brush | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.27 (+145%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.27 (+145%) |
| dugoff | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.743 (-1%) | **no peak** | **no peak** | ok 0.738 (-2%) | - | - |
| mfSine | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.166 (+51%) | **miss** -0.808 (-208%) | ok 0.862 (-0%) | **miss** 0.059 (-51%) | **miss** 0.788 (+5%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShape | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.343 (+212%) | **miss** 0.807 (+8%) | ok 0.862 (-0%) | ok 0.122 (+2%) | ok 0.777 (+4%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfCurvature | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.755 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShifts | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.755 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mf1989 | ok | ok 8.19 (+0%) | - | ok 0.862 (-0%) | ok 0.109 (-1%) | ok 0.755 (+1%) | - | - | - | - | - |

#### Rear, static load (Fz = 2682 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 14.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 |
| linear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 17 (+2172%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** |
| saturatedLinear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | **miss** 0.75 (-13%) | **miss** 0.053 (-52%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.033 (-72%) | ok 0.75 (+0%) | ok 0.03 (+0%) | **none** |
| brush | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.158 (+43%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.158 (+43%) |
| dugoff | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.746 (-1%) | **no peak** | **no peak** | ok 0.738 (-2%) | - | - |
| mfSine | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.0955 (-13%) | **miss** 0.679 (-9%) | ok 0.862 (-0%) | **miss** 0.059 (-51%) | **miss** 0.788 (+5%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShape | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | ok 0.862 (-0%) | **miss** 0.197 (+79%) | ok 0.785 (+5%) | ok 0.862 (-0%) | ok 0.122 (+2%) | ok 0.777 (+4%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfCurvature | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.761 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mfShifts | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.761 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) |
| mf1989 | ok | ok 13.8 (-2%) | - | ok 0.862 (-0%) | ok 0.111 (+1%) | ok 0.761 (+1%) | - | - | - | - | - |

## 4. All the models on the template plot, with the anchors as targets

Black **x**: the peaks (lateral at &plusmn;0.11 rad; longitudinal at slip ratio -0.12 braking and +0.12 traction, drawn at -12% and +10.7% on the template's slip axis) and the moment's zero crossings (&plusmn;0.11 rad). Black dotted lines through zero: the anchor slopes (C&alpha;/Fz, Cx/Fz, and t C&alpha;/(Fz Lp) on the moment panel, Lp = 6t = 0.18 m, the patch that gives the brush tire the trail t). Gray: peak (solid) and sliding (dashed) friction. Left off the plots, kept in the tables: mfShifts (the same curve as mfCurvature) and mfSine (it swings through zero again and again as the slip grows and hides the other curves on the longitudinal panel). The moment panel is scaled to the curves that bend over; the linear tires' straight lines leave the view.

What to notice: on the lateral panel the brush (yellow) and Dugoff (purple) curves start on the same slope and end on the same sliding line as the Magic Formula, yet bend over in very different places; the differences are their forms, since their parameters are the same. On the moment panel the brush moment peaks near 0.05 rad and dies at 0.22 rad, the Magic Formula moment peaks very early (section 5.5).

![All tire models fitted to the anchors, front tire at half its static load, 2043 N](../Images/TireAnchors_frontHalfLoad.png)

![All tire models fitted to the anchors, front tire at its static load, 4086 N](../Images/TireAnchors_frontStatic.png)

![All tire models fitted to the anchors, front tire at its rated load, 6033 N: the cornering coefficient is 8.16, so the curves start shallower](../Images/TireAnchors_frontRated.png)

## 5. What looks physically wrong, or needs Sean's choice

**5.1 The lateral anchors nearly contradict each other for the front tire.** A straight line with slope C&alpha; reaches the peak force at slip angle (peak/Fz)/(C&alpha;/Fz). For the front tire that is 0.8625/10.2 = **0.085 rad** at the static load and 0.8625/8.16 = **0.106 rad** at the rated load, against a peak anchored at 0.11 rad. So the curve must stay nearly straight right up to its peak. The Magic Formula can do it only with a strongly negative curvature factor: **E = -7.2** (front, static) and **E = -14.0** (front, rated), against -2.5 for the rear and -0.04 for the longitudinal force (whose anchors fit together naturally: stage 1, with E = 0, already meets them). For comparison, the brush tire peaks at 3 &times; that straight-line slip, and the Magic Formula with E = 0 at about 3.2 &times;. If the peak slip is closer to 2 or 3 times the straight-line slip (front about 0.2 rad, rear about 0.15 rad, rising with load), every smooth model fits with ordinary shapes. *Choice for Sean:* keep 0.11 rad for all tires, or let the slip at the peak follow the stiffness (for example a fixed multiple of peak/C&alpha;), or a value per axle.

**5.2 The "45.8" is the repo's brush setup, not the parameter file.** `fcn_VD_brushModelParameters` sets Cx = C&alpha; &times; (patch width / patch length). With its patch lengths (front 0.087 m, rear 0.060 m) that gives Cx/Fz = **22.9 front and 45.8 rear** (measured, `claudeRun_TA_explore`). The anchors use 22.9 for both, as D198 says; the brush setup was not changed. The same function's patch lengths give a brush trail a/3 of 0.0145 m (front) and 0.010 m (rear), half or a third of the 0.030 m anchor, so the vehicle models' brush moments are smaller than the anchor's.

**5.3 The sidewall says load index 89, not 91.** The Prius file's `TireSidewallMarkings` is "P195/65R15 89S": index 89 is 580 kg = 5690 N; D198 assumed 91 (6033 N). The default follows D198; `RatedLoad=5690` gives the sidewall's value.

**5.4 The load-sensitivity curve has a kink at the static load.** As coded (section 1), the coefficient is flat up to the static load, then falls. A real tire's curve is smooth. The Magic Formula 1989 form, with one smooth curve for all loads, cannot follow the kink and misses the static-load value by 7% (front) while meeting half load and rated load within 2%. A smooth anchor (for example a straight line through the static value and 0.8 at rated, extended down to low loads) would let one coefficient set meet every load, at the cost of a higher coefficient than the file's at light loads.

**5.5 The aligning moment's shape is only pinned at two points.** The anchors give the moment's slope (trail) and its zero crossing, not its peak. With C = 2.4 and E = 0 the Magic Formula moment then peaks at only 0.021 rad and about 15 N m (front, static), and stays slightly negative past the crossing; the brush moment peaks near 0.05 rad and about 30 N m. A peak anchor (its size or its slip angle) would pin the shape.

**5.6 The parameter file's CG and axle masses disagree.** `DistancesCGFromRearAxle` = 1.63 m puts 60.4% of the weight on the front axle (4086 N per front tire); `MassCurbFrontAxle` = 765.9 kg of 1380 kg puts 55.5% there (3757 N per front tire). The anchors, like `fcn_VD_brushModelParameters`, use the CG position. Not changed (not this card's file).

## 6. Files and checks

| File | What | Check |
|---|---|---|
| `Functions/TireModels/fcn_VD_tireAnchors.m` | the anchors per tire | `script_test_fcn_VD_tireAnchors.m`: PASS (hidden `matlab -batch`, 2026-12-17) |
| `Functions/TireModels/fcn_VD_tireFromAnchors.m` | each model's parameters from the anchors, and its curves | `script_test_fcn_VD_tireFromAnchors.m`: PASS (same run) |
| `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` | measures each anchor on a model's curves | `script_test_fcn_VD_tireMeasureAnchors.m`: PASS (same run); its TEST case 20002 is the table of section 3 |
| `Functions/TireModels/script_compare_tireModelsToAnchors.m` | the tables of section 3 and the four images | ran hidden, 14 s; images saved only when their pixels change |

Not changed: the vehicle models, the menu demos, the existing tire functions, `fcn_VD_plotTireCurves`. Workaround in the comparison script: in the template plot's tiled layout, the degree axes that `fcn_VD_plotTireCurves` adds on top cannot be placed (MATLAB warns "Unable to set 'Position' ... TiledChartLayout"), and the moment panel's degree axis lands on the lateral panel, over its title. The script removes those axes and puts the titles back; the fix belongs in `fcn_VD_plotTireCurves` / `fcn_VD_plotAddDegreeAxis` (card #44).

## Plan
1. Sean answers the open questions below (5.1 matters most: it changes every smooth model's shape).
2. Then: MF 5.2 fitted to the anchors; the 1989 form's Fx and Mz; a moment peak anchor if Sean wants one (5.5).
3. Card #11 (the tire demo) can use `fcn_VD_tireFromAnchors` and the target drawing of `script_compare_tireModelsToAnchors.m`.

## Tests for the user
- T (number to be given by the main session): look at the three template plots in section 4. Do the curves' differences read as modeling differences (same start, same end, different bend)? Is the moment panel's scale useful?

## Open questions
Q numbers to be given by the main session (this file was written in a side session, which does not hand out IDs).
- Slip angle at the lateral peak: keep 0.11 rad for all tires, or let it follow the stiffness (5.1)?
- Rated load: D198's 6033 N (index 91) or the sidewall's 5690 N (index 89) (5.3)?
- Load sensitivity: flat up to the static load then a straight line (as now), or one smooth line (5.4)?
- An anchor for the aligning moment's peak (5.5)?
- Which of the CG position and the axle masses is right (5.6)?

## Change log
- 2026-12-17 11:03 PM: first version (card #2, D197, D198), written unattended in a side session; nothing in it reviewed yet.
