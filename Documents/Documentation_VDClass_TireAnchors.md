# VDClass: every tire model held to the same physics anchors (card #2, D197, D198, D199, D201, D203)

*Words: an **anchor** is a number every tire should show, whatever its model (a slope at zero slip, a peak, where the peak is, a sliding force, a trail). There is no truth model in VDClass (nothing is validated, D197), so every tire model is fitted to the same anchors, and the differences that remain between the curves are **modeling error**, not parameter error. That difference is what is taught. The template plot itself is described in `Documents/Documentation_VDClass_TireCurves.md`.*

## Review now
- **(Claude to Sean, 2026-12-17, written unattended in its own session)** New: the anchor function; your five models (D203: linear, saturated linear, Dugoff, Magic Formula simple, brush) fitted and checked by your grid (D201); the grid with each cell's result (section 3.1); the template plots with the anchors as targets (section 4); the check of "brush = LuGre in steady state" (section 5: **it does not hold** beyond "same family, same slope"); and what looks physically wrong (section 6; 6.1 matters most: the lateral anchors nearly contradict each other for the front tire).

## 1. The anchors (D198, numbered as in D201)

`Functions/TireModels/fcn_VD_tireAnchors.m` returns, per tire (one normal force Fz and its axle):

| # | Anchor | Value | Source |
|---|---|---|---|
| 1 | Zero slip gives zero Fx, Fy, Mz | 0 | D198 (Sean) |
| 2 | Cornering coefficient C&alpha;/Fz (slope of Fy at zero slip angle, per Fz) | 10.2 front, 14.2 rear [1/rad] | parameter file; D198 |
| 3 | Load sensitivity: the coefficient falls to 0.8 of its low-load value at the rated load | 8.16 front, 11.36 rear at 6033 N | D197, D198 (Sean) |
| 4 | Longitudinal stiffness coefficient Cx/Fz | 22.9, front and rear | D198 (Claude's proposal, approved); see 6.7 |
| 5 | Sliding force | &mu; Fz, &mu; = 0.75 | D198 |
| 6 | Peak force | 1.15 &times; sliding (lateral and longitudinal) | D197 (Sean) |
| 7 | Slip angle at the lateral peak | 0.11 rad | D198 |
| 8 | Slip ratio at the longitudinal peak | 0.12 | D198 |
| 9 | Near zero slip, Mz = -Fy &times; pneumatic trail | 0.030 m (`TireFrontPneumaticTrail`, `TireRearPneumaticTrail`) | D196 (Sean) |
| 10 | Aligning-moment zero crossing | 0.11 rad | D198 |
| 11 | Steering moment about the kingpin axis = -Fy &times; (pneumatic + mechanical trail) near zero | 0.030 + 0.0165 m (`SteeringMechanicalTrail`) | D198, D201 |
| - | Rated load | 6033 N (load index 91, assumed) | D198; see 6.3 |

**How the load sensitivity is read (anchor 3).** Sean's words (D197): "roughly ratiometric 1:1 for low loads and drops, mostly linearly, to 1:0.8 near tire's rated peak load". Coded as: the coefficient is the file's value up to the axle's **static load per tire**, then a straight line down to 0.8 of it at the rated load (extended beyond). The static load is where the file's value is used today (`fcn_VD_brushModelParameters`, D052). This puts a kink at the static load (6.4). The start of the drop is an option (`LoadSensitivityStart`).

![The cornering coefficient against load, front (solid) and rear (dashed), with the tires measured marked](../Images/TireAnchors_loadSensitivity.png)

## 2. How each model gets its parameters (Sean's grid, D201, with D203)

`Functions/TireModels/fcn_VD_tireFromAnchors.m` (the list of models is its `EDIT HERE` block). **f** = the anchor sets the model's parameters; **c** = a test must find it met; **na** = not applicable.

| Model | Code it runs | f / c / na, anchors 1 to 11 | How the "f" anchors are met |
|---|---|---|---|
| Linear | (inline) | c f f f na na na na f na c | C&alpha;(Fz), Cx; Mz = t C&alpha; &alpha; |
| Saturated linear | `fcn_VD_tireSaturatedLinear` (unchanged) | c f f f na f f f f **na** c | slope, clipped at the **peak** force; where it clips follows (1.15 &mu;/(C&alpha;/Fz) &asymp; 0.085 rad front, D201 (a)), so 7 and 8 are reported, not forced; Mz = trail &times; force, no zero crossing (D203) |
| Dugoff | `fcn_VD_tireDugoff` (new options) | c c f f f f c c f **c** c | friction = peak at zero slip, falling linearly with slip magnitude &radic;(&kappa;&sup2; + tan&sup2;&alpha;) to sliding at 1 (option `FrictionSliding`: the original paper's reduction at one speed, D201 (c)); Mz = trail &times; force (option `PneumaticTrail`), so anchor 10 is a check it misses (D203) |
| Magic Formula simple (`mfSimple`) | `fcn_VD_tireMagicFormula`, stage 2 | c f f f f f f f f f c | D = peak; sin(C&pi;/2) = sliding/peak; BCD = stiffness; E puts the peak at the anchor slip. Moment: C = 2.4 (typical, Lesson 26), B from the zero crossing, BCD = t C&alpha;, E = 0 |
| Brush (LuGre stand-in) | `fcn_VD_st5dofTireForcesBrush`, `fcn_VD_dt7dofAligningMomentsBrush` (the vehicle models' code) | c c c c f c c c c c c | one &mu; = sliding; C&alpha;, Cx as the vehicle models are given them; patch length 6t so its trail a/3 = t |

Not here (D203): Magic Formula "hard" (the published load-dependent sets) and LuGre, both Someday; the relaxation length, which moves to the subsystems work.

## 3. The results

Measured by `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` on each model's curves (slip angles to 1.2 rad, braking slip ratios to -0.99; "meets" = within 5 percent). The pattern at the front tire's static load is a kept test (TEST case 20002 of `script_test_fcn_VD_tireMeasureAnchors.m`), so a change to any model shows there. `Functions/TireModels/script_compare_tireModelsToAnchors.m` prints these tables.

### 3.1 Sean's grid with each cell's result (front tire, 4086 N; anchor 3 at the rated load, 6033 N)

| Model | 1 zero | 2 C&alpha; | 3 load sens. | 4 Cx | 5 sliding | 6 peak | 7 &alpha; at peak | 8 &kappa; at peak | 9 trail | 10 Mz zero | 11 steering trail |
|---|---|---|---|---|---|---|---|---|---|---|---|
| linear | c ok | f ok | f ok | f ok | na | na | na | na | f ok | na | c ok |
| saturatedLinear | c ok | f ok | f ok | f ok | na | f ok | f **misses** | f **misses** | f ok | na | c ok |
| dugoff | c ok | c ok | f ok | f ok | f ok | f **misses** | c **misses** | c **misses** | f ok | c **no zero crossing** | c ok |
| mfSimple | c ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | c ok |
| brush | c ok | c ok | c ok | c ok | f ok | c **misses** | c **misses** | c **misses** | c ok | c **misses** | c ok |

Reading it:
- **Fit cells that miss** (the model's form cannot be forced there): saturated linear 7 and 8 (it clips at 0.085 rad and slip 0.038, D201 (a)); Dugoff 6 (with friction falling from 0.8625, its force only reaches 0.777 Fz, -10%: it bends over too slowly to reach the friction before the friction has fallen, 6.8).
- **Magic Formula simple meets all eleven**, at every load and both axles (TEST case 20001).
- **Brush**: meets its slopes, sliding and trails; misses the peak (one friction: peak = sliding, -13%), where it is (0.217 rad, +98%; slip ratio 0.0895, -25%) and the moment's zero crossing (0.217 rad).
- **Dugoff 10**: a fixed trail never brings the moment back to zero (D203: reported as a miss).

### 3.2 Measured values

Marks: **ok** meets; **miss** misses (measured value, error); **no peak**: still rising at the largest slip; **none**: no zero crossing.

#### Front, static load (Fz = 4086 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 10.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 12.2 (+1532%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | **miss** 0.085 (-23%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| dugoff | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | **miss** 0.777 (-10%) | **miss** 0.383 (+248%) | ok 0.745 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| mfSimple | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| brush | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.217 (+98%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.217 (+98%) | ok 0.0465 (-0%) |

#### Front, rated load (Fz = 6033 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 8.16 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 9.79 (+1206%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | ok 0.106 (-4%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| dugoff | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | **miss** 0.767 (-11%) | **miss** 0.422 (+284%) | ok 0.743 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| mfSimple | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.755 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| brush | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.27 (+145%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.27 (+145%) | ok 0.0465 (-0%) |

#### Rear, static load (Fz = 2682 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 14.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 17 (+2172%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | **miss** 0.061 (-45%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| dugoff | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | **miss** 0.789 (-9%) | **miss** 0.329 (+199%) | ok 0.746 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| mfSimple | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.761 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| brush | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.158 (+43%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.158 (+43%) | ok 0.0465 (-0%) |

The half-load table is printed by the script (the same pattern as the static load: the coefficient is flat below the static load).

## 4. The five models on the template plot, with the anchors as targets

Black **x**: the peaks (lateral at &plusmn;0.11 rad; longitudinal at slip ratio -0.12 braking and +0.12 traction, drawn at -12% and +10.7% on the template's slip axis) and the moment's zero crossings (&plusmn;0.11 rad). Black dotted lines through zero: the anchor slopes (C&alpha;/Fz, Cx/Fz, and t C&alpha;/(Fz Lp) on the moment panel, Lp = 6t = 0.18 m). Gray: peak (solid) and sliding (dashed) friction. The linear tire's straight lines leave the view.

What to notice: all five start on the same slope and end near the same sliding line, yet bend over in very different places, and only the simple Magic Formula passes through every target. Saturated linear jumps to the peak and stays there; Dugoff's peak is low and late. On the moment panel the fixed-trail moments (saturated linear, Dugoff) saturate with the force and never come back, while the brush and Magic Formula moments rise, fall and cross zero (the brush late, at 0.22 rad).

![The five tire models fitted to the anchors, front tire at half its static load, 2043 N](../Images/TireAnchors_frontHalfLoad.png)

![The five tire models fitted to the anchors, front tire at its static load, 4086 N](../Images/TireAnchors_frontStatic.png)

![The five tire models fitted to the anchors, front tire at its rated load, 6033 N: the cornering coefficient is 8.16, so the curves start shallower](../Images/TireAnchors_frontRated.png)

## 5. Is the repo's brush tire "LuGre brush type" in steady state? (D199: to check)

**Plain answer: no, not beyond "same family".** They share their origin (Lund; LuGre is Lund-Grenoble) and their idea (elastic bristles in the contact patch, with a slope at zero slip set by the bristle stiffness), but their steady-state curves differ, and the difference is large where the anchors are.

| | Brush tire in the repo (Svendenius form) | Distributed LuGre, steady state |
|---|---|---|
| Source | Svendenius, *Tire Modeling and Friction Estimation*, PhD thesis, Lund 2007 (eq. 4.10-4.18, as cited in `fcn_VD_st5dofTireForcesBrush`); Svendenius and Wittenmark, ECC 2003 | Canudas de Wit, Tsiotras, Velenis, Basset and Gissinger, "Dynamic friction models for road/tire longitudinal interaction", *Vehicle System Dynamics* 39(3), 2003; Deur, Asgari and Hrovat, *VSD* 42, 2004 (closed-form steady state) |
| Pressure in the patch | parabolic | uniform in the basic form (others possible) |
| Friction law | Coulomb: one value in the repo (the code's comments name a peak value at eq. 4.13 and a sliding value at eq. 4.18, but it is passed one) | Stribeck: g(v) = &mu;<sub>c</sub> + (&mu;<sub>s</sub> - &mu;<sub>c</sub>) e<sup>-(v/v<sub>s</sub>)<sup>a</sup></sup>, a function of the **sliding speed**, plus a viscous term |
| Patch split | a sticking zone and a sliding zone with a sharp boundary | no sharp boundary: every bristle slips a little |
| Force, pure slip | F/(&mu;Fz) = 1 - (1 - &Psi;)&sup3;, &Psi; = C&alpha; tan&alpha;/(3&mu;Fz), and = 1 once &Psi; &ge; 1 (full slide at tan&alpha; = 3&mu;Fz/C&alpha;) | F/Fz = g (1 - (1 - e<sup>-x</sup>)/x), x = &theta;\|s\|/g, &theta; = 2 C/Fz: approaches g only as the slip grows without end |
| Depends on speed? | no | yes, through g(V s) |
| Internal state (dynamics) | none | the bristle deflection z(&zeta;, t) |

With the same slope and the same friction (brush &mu; = 0.75; LuGre &mu;<sub>c</sub> = 0.75, &mu;<sub>s</sub> = 0.8625), computed by the previous version of the code (commit `be0815c`, its TEST case 20006; LuGre is out of scope now, D203):

![The brush tire against steady-state LuGre, front tire, 4086 N: the same slope at zero, but LuGre rises far more slowly](../Images/TireAnchors_brushVsLuGre.png)

- At the brush tire's full slide (0.217 rad), LuGre without the Stribeck term is at 0.834 of &mu;Fz (exactly 1 - (1 - e<sup>-6</sup>)/6).
- With the Stribeck term (v<sub>s</sub> = 3.5 m/s, a = 0.5: **assumed values**, the order of the published ones), the largest force within 1.2 rad is 0.787 Fz at 1 m/s, 0.756 at 5 m/s, 0.742 at 20 m/s, at about 1 rad or more. So in steady state LuGre gives **no peak near 0.11 rad**: its "peak above sliding" is in the friction law at low sliding speed, and by the time the patch slides at road speed the friction has already fallen.
- So the repo's brush tire is a fair stand-in for the **family** (D199 holds that far), but not for LuGre's curve: the brush tire saturates sharply, LuGre slowly. LuGre's dynamics (the reason to use it) are not in the brush tire at all.

## 6. What looks physically wrong, or needs Sean's choice

**6.1 The lateral anchors nearly contradict each other for the front tire.** A straight line with slope C&alpha; reaches the peak force at (peak/Fz)/(C&alpha;/Fz): **0.085 rad** at the static load, **0.106 rad** at the rated load, against a peak anchored at 0.11 rad. So the curve must stay nearly straight right up to its peak. The simple Magic Formula does it only with E = **-7.2** (front, static) and **-14.0** (front, rated), against -2.5 for the rear and -0.04 for the longitudinal force (whose anchors fit together). The saturated linear tire shows the same thing from the other side: at the rated load it clips at 0.106 rad and "meets" anchor 7. For comparison, the brush tire peaks at 3 &times; the straight-line slip, the Magic Formula with E = 0 at 3.2 &times;. *Choice for Sean:* keep 0.11 rad for all tires, or let the slip at the peak follow the stiffness (for example a fixed multiple of peak/C&alpha;), or a value per axle.

**6.2 The "45.8" is the repo's brush setup, not the parameter file.** `fcn_VD_brushModelParameters` sets Cx = C&alpha; &times; (patch width / patch length); with its patch lengths (front 0.087 m, rear 0.060 m) that gives Cx/Fz = **22.9 front and 45.8 rear** (measured). The anchors use 22.9 for both, as D198 says; the brush setup was not changed. The same patch lengths give a brush trail a/3 of 0.0145 m front and 0.010 m rear, half or a third of the 0.030 m anchor.

**6.3 The sidewall says load index 89, not 91.** The file's `TireSidewallMarkings` is "P195/65R15 89S": index 89 is 580 kg = 5690 N; D198 assumed 91 (6033 N). `RatedLoad=5690` gives the sidewall's value.

**6.4 The load-sensitivity curve has a kink at the static load.** As coded, flat up to the static load, then falling. A real tire's curve is smooth; one smooth load form (tried in commit `be0815c`, a 1989-form fit) missed the static-load value by 7% while meeting half load and rated load within 2%.

**6.5 The aligning moment's shape is pinned at only two points** (slope and zero crossing). With C = 2.4 and E = 0 the simple Magic Formula moment peaks at only 0.021 rad and about 15 N m (front, static) and stays slightly negative past the crossing; the brush moment peaks near 0.05 rad. A peak anchor (size or slip) would pin the shape.

**6.6 The parameter file's CG and axle masses disagree.** `DistancesCGFromRearAxle` = 1.63 m puts 60.4% of the weight on the front axle (4086 N per front tire); `MassCurbFrontAxle` = 765.9 kg of 1380 kg puts 55.5% there (3757 N). The anchors, like `fcn_VD_brushModelParameters`, use the CG position.

**6.7 The 22.9 for Cx/Fz matches a race tire.** The 1989 longitudinal set the repo holds (Genta's book, a Ferrari; `script_test_fcn_VD_tireMagicFormulaCoefficients1989`) gives Cx/Fz = 22.9 at every load. If D198's 22.9 came from that example (likely, not checked), anchor 4 is a race tire's value.

**6.8 Dugoff cannot reach the peak anchor with friction falling linearly with slip.** Its force bends over so gradually that the friction has fallen before the force gets there: 0.777 Fz at 0.38 rad (front, static). D201 (c)'s form is kept as asked.

## 7. Files and checks

| File | What | Check |
|---|---|---|
| `Functions/TireModels/fcn_VD_tireAnchors.m` (new) | the anchors per tire | `script_test_fcn_VD_tireAnchors.m`: PASS |
| `Functions/TireModels/fcn_VD_tireFromAnchors.m` (new) | the five models' parameters from the anchors (Sean's grid), and their curves | `script_test_fcn_VD_tireFromAnchors.m`: PASS |
| `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` (new) | measures each anchor (12 checks) on a model's curves | `script_test_fcn_VD_tireMeasureAnchors.m`: PASS; TEST 20002 is the pattern of 3.2 |
| `Functions/TireModels/fcn_VD_tireDugoff.m` (options added) | `FrictionSliding`, `SlidingSlip`, `PneumaticTrail`, third output; default off (D201 (c), D203) | its test: PASS, new case 20006; old cases unchanged |
| `Functions/TireModels/fcn_VD_tireSaturatedLinear.m` | unchanged (D203: no falling trail) | its test: PASS |
| `Functions/TireModels/script_compare_tireModelsToAnchors.m` (new) | the tables of section 3 and the four images it makes | ran hidden, 12 s; images saved only when their pixels change |
| `Functions/TireModels/fcn_VD_tireRelaxation.m` and its test (new, commit `1f8a3ad`) | a relaxation-length lag, built before D203 moved it to the subsystems work; not used by anything | its test PASSes; kept as the subsystems work's starting point (Sean, Q243 A, 11:24 PM) |

The five tests ran hidden in one `matlab -batch` (2026-12-17, about 11:25 PM). Not changed: the vehicle models, the menu demos, the Magic Formula functions, `fcn_VD_plotTireCurves`. Workaround in the comparison script: in the template plot's tiled layout, the degree axes that `fcn_VD_plotTireCurves` adds cannot be placed (MATLAB warns "Unable to set 'Position' ... TiledChartLayout") and the moment panel's lands on the lateral panel; the script removes them and puts the titles back. The fix belongs in `fcn_VD_plotTireCurves` / `fcn_VD_plotAddDegreeAxis` (card #44).

## Plan
1. Sean answers the open questions below (6.1 matters most: it changes every smooth model's shape).
2. Later: the relaxation length in the subsystems work (D203); Magic Formula hard and LuGre, Someday (D203); TMeasy, Fiala (W131).
3. Done (D204, D205): the five models on one interface, `fcn_VD_tireModel` (with `fcn_VD_tireLinear`, `fcn_VD_tireBrush`, the load rule `fcn_VD_tireLoadSensitivity`); the tire parameters in the vehicle file (`TireFront`, `TireRear`, from `fcn_VD_tireDefaultParameters`); the tire demo's library panels (`Documentation_VDClass_DemoExplanation_Tires.md`).

## Tests for the user
- T (number to be given by the main session): look at the three template plots in section 4. Do the curves' differences read as modeling differences (same start, same end, different bend)? Is the moment panel's scale useful?

## Open questions
Q numbers to be given by the main session (this file was written in a side session, which does not hand out IDs).
- Slip angle at the lateral peak: keep 0.11 rad for all tires, or let it follow the stiffness (6.1)?
- Rated load: D198's 6033 N (index 91) or the sidewall's 5690 N (index 89) (6.3)?
- Load sensitivity: flat up to the static load then a straight line (as now), or one smooth line (6.4)?
- An anchor for the aligning moment's peak (6.5)?
- Which of the CG position and the axle masses is right (6.6)?
- Keep Cx/Fz = 22.9, or a passenger-tire value (6.7)?

## Change log
- 2026-12-17 11:03 PM: first version (card #2, D197, D198), written unattended in a side session.
- 2026-12-17 11:16 PM: Sean's model list (D199) and grid (D201); the brush = LuGre claim checked (section 5).
- 2026-12-17 11:21 PM: a relaxation-length layer (D202).
- 2026-12-17 11:27 PM: Sean's final scope (D203): five models only; saturated linear and Dugoff with a fixed trail (saturated linear's falling-trail option taken out again, its file back to the original); Magic Formula hard, LuGre and the extras out of the code (kept in commit `be0815c`); section 5's LuGre figure is that commit's. Nothing in it reviewed yet.
