# VDClass: every tire model held to the same physics anchors (card #2, D197, D198, D199, D201, D203, D209, D217)

*Words: an **anchor** is a number every tire should show, whatever its model (a slope at zero slip, a peak, where the peak is, a sliding force, a trail). There is no truth model in VDClass (nothing is validated, D197), so every tire model is fitted to the same anchors. Even then, there are variations between the models that illustrate their differences (Sean's words, D249); that is what is taught. The template plot itself is described in `Documents/Documentation_VDClass_TireCurves.md`.*

## Review now
- **(Claude to user, 2026-12-21)** Three tires changed, and sections 2, 3, 4 and 6 are rerun or rewritten for them: Dugoff takes the sliding friction alone (D245, 6.8); the brush tire has a static friction, so it now meets the peak force (D247, 6.9); the Magic Formula falls toward sliding when braking and turning combine (D248, 6.10). The other models' rows are unchanged.
- **(Claude to Sean, 2026-12-19, written unattended, D217)** Everything here is rerun with the anchors of D209 (cornering coefficients 8 front and 11 rear per rad, peak at 0.16 rad, rated load 5690 N) and the four choices Sean left to Claude (Q262 B): the longitudinal stiffness follows the vehicle's own patch rule per axle (6.2, 6.7), the load rule's corner is rounded (6.4), and the aligning moment's peak is a new anchor 12 (6.5). Every open question of section 6 is now settled; T008 (below) is the look Sean asked for.

- **(Claude to user, 2026-12-22)** The brush tire's friction now falls with sliding speed (6.9), and the Magic Formula with both slips follows a published method (6.10). The brush rows, the three plots of section 4, and 6.9 and 6.10 are redone. The brush now meets the peak in braking only.

## 1. The anchors (D198, numbered as in D201, changed by D209 and D217)

`Functions/TireModels/fcn_VD_tireAnchors.m` returns, per tire (one normal force Fz and its axle):

| # | Anchor | Value | Source |
|---|---|---|---|
| 1 | Zero slip gives zero Fx, Fy, Mz | 0 | D198 (Sean) |
| 2 | Cornering coefficient C&alpha;/Fz (slope of Fy at zero slip angle, per Fz) | 8 front, 11 rear [1/rad] | parameter file; D209, D210 |
| 3 | Load sensitivity: the coefficient falls to 0.8 of its low-load value at the rated load | 6.4 front, 8.8 rear at 5690 N | D197, D198 (Sean); smooth corner D217 |
| 4 | Longitudinal stiffness coefficient Cx/Fz | **17.96 front, 35.48 rear** (C&alpha;/Fz &times; patch width/length) | D051, D054 (Sean's patch rule, the vehicle models' own); D217; see 6.2 |
| 5 | Sliding force | &mu; Fz, &mu; = 0.75 | D198 |
| 6 | Peak force | 1.15 &times; sliding (lateral and longitudinal) | D197 (Sean) |
| 7 | Slip angle at the lateral peak | 0.16 rad | D209 |
| 8 | Slip ratio at the longitudinal peak | 0.12 | D198 |
| 9 | Near zero slip, Mz = -Fy &times; pneumatic trail | 0.030 m (`TireFrontPneumaticTrail`, `TireRearPneumaticTrail`) | D196 (Sean) |
| 10 | Aligning-moment zero crossing | **0.298 rad** | D255 (Sean, Q326): where the brush tire, front, static load, slid over its whole patch (0.304 since D256); not from tire data. Was 0.16 (D209) |
| 11 | Steering moment about the kingpin axis = -Fy &times; (pneumatic + mechanical trail) near zero | 0.030 + 0.0165 m (`SteeringMechanicalTrail`) | D198, D201 |
| **12** | **Slip angle at the aligning-moment peak** | **0.25 &times; anchor 10 = 0.0745 rad** | **D217: brush theory (6.5)** |
| - | Rated load | 5690 N (load index 89, from the sidewall "P195/65R15 89S") | D209 |

**How the load sensitivity is read (anchor 3).** Sean's words (D197): "roughly ratiometric 1:1 for low loads and drops, mostly linearly, to 1:0.8 near tire's rated peak load". Coded in `fcn_VD_tireLoadSensitivity` as: the coefficient is the file's value up to the axle's **static load per tire**, then a straight line down to 0.8 of it at the rated load (extended beyond). Since D217 the corner at the static load is **rounded** (a "softplus" 5% of the drop's span wide): the curve is smooth, lies at most 0.69% below the straight-line rule (at the corner itself), and is on it at zero load and at the rated load. `Form="piecewise"` gives the old sharp corner. The start of the drop is an option (`LoadSensitivityStart`).

![The cornering coefficient against load, front (solid) and rear (dashed), with the tires measured marked: flat at low load, rounding into a straight fall to 0.8 at 5690 N](../Images/TireAnchors_loadSensitivity.png)

## 2. How each model gets its parameters (Sean's grid, D201, with D203)

`Functions/TireModels/fcn_VD_tireFromAnchors.m` (the list of models is its `EDIT HERE` block). **f** = the anchor sets the model's parameters; **c** = a test must find it met; **na** = not applicable. Anchor 12 (D217) follows anchor 10's codes.

| Model | Code it runs | f / c / na, anchors 1 to 12 | How the "f" anchors are met |
|---|---|---|---|
| Linear | (inline) | c f f f na na na na f na c na | C&alpha;(Fz), Cx; Mz = t C&alpha; &alpha; |
| Saturated linear | `fcn_VD_tireSaturatedLinear` (unchanged) | c f f f na f f f f **na** c na | slope, clipped at the **peak** force; where it clips follows (1.15 &mu;/(C&alpha;/Fz) &asymp; 0.109 rad front, D201 (a)), so 7 and 8 are reported, not forced; Mz = trail &times; force, no zero crossing (D203) |
| Dugoff | `fcn_VD_tireDugoff` | c c f f f **c** c c f **c** c c | the textbook form (D245): one friction, the sliding one, so the force rises toward &mu; Fz and never passes it; anchors 6, 7 and 8 are checks it misses. Mz = trail &times; force (option `PneumaticTrail`), so anchors 10 and 12 are checks it misses too (D203). The function can still let friction fall with slip (option `FrictionSliding`), which D201 (c) used before |
| Magic Formula simple (`mfSimple`) | `fcn_VD_tireMagicFormula`, stage 2 | c f f f f f f f f f c f | D = peak; sin(C&pi;/2) = sliding/peak; BCD = stiffness; E puts the peak at the anchor slip. Moment (D217): B and C put the moment's peak at anchor 12 and its zero crossing at anchor 10 (C = 2.55, close to the typical 2.4 of Lesson 26), BCD = t C&alpha;, E = 0 |
| Brush (LuGre stand-in) | `fcn_VD_st5dofTireForcesBrush`, `fcn_VD_dt7dofAligningMomentsBrush` (the vehicle models' code), through `fcn_VD_tireBrush` | c c c c f **f** c c c c c c | &mu; falls from a static value to the sliding one as the tire slides faster, set so the **braking** curve peaks at anchor 6 (Svendenius 2003, eq. 4.14; 6.9); C&alpha;, Cx as the anchors give them; patch length 6t so its trail a/3 = t |

Not here (D203): Magic Formula "hard" (the published load-dependent sets) and LuGre, both Someday; the relaxation length, which moves to the subsystems work.

## 3. The results

Measured by `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` on each model's curves (slip angles to 1.2 rad, braking slip ratios to -0.99; "meets" = within 5 percent). The pattern at the front tire's static load is a kept test (TEST case 20002 of `script_test_fcn_VD_tireMeasureAnchors.m`), so a change to any model shows there. `Functions/TireModels/script_compare_tireModelsToAnchors.m` prints these tables (run hidden 2026-12-22, 8:01 AM).

### 3.1 Sean's grid with each cell's result (front tire, 4086 N; anchor 3 at the rated load, 5690 N)

| Model | 1 zero | 2 C&alpha; | 3 load sens. | 4 Cx | 5 sliding | 6 peak | 7 &alpha; at peak | 8 &kappa; at peak | 9 trail | 10 Mz zero | 11 steering trail | 12 Mz peak |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| linear | c ok | f ok | f ok | f ok | na | na | na | na | f ok | na | c ok | na |
| saturatedLinear | c ok | f ok | f ok | f ok | na | f ok | f **misses** | f **misses** | f ok | na | c ok | na |
| dugoff | c ok | c ok | f ok | f ok | f ok | c **no peak** | c **no peak** | c **no peak** | f ok | c **no zero crossing** | c ok | c **no peak** |
| mfSimple | c ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | c ok | f ok |
| brush | c ok | c ok | c ok | c ok | f ok | f ok | c **misses** | c ok | c ok | c ok | c ok | c **misses** |

Reading it:
- **Fit cells that miss** (the model's form cannot be forced there): saturated linear 7 and 8 (it clips at 0.109 rad and slip 0.049, D201 (a)).
- **Magic Formula simple meets all twelve**, at every load and both axles (TEST case 20001).
- **Brush**: meets its slopes, the sliding force, the braking peak (its size, and at the front its slip) and the trails. Its cornering peak is 3% low at static load (0.836 against 0.8625) and 4% low at the rated load. It misses where the cornering peak is (0.263 rad, +64%), the rear's braking slip at its peak (0.066 against 0.12) and, by a little, the moment's peak (0.081 rad, +9%). Its moment's zero crossing (0.304 rad at the front tire's static load) is within 2% of anchor 10, which was taken from it; at other loads and at the rear its full slide comes elsewhere (0.365 rad at the front's rated load, 0.228 at the rear). See 6.9.
- **Dugoff**: no peak at all, in force or in moment, since it only rises toward sliding (6.8); a fixed trail never brings its moment back to zero (D203: reported as misses).

### 3.2 Measured values

Marks: **ok** meets; **miss** misses (measured value, error); **no peak**: still rising at the largest slip; **none**: no zero crossing. The front static row of C&alpha;/Fz reads 7.945, not 8: the smooth corner of the load rule (anchor 3) is 0.69% below the straight line there, and every model follows it.

#### Front, half static load (Fz = 2043 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] | alpha at Mz peak [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 8 | 17.96 | 0.8625 | 0.16 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.298 | 0.04646 | 0.0745 |
| linear | ok | ok 8 (+0%) | ok 18 (+0%) | **no peak** | **no peak** | **miss** 9.6 (+1180%) | **no peak** | **no peak** | **miss** 17.8 (+2271%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| saturatedLinear | ok | ok 8 (+0%) | ok 18 (+0%) | ok 0.862 (+0%) | **miss** 0.108 (-32%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.0485 (-60%) | **miss** 0.862 (+15%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **miss** 0.108 (+45%) |
| dugoff | ok | ok 8 (+0%) | ok 18 (-0%) | **no peak** | **no peak** | ok 0.743 (-1%) | **no peak** | **no peak** | ok 0.734 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| mfSimple | ok | ok 8 (+0%) | ok 18 (-0%) | ok 0.862 (+0%) | ok 0.16 (+0%) | ok 0.763 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.771 (+3%) | ok 0.03 (-0%) | ok 0.298 (+0%) | ok 0.0465 (-0%) | ok 0.0745 (+0%) |
| brush | ok | ok 8 (-0%) | ok 18 (-0%) | ok 0.837 (-3%) | **miss** 0.262 (+63%) | ok 0.75 (+0%) | ok 0.862 (-0%) | ok 0.119 (-1%) | ok 0.752 (+0%) | ok 0.03 (-0%) | ok 0.302 (+2%) | ok 0.0465 (-0%) | **miss** 0.0805 (+8%) |

#### Front, static load (Fz = 4086 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] | alpha at Mz peak [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 7.945 | 17.96 | 0.8625 | 0.16 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.298 | 0.04646 | 0.0745 |
| linear | ok | ok 7.94 (+0%) | ok 18 (+0%) | **no peak** | **no peak** | **miss** 9.53 (+1171%) | **no peak** | **no peak** | **miss** 17.8 (+2271%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| saturatedLinear | ok | ok 7.94 (+0%) | ok 18 (+0%) | ok 0.862 (+0%) | **miss** 0.109 (-32%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.0485 (-60%) | **miss** 0.862 (+15%) | ok 0.03 (-0%) | **none** | ok 0.0465 (+0%) | **miss** 0.109 (+46%) |
| dugoff | ok | ok 7.94 (+0%) | ok 18 (-0%) | **no peak** | **no peak** | ok 0.743 (-1%) | **no peak** | **no peak** | ok 0.734 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| mfSimple | ok | ok 7.94 (+0%) | ok 18 (-0%) | ok 0.862 (+0%) | ok 0.16 (+0%) | ok 0.763 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.771 (+3%) | ok 0.03 (-0%) | ok 0.298 (+0%) | ok 0.0465 (-0%) | ok 0.0745 (+0%) |
| brush | ok | ok 7.94 (-0%) | ok 18 (-0%) | ok 0.836 (-3%) | **miss** 0.263 (+64%) | ok 0.75 (+0%) | ok 0.862 (-0%) | ok 0.119 (-1%) | ok 0.752 (+0%) | ok 0.03 (-0%) | ok 0.304 (+2%) | ok 0.0465 (-0%) | **miss** 0.081 (+9%) |

#### Front, rated load (Fz = 5690 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] | alpha at Mz peak [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 6.4 | 17.96 | 0.8625 | 0.16 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.298 | 0.04646 | 0.0745 |
| linear | ok | ok 6.4 (+0%) | ok 18 (+0%) | **no peak** | **no peak** | **miss** 7.68 (+924%) | **no peak** | **no peak** | **miss** 17.8 (+2271%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| saturatedLinear | ok | ok 6.4 (+0%) | ok 18 (+0%) | ok 0.863 (+0%) | **miss** 0.135 (-16%) | **miss** 0.863 (+15%) | ok 0.863 (+0%) | **miss** 0.0485 (-60%) | **miss** 0.863 (+15%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **miss** 0.135 (+81%) |
| dugoff | ok | ok 6.4 (+0%) | ok 18 (-0%) | **no peak** | **no peak** | ok 0.741 (-1%) | **no peak** | **no peak** | ok 0.734 (-2%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| mfSimple | ok | ok 6.4 (+0%) | ok 18 (-0%) | ok 0.863 (+0%) | ok 0.16 (+0%) | ok 0.76 (+1%) | ok 0.863 (+0%) | ok 0.12 (+0%) | ok 0.771 (+3%) | ok 0.03 (-0%) | ok 0.298 (+0%) | ok 0.0465 (-0%) | ok 0.0745 (+0%) |
| brush | ok | ok 6.4 (-0%) | ok 18 (-0%) | ok 0.825 (-4%) | **miss** 0.311 (+95%) | ok 0.75 (+0%) | ok 0.862 (-0%) | ok 0.119 (-1%) | ok 0.752 (+0%) | ok 0.03 (-0%) | **miss** 0.365 (+23%) | ok 0.0465 (-0%) | **miss** 0.1 (+34%) |

#### Rear, static load (Fz = 2682 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] | alpha at Mz peak [rad] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 10.92 | 35.48 | 0.8625 | 0.16 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.298 | 0.04646 | 0.0745 |
| linear | ok | ok 10.9 (+0%) | ok 35.5 (+0%) | **no peak** | **no peak** | **miss** 13.1 (+1648%) | **no peak** | **no peak** | **miss** 35.1 (+4583%) | ok 0.03 (-0%) | **none** | ok 0.0465 (-0%) | **no peak** |
| saturatedLinear | ok | ok 10.9 (+0%) | ok 35.5 (+0%) | ok 0.862 (+0%) | **miss** 0.079 (-51%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.0245 (-80%) | **miss** 0.862 (+15%) | ok 0.03 (-0%) | **none** | ok 0.0465 (-0%) | **miss** 0.079 (+6%) |
| dugoff | ok | ok 10.9 (+0%) | ok 35.5 (-0%) | **no peak** | **no peak** | ok 0.745 (-1%) | **no peak** | **no peak** | ok 0.742 (-1%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) | **no peak** |
| mfSimple | ok | ok 10.9 (-0%) | ok 35.5 (-0%) | ok 0.862 (+0%) | ok 0.16 (+0%) | ok 0.769 (+3%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.784 (+5%) | ok 0.03 (-0%) | ok 0.298 (+0%) | ok 0.0465 (-0%) | ok 0.0745 (+0%) |
| brush | ok | ok 10.9 (-0%) | ok 35.5 (-0%) | ok 0.845 (-2%) | **miss** 0.203 (+27%) | ok 0.75 (+0%) | ok 0.862 (-0%) | **miss** 0.0655 (-45%) | ok 0.752 (+0%) | ok 0.03 (-0%) | **miss** 0.228 (-24%) | ok 0.0465 (-0%) | **miss** 0.059 (-21%) |

## 4. The five models on the template plot, with the anchors as targets

Black **x**: the peaks (lateral at &plusmn;0.16 rad; longitudinal at slip ratio -0.12 braking and +0.12 traction, drawn at -12% and +10.7% on the template's slip axis) and the moment's zero crossings (&plusmn;0.298 rad). Thin grey vertical lines on the moment panel: where the moment should peak (&plusmn;0.0745 rad, anchor 12). Thick black lines through zero: the anchor slopes (C&alpha;/Fz, Cx/Fz, and t C&alpha;/(Fz Lp) on the moment panel, Lp = 6t = 0.18 m). Gray: peak (light) and sliding (dark) friction. The linear tire's straight lines leave the view.

What to notice: all five start on the same slope, yet bend over in very different places, and only the simple Magic Formula passes through every target. Saturated linear jumps to the peak and stays there; Dugoff rises toward the sliding line from below and has no peak; the brush tire reaches the peak force, but later than the target. On the moment panel the fixed-trail moments (saturated linear, Dugoff) level off with the force and never come back, while the brush and Magic Formula moments rise, fall and cross zero: the Magic Formula's at the targets, peaking on the thin grey lines; the brush tire's close to them (peak 0.08 rad), and then exactly zero, since the whole patch slides.

![The five tire models fitted to the anchors, front tire at half its static load, 2043 N](../Images/TireAnchors_frontHalfLoad.png)

![The five tire models fitted to the anchors, front tire at its static load, 4086 N](../Images/TireAnchors_frontStatic.png)

![The five tire models fitted to the anchors, front tire at its rated load, 5690 N: the cornering coefficient is 6.4, so the curves start shallower](../Images/TireAnchors_frontRated.png)

## 5. Is the repo's brush tire "LuGre brush type" in steady state? (D199: to check)

**Plain answer: no, not beyond "same family".** They share their origin (Lund; LuGre is Lund-Grenoble) and their idea (elastic bristles in the contact patch, with a slope at zero slip set by the bristle stiffness), but their steady-state curves differ, and the difference is large where the anchors are.

| | Brush tire in the repo (Svendenius form) | Distributed LuGre, steady state |
|---|---|---|
| Source | J. Svendenius, *Tire Models for Use in Braking Applications*, licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of Technology, November 2003 (its equations and pages are named in `fcn_VD_tireBrush`); Svendenius and Wittenmark, ECC 2003 | Canudas de Wit, Tsiotras, Velenis, Basset and Gissinger, "Dynamic friction models for road/tire longitudinal interaction", *Vehicle System Dynamics* 39(3), 2003; Deur, Asgari and Hrovat, *VSD* 42, 2004 (closed-form steady state) |
| Pressure in the patch | parabolic | uniform in the basic form (others possible) |
| Friction law | falls exponentially with the sliding speed over the forward speed, the same for gripping and sliding bristles (the tire library, since 2026-12-22); one constant value in the vehicle models | Stribeck: g(v) = &mu;<sub>c</sub> + (&mu;<sub>s</sub> - &mu;<sub>c</sub>) e<sup>-(v/v<sub>s</sub>)<sup>a</sup></sup>, a function of the **sliding speed**, plus a viscous term |
| Patch split | a sticking zone and a sliding zone with a sharp boundary | no sharp boundary: every bristle slips a little |
| Force, pure slip (one friction) | F/(&mu;Fz) = 1 - (1 - &Psi;)&sup3;, &Psi; = C&alpha; tan&alpha;/(3&mu;Fz), and = 1 once &Psi; &ge; 1 (full slide at tan&alpha; = 3&mu;Fz/C&alpha;) | F/Fz = g (1 - (1 - e<sup>-x</sup>)/x), x = &theta;\|s\|/g, &theta; = 2 C/Fz: approaches g only as the slip grows without end |
| Depends on speed? | no | yes, through g(V s) |
| Internal state (dynamics) | none | the bristle deflection z(&zeta;, t) |

With the same slope and the same friction, and the brush tire's one friction of before D247 (brush &mu; = 0.75; LuGre &mu;<sub>c</sub> = 0.75, &mu;<sub>s</sub> = 0.8625), computed by an earlier version of the code (commit `be0815c`, its TEST case 20006, **with the anchors before D209**: 10.2 per rad, peak at 0.11 rad; LuGre is out of scope now, D203, so this figure was not redrawn):

![The brush tire against steady-state LuGre, front tire, 4086 N, with the anchors before D209: the same slope at zero, but LuGre rises far more slowly](../Images/TireAnchors_brushVsLuGre.png)

- At the brush tire's full slide (then 0.217 rad), LuGre without the Stribeck term is at 0.834 of &mu;Fz (exactly 1 - (1 - e<sup>-6</sup>)/6, the same at any slope).
- With the Stribeck term (v<sub>s</sub> = 3.5 m/s, a = 0.5: **assumed values**, the order of the published ones), the largest force within 1.2 rad is 0.787 Fz at 1 m/s, 0.756 at 5 m/s, 0.742 at 20 m/s, at about 1 rad or more. So in steady state LuGre gives **no peak near the anchor's slip**: its "peak above sliding" is in the friction law at low sliding speed, and by the time the patch slides at road speed the friction has already fallen.
- So the repo's brush tire is a fair stand-in for the **family** (D199 holds that far), but not for LuGre's curve: the brush tire saturates sharply, LuGre slowly. LuGre's dynamics (the reason to use it) are not in the brush tire at all.

## 6. What looked physically wrong, and how each is settled

**6.1 The lateral anchors nearly contradicted each other for the front tire: settled by D209.** A tire curve lies below its starting slope, so it reaches the peak force only past peak/C&alpha;. With 8 per rad that straight-line crossing is 0.8625/7.945 = 0.109 rad (front, static), and the peak anchor moved to 0.16 rad, 1.47 times it. The simple Magic Formula now needs E = **-4.9** (front, static; printed by `script_test_fcn_VD_tireFromAnchors`), milder than the -7.2 of the old anchors.

**6.2 The longitudinal stiffness: settled by D217, the vehicle's own rule.** `fcn_VD_brushModelParameters` sets Cx = C&alpha; &times; (patch width / patch length), Sean's rule (D051, D054). The anchor now follows that same rule per axle, from that same function (one home), so the tire library and the vehicle models agree: **17.96 front, 35.48 rear** (patch 195 mm wide; 87 mm long front, 60 mm rear, from `fcn_VD_tireGeometryFromSidewall` at each axle's static load). A vehicle without a tire size still gets D198's 22.9. *Physics note, not changed (the rule is Sean's, D054):* the rear's 35.5 is high for a passenger tire, because the lightly loaded rear patch is short; Claude did not check it against a published passenger-tire value.

**6.3 The rated load: settled by D209**, the sidewall's load index 89, 5690 N.

**6.4 The kink in the load-sensitivity curve: settled by D217, a rounded corner.** Sean's words (D197) ask for "mostly linearly"; a real tire's curve has no corner. `fcn_VD_tireLoadSensitivity` now replaces max(Fz - F<sub>start</sub>, 0) with a softplus of width w = 5% of (F<sub>rated</sub> - F<sub>start</sub>): the same straight line away from the corner, at most 0.69% (0.2 &times; 0.05 &times; ln 2) below it at the corner. The 1989-form fit tried before (commit `be0815c`) missed the static-load value by 7%; this misses it by 0.69%. Its test (TEST case 20004) checks the smoothness, the gap and the end points.

**6.5 The aligning moment's peak: settled by D217, a new anchor 12.** The repo's brush moment (`fcn_VD_dt7dofAligningMomentsBrush`, Hsu and Gerdes' form) is Mz = &mu; Fz a z(1 - z)&sup3; in the sliding fraction z, which goes from 0 at zero slip to 1 at full slide, where the moment reaches zero. Its derivative (1 - z)&sup2;(1 - 4z) is zero at **z = 1/4**: the moment peaks at a quarter of its zero crossing (in tan &alpha;, close to the angle here). Anchor 12 = 0.25 &times; anchor 10 = 0.0745 rad. The simple Magic Formula then gets its moment's C from the two points (C = 2.55 instead of a fixed 2.4). The derivation is for one friction. The library's brush tire now has friction that falls with sliding (6.9); its moment peaks at 0.081/0.304 = 0.27 of its zero crossing, close to the quarter rule.

**The zero crossing itself (anchor 10) moved from 0.16 to 0.298 rad (Sean, 2026-12-22, Q326, D255).** Sean saw that two models with nearly the same lateral force had very different moments. The moment is the lateral force times a lever arm, the pneumatic trail. Both models start at 30 mm, but the Magic Formula's moment was tied to return to zero at the force peak, 0.16 rad, an assumption of Claude's, so its trail vanished early: 5 mm at 0.08 rad where the brush has 17. In the brush tire the trail vanishes when the whole patch slides, after the force peak. With the new anchor the trails at 0.08 rad are 14.6 and 16.7 mm, and the rms gap between the two moments falls from 40% to 14% of the brush's peak moment (slip angles to 0.4 rad). What is left comes mostly from the Magic Formula's larger lateral force there. This makes the two models agree with each other; neither is checked against measured moments.

**6.6 The parameter file's CG and axle masses disagreed: settled by D212 (B005).** The CG (1.63 m from the rear axle, 60.4% front) is right; the file's axle masses are now 833.1 / 546.9 kg to match, and a test keeps them so (`script_test_fcn_VD_processParameters`, TEST case 20002).

**6.7 "22.9 matches a race tire": wrong guess, withdrawn.** 22.9 is 10.2 &times; 195/87 = 22.86: the old front cornering coefficient times the front patch's width/length, that is the brush rule of 6.2 at D198's time, not the Ferrari example. It matched that example by chance. Settled with 6.2.

**6.8 Dugoff has no peak: settled by D245, the textbook form.** With friction falling from the peak (D201 (c)), its force stopped at 0.766 Fz and crossed the sliding line. It now takes the sliding friction alone (Sean, Q311 A): the force rises toward &mu; Fz and never passes it, 0.743 Fz at 1.2 rad (front, static). The peak anchors are misses by its form.

**6.9 The brush tire's friction: falls with sliding speed (2026-12-22, Q321 A; replaces D247's constant static friction).** Checked against J. Svendenius, *Tire Models for Use in Braking Applications*, licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of Technology, November 2003 (`LargeData/References`; [Lund University's copy](https://lup.lub.lu.se/search/files/4386030/8840416.pdf)). Page numbers are the printed ones.
- **The force equations were right.** They match (3.18), (3.20), (3.23), (3.24) and (3.36), pp. 29-35, and a direct sum over the bristles, to about 1 part in a million of the load, for every pair of slips tried.
- **The abrupt drop was the friction.** A static friction in the gripping part and a lower one in the sliding part (eq. 4.11, p. 73) makes the force fall steeply just after the peak; the thesis says so (pp. 75, 76). Braking at 0.07 rad, the force fell from 0.852 Fz at 10% slip to 0.750 by 18%.
- **Now:** the thesis's eq. 4.14 (p. 74), in its case of one friction for all bristles (p. 72): &mu;(v<sub>s</sub>) = &mu;<sub>k</sub> + (&mu;<sub>s</sub> - &mu;<sub>k</sub>) e<sup>-(v<sub>s</sub>/v<sub>st</sub>)<sup>&epsilon;</sup></sup>. The anchors set two of its four parameters: &mu;<sub>k</sub> is the sliding friction, and &mu;<sub>s</sub> is solved so the braking curve peaks at 1.15 &times; sliding (1.16 &mu;<sub>k</sub> for the front tire). The same braking case now gives 0.853, 0.832 and 0.752 Fz at 10%, 30% and 99% slip, and falls by at most 0.002 Fz per percent of slip.
- **Estimated (E):** &epsilon; = 2 and v<sub>st</sub> = V/2 (Sean, Q324, D256), so 98% of the fall is done at a locked wheel. Chosen from the pairs in the table below, not from tire data; first tried were 1 and V/ln 20. The thesis fits its truck tire with &epsilon; = 0.5 and v<sub>st</sub> = 30 m/s; with those, at 20 m/s, 44% of the extra friction would be left at a locked wheel, where these anchors ask for the sliding force.
- **Not met:** the cornering peak, 0.836 Fz at 0.263 rad instead of 0.8625 at 0.16. The tire is softer sideways, so it peaks at a larger slip, where the friction has already fallen further. One friction law cannot meet both peaks with these slopes.
- **The aligning moment** now uses both slips, (3.39) to (3.41), p. 37. Eq. (3.40) is printed with a minus sign, but the integral on the line above it gives a plus; the bristle sum confirms the plus.
- **What the two estimates change** (front tire, &mu;<sub>s</sub> solved again each time, so the braking peak stays 0.8625). A slower fall raises the cornering peak toward the anchor but leaves too much force at a locked wheel. The angle of the cornering peak stayed between 0.23 and 0.30 rad in every case tried; the stiffness sets it, not the friction.

| &epsilon; | v<sub>st</sub> / V | cornering peak (anchor 0.8625 at 0.16 rad) | locked wheel at 0.07 rad (anchor 0.75) |
|---|---|---|---|
| 1 | 0.334 | 0.820 at 0.255 | 0.758 |
| 1 | 0.1 | 0.776 at 0.235 | 0.750 |
| 1 | 1.0 | 0.844 at 0.277 | 0.797 |
| **2** | **0.5 (used)** | 0.836 at 0.263 | 0.752 |
| 0.5 | 1.5 (the thesis's values, at 20 m/s) | 0.846 at 0.282 | 0.816 |

- **The vehicle models:** st5dof and dt7dof use one constant friction, as before. Their aligning moment used the slip angle alone, off by up to 0.046 &times; Fz &times; patch length when braking or driving; it now takes the wheel slip too, in MATLAB and Simulink (W141, D254). It matches the bristle sum to 1E-6 of Fz &times; patch length. The moment is an output only, so the vehicle's motion does not change.
- **Friction from the aligning moment** (`fcn_VD_st5dofEstimateFrictionCoefficient`, `fcn_VD_dt7dofEstimateFrictionCoefficient`, and the Simulink friction-estimation blocks) takes the wheel slip since 2026-12-22 (W142, Q325 A): `fcn_VD_tireBrushFrictionFromMoment`, one function for MATLAB and Simulink. The MATLAB estimators need the slip as their fifth input; without it they still assume none, as in the paper, and with a true friction of 0.9 read 0.92 at 2&deg; and 1% braking slip and 1.09 at 2&deg; and 2%. Adding the slip to the paper's equations was not enough: its closed formula always takes the same one of the cubic's three solutions, which is often the wrong one when braking (it gave -0.58 for 0.90 on the Prius at 1&deg; and 2%). The function takes the solution in which the sliding share of the patch lies between 0 and 1. **Limits:** no answer straight ahead; only an upper bound when the whole patch slides; and for a tire stiffer sideways than lengthwise (Cx below Ca), a moment of the opposite sign to the usual fits two frictions, up to 0.5 apart (a flag says so; the smaller is given). In the dt7dof and st5dof models, braking at 1 to 1.6% slip: median estimate 0.90 on every tire (before: 0.67 to 0.87). The slip it is given is the true one; a real car must estimate it (W140).

**6.10 The Magic Formula with both slips: Bakker's 1989 method (2026-12-22; replaces D248's rule).** D248 made the force fall toward sliding, but its direction was wrong: with a wheel locked at 0.07 rad, the sideways force was about 25% too small. A sliding tire's force must point against its sliding velocity. The library now uses the method printed in the 2003 thesis, (3.68), (3.70) and (3.71), pp. 48-49: each slip over its own peak slip gives one normalized slip, which drives both pure curves; the force's direction turns from the elastic one to the sliding one as that slip grows. Its one parameter, q<sub>1</sub> = 1, is an estimate (E): halfway turned at the peak. The size is 0.862 Fz at 10% braking, 0.814 at 30% and 0.771 locked; with one slip alone nothing changes. The aligning moment has no rule in the thesis; it keeps the slip angle's share. Not checked against tire data. What q<sub>1</sub> changes: from 0.1 to 10 the force's size stays the same to three decimals, and its direction turns by about 4&deg; at most (at 10% braking), under 0.1&deg; when locked; one slip alone is unaffected. Test: `script_test_fcn_VD_tireModel`, TEST case 20008.

**6.11 Do the brush tire and the Magic Formula agree when they share a peak? (Sean, 2026-12-22: "it is often asserted in the literature that both give more/less the same results".)** Front tire, forces over Fz, slip angles to 0.4 rad.

![Brush tire and Magic Formula: lateral with the peak moved, and braking](../Images/TireAnchors_brushVsMagicFormula.png)

| Compared with the brush tire | rms gap | largest gap |
|---|---|---|
| Braking, anchors as they are | 0.017 | 0.059 |
| Lateral, anchors as they are (0.8625 at 0.16 rad) | 0.092 | 0.199 |
| Lateral, Magic Formula's peak moved to the brush's (0.836 at 0.263 rad) | 0.036 | 0.074, at 0.10 rad |
| Lateral, B, C, D and E all fitted to the brush curve | 0.005 | 0.011 |

So yes, roughly: in braking they already agree, and moving the lateral peak closes about 60% of the gap. What is left is the bend before the peak, where the Magic Formula stays closer to the straight line. With all four numbers free, the Magic Formula copies the brush curve within about 1% of the load, but its starting slope is then 7.0 per rad, not the tire's 7.9. This compares two models with each other, not with tire data.

## 7. Files and checks

| File | What | Check |
|---|---|---|
| `Functions/TireModels/fcn_VD_tireAnchors.m` | the anchors per tire; since D217 the longitudinal coefficient per axle (from `fcn_VD_brushModelParameters`) and anchor 12 | `script_test_fcn_VD_tireAnchors.m`: PASS |
| `Functions/TireModels/fcn_VD_tireLoadSensitivity.m` | the load rule; since D217 a smooth corner by default (`Form`, `BlendWidthFraction`) | its test: PASS, new case 20004 |
| `Functions/TireModels/fcn_VD_tireFromAnchors.m` | the five models' parameters from the anchors (Sean's grid), and their curves; the moment's C from anchor 12 | `script_test_fcn_VD_tireFromAnchors.m`: PASS |
| `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` | measures each anchor (13 checks) on a model's curves | `script_test_fcn_VD_tireMeasureAnchors.m`: PASS; TEST 20002 is the pattern of 3.1 |
| `Functions/TireModels/fcn_VD_tireDefaultParameters.m` | the vehicle file's `TireFront`, `TireRear`, now taken from `fcn_VD_tireAnchors` (one home of the values) | its test: PASS |
| `Data/vehicleParameters_2013ToyotaPriusFour.mat` | re-saved 2026-12-19: `TireFront`/`TireRear` (longitudinal coefficient 17.96 / 35.48), the axle masses (B005), one help text (B004); the other 203 fields checked unchanged | `scratch\claudeRun_B005_resave.m` (Claude's work folder) |
| `Functions/TireModels/script_compare_tireModelsToAnchors.m` | the tables of section 3 and the four images it makes | ran hidden, 12 s; images saved only when their pixels change |
| `Functions/TireModels/fcn_VD_tireRelaxation.m` and its test | the relaxation length applied to a known force history, built before D203 moved it to the subsystems work; not used by anything | its test PASSes; kept as the subsystems work's starting point (Sean, Q243 A) |

Seventeen tire and parameter tests ran hidden in one `matlab -batch` (2026-12-19, 2:18 AM): all PASS. Not changed: the vehicle models and their brush tire (they never read the anchors), the menu demos' numbers. Workaround in the comparison script: in the template plot's tiled layout, the degree axes that `fcn_VD_plotTireCurves` adds cannot be placed (MATLAB warns "Unable to set 'Position' ... TiledChartLayout") and the moment panel's lands on the lateral panel; the script removes them and puts the titles back. The fix belongs in `fcn_VD_plotTireCurves` / `fcn_VD_plotAddDegreeAxis`.

## Plan
1. Sean's look (T008, below); the card closes on his word.
2. Later: the relaxation length in the subsystems work (D203); Magic Formula hard and LuGre, Someday (D203); TMeasy, Fiala (W131).
3. Done (D204, D205): the five models on one interface, `fcn_VD_tireModel` (with `fcn_VD_tireLinear`, `fcn_VD_tireBrush`, the load rule `fcn_VD_tireLoadSensitivity`); the tire parameters in the vehicle file (`TireFront`, `TireRear`, from `fcn_VD_tireDefaultParameters`); the tire demo's library panels (`Documentation_VDClass_DemoExplanation_Tires.md`).

## Tests for the user
- **T008** (2026-12-19): look at the three template plots in section 4. Do the curves' differences read as modeling differences (same starting slope, different bend and end)? Is the moment panel's scale useful, and do the thin grey lines at &plusmn;0.0745 rad (anchor 12) help or clutter? Setup, if a rerun is wanted: from the repo root, `script_compare_tireModelsToAnchors`.

## Open questions
(none: section 6's six questions were settled by D209, D212 and D217)

## Change log
- 2026-12-17 11:03 PM: first version (card #2, D197, D198), written unattended in a side session.
- 2026-12-17 11:16 PM: Sean's model list (D199) and grid (D201); the brush = LuGre claim checked (section 5).
- 2026-12-17 11:21 PM: a relaxation-length layer (D202).
- 2026-12-17 11:27 PM: Sean's final scope (D203): five models only; saturated linear and Dugoff with a fixed trail (saturated linear's falling-trail option taken out again, its file back to the original); Magic Formula hard, LuGre and the extras out of the code (kept in commit `be0815c`); section 5's LuGre figure is that commit's. Nothing in it reviewed yet.
- 2026-12-19 2:20 AM (Claude, unattended, D217): rerun with D209's anchors (8 / 11 per rad, peak 0.16 rad, rated load 5690 N); the open questions closed: rated load (D209), CG and axle masses (D212), and by Claude on Sean's Q262 B: the longitudinal coefficient per axle by the patch rule (6.2, 6.7; the race-tire guess withdrawn), the smooth load corner (6.4), anchor 12 for the moment's peak (6.5). Tables, grid and the four pictures redrawn; section 6 rewritten; T008 posted. The questions as they stood before: slip angle at the lateral peak (6.1); rated load 6033 or 5690 N (6.3); flat-then-line or smooth load rule (6.4); an anchor for the moment's peak (6.5); CG or axle masses (6.6); keep 22.9 or a passenger-tire value (6.7).
- 2026-12-21, Claude (D245, D247, D248, D249): Dugoff's textbook form, the brush tire's static friction, the Magic Formula with both slips; the tables' Dugoff and brush rows and the three template plots redrawn; 6.5, 6.8 and 6.9 rewritten, 6.10 new; the opening words follow Sean's wording. Section 5's figure and numbers are still those of the one-friction brush tire.
- 2026-12-22, Claude (Q321): the brush tire's friction falls with sliding speed; the Magic Formula with both slips by Bakker's method; the thesis is the 2003 licentiate thesis (it was cited as his 2007 one); brush rows, the three plots, 6.5, 6.9 and 6.10 redone.
- 2026-12-22, Claude (D254): what the estimated values change (6.9, 6.10); the vehicle models' moment with wheel slip, and what it means for the friction estimate (6.9); brush against Magic Formula with a shared peak (6.11, new).
- 2026-12-22, Claude (D255): anchor 10 from 0.16 to 0.298 rad, and anchor 12 with it to 0.0745 (6.5); tables and the three plots of section 4 redone.
- 2026-12-22, Claude (D256): the brush tire's friction fall, exponent 2 and speed scale V/2; brush rows, the plots, 6.5, 6.9 and 6.11 redone.
- 2026-12-22, Claude (W142, Q325 A): the friction estimators take the wheel slip (6.9).
- 2026-12-23, Claude (W147, W148): solid lines only in the three pictures of section 4, redrawn; "lag" kept for a pure delay.
