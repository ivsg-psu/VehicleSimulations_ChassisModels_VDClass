# VDClass: every tire model held to the same physics anchors (card #2, D197, D198, D199, D201)

*Words: an **anchor** is a number every tire should show, whatever its model (a slope at zero slip, a peak, where the peak is, a sliding force, a trail). There is no truth model in VDClass (nothing is validated, D197), so every tire model is fitted to the same anchors, and the differences that remain between the curves are **modeling error**, not parameter error. That difference is what is taught. The template plot itself is described in `Documents/Documentation_VDClass_TireCurves.md`.*

## Review now
- **(Claude to Sean, 2026-12-17, written unattended in its own session)** New: the anchor function; Sean's six models (D199) fitted and checked by his grid (D201); the grid with each cell's result (section 3.1); the template plots with the anchors as targets (section 4); the check of "brush = LuGre in steady state" (section 5, **it does not hold** beyond "same family, same slope"); and what looks physically wrong (section 6, 6.1 matters most: the lateral anchors nearly contradict each other for the front tire).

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

**How the load sensitivity is read (anchor 3).** Sean's words (D197): "roughly ratiometric 1:1 for low loads and drops, mostly linearly, to 1:0.8 near tire's rated peak load". Coded as: the coefficient is the file's value up to the axle's **static load per tire**, then a straight line down to 0.8 of it at the rated load (extended beyond). The static load is where the file's value is used today (`fcn_VD_brushModelParameters`, D052). This puts a kink at the static load; 6.4 says why a smooth curve may be better. The start of the drop is an option (`LoadSensitivityStart`).

![The cornering coefficient against load: the anchors (black) and the one-coefficient-set Magic Formula 1989 fit (orange)](../Images/TireAnchors_loadSensitivity.png)

## 2. How each model gets its parameters (Sean's grid, D201)

`Functions/TireModels/fcn_VD_tireFromAnchors.m` (one list of models, in its `EDIT HERE` block). In Sean's grid, **f** = the anchor sets the model's parameters; **c** = a test must find it met; **na** = not applicable.

| Model | Code it runs | f / c / na for anchors 1 to 11 | How the "f" anchors are met |
|---|---|---|---|
| Linear | (inline) | c f f f na na na na f na c | C&alpha;(Fz), Cx; Mz = t C&alpha; &alpha; |
| Saturated linear | `fcn_VD_tireSaturatedLinear` | c f f f na f f f f f c | slope, clipped at the **peak** force; where it clips follows (1.15 &mu;/(C&alpha;/Fz) &asymp; 0.085 rad front, D201 (a)), so 7 and 8 are reported, not forced; trail falls linearly to zero at 0.11 rad (new option `TrailZeroCrossing`, D201 (b)) |
| Dugoff | `fcn_VD_tireDugoff` | c c f f f f c c f f c | friction = peak at zero slip, falling linearly with slip magnitude &radic;(&kappa;&sup2; + tan&sup2;&alpha;) to sliding at 1 (new option `FrictionSliding`, the original paper's reduction at one speed, D201 (c)); the same falling trail, now a third output (D201 (b)) |
| Magic Formula simple (`mfSimple`) | `fcn_VD_tireMagicFormula`, stage 2 | c f f f f f f f f f c | D = peak; sin(C&pi;/2) = sliding/peak; BCD = stiffness; E puts the peak at the anchor slip. Moment: C = 2.4 (typical, Lesson 26), B from the zero crossing, BCD = t C&alpha;, E = 0 |
| Magic Formula hard (`mf52Published`, `mf1989Published`) | `fcn_VD_tireMagicFormulaCoefficientsMF52` / `...1989` with the sets the repo holds | c c c c c f c c c c c | not refitted; only the peak is set, by &lambda;<sub>&mu;</sub> = anchor peak / D at each load (D multiplied by &lambda;<sub>&mu;</sub>, B divided, so the stiffness BCD stays the set's). Neither form has a moment here |
| Brush (`brush`, LuGre stand-in) | `fcn_VD_st5dofTireForcesBrush`, `fcn_VD_dt7dofAligningMomentsBrush` (the vehicle models' code) | c c c c f c c c c c c | one &mu; = sliding; C&alpha;, Cx given as the vehicle models give them; patch length 6t so its trail a/3 = t |

The sets "MF hard" uses (copied from the coefficient functions' test scripts, where their sources are): MF 5.2 longitudinal = the fitted set in the TNO 2013 presentation (Schmeitz); MF 5.2 lateral = the Racer page's example extract (an illustration); 1989 longitudinal = the Racer page's example from Genta's book (a Ferrari race tire); 1989 lateral = illustration values made for the Prius in `script_test_fcn_VD_tireMagicFormulaCoefficients1989` (**not published**). None of them is a Prius tire.

Also in the tables, not in the grid: `lugreSteadyState` (section 5) and, for teaching, `mfSine`, `mfShape`, `mfShifts` (Magic Formula stages 0, 1, 3) and `mf1989Fitted` (one 1989 lateral set fitted to anchors 2, 3, 6, 7 over all loads).

## 3. The results

Measured by `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` on each model's curves (slip angles to 1.2 rad, braking slip ratios to -0.99; "meets" = within 5 percent). The pattern at the front tire's static load is a kept test (TEST case 20002 of `script_test_fcn_VD_tireMeasureAnchors.m`), so a change to any model shows there. `Functions/TireModels/script_compare_tireModelsToAnchors.m` prints these tables.

### 3.1 Sean's grid with each cell's result (front tire, 4086 N; anchor 3 at the rated load, 6033 N)

| Model | 1 zero | 2 C&alpha; | 3 load sens. | 4 Cx | 5 sliding | 6 peak | 7 &alpha; at peak | 8 &kappa; at peak | 9 trail | 10 Mz zero | 11 steering trail |
|---|---|---|---|---|---|---|---|---|---|---|---|
| linear | c ok | f ok | f ok | f ok | na | na | na | na | f ok | na | c ok |
| saturatedLinear | c ok | f ok | f ok | f ok | na | f ok | f **misses** | f **misses** | f ok | f ok | c ok |
| dugoff | c ok | c ok | f ok | f ok | f ok | f **misses** | c **misses** | c **misses** | f ok | f ok | c ok |
| mfSimple | c ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | f ok | c ok |
| mf52Published | c **misses** | c **misses** | c **misses** | c **misses** | c **misses** | f ok | c **misses** | c **misses** | c **not modeled** | c **not modeled** | c **not modeled** |
| mf1989Published | c ok | c ok | c **misses** | c ok | c **misses** | f ok | c **misses** | c **misses** | c **not modeled** | c **not modeled** | c **not modeled** |
| brush | c ok | c ok | c ok | c ok | f ok | c **misses** | c **misses** | c **misses** | c ok | c **misses** | c ok |

Reading it:
- **Fit cells that miss** (they cannot be forced by the model's form): saturated linear 7, 8 (it clips at 0.085 rad and slip 0.038, D201 (a)); Dugoff 6 (with friction falling from 0.8625 its force still only reaches 0.777 Fz, -10%: the force bends over too slowly to reach the friction before the friction has fallen).
- **Magic Formula simple meets all eleven**, at every load and both axles (TEST case 20001).
- **MF hard misses most checks**, as expected of sets made for other tires: MF 5.2 C&alpha;/Fz 16.2 (+58%), its Fx has a horizontal shift (so zero slip does not give zero Fx), slip at peaks +55% and -24%, Fx sliding -18%; the 1989 sets match anchors 2 and 4 (2 because the lateral set was made for the Prius; 4: see 6.7) but not the load sensitivity or the peak slips. Neither form has a moment here.
- **Brush**: meets its slopes, sliding and trails, misses the peak (one friction: peak = sliding, -13%), its slip (0.217 rad, +98%; slip ratio 0.0895, -25%) and the moment's zero crossing (0.217 rad).

### 3.2 Measured values

Marks: **ok** meets; **miss** misses (measured value, error); **no peak**: still rising at the largest slip; **none**: no zero crossing; "-": the model has no such output.

#### Front, static load (Fz = 4086 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 10.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 12.2 (+1532%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 10.2 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | **miss** 0.085 (-23%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| dugoff | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | **miss** 0.777 (-10%) | **miss** 0.383 (+248%) | ok 0.745 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mfSimple | ok | ok 10.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.757 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mf52Published | **miss** | **miss** 16.2 (+58%) | **miss** 18.5 (-19%) | ok 0.862 (-0%) | **miss** 0.17 (+55%) | ok 0.775 (+3%) | ok 0.862 (-0%) | **miss** 0.091 (-24%) | **miss** 0.616 (-18%) | - | - | - |
| mf1989Published | ok | ok 10 (-2%) | ok 22.9 (+0%) | ok 0.862 (-0%) | **miss** 0.208 (+89%) | **miss** 0.792 (+6%) | ok 0.862 (-0%) | **miss** 0.0405 (-66%) | **miss** 0.458 (-39%) | - | - | - |
| brush | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.217 (+98%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.217 (+98%) | ok 0.0465 (-0%) |
| lugreSteadyState | ok | ok 10.2 (-0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.742 (-1%) | **no peak** | **no peak** | ok 0.748 (-0%) | - | - | - |

#### Front, rated load (Fz = 6033 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 8.16 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 9.79 (+1206%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 8.16 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | ok 0.106 (-4%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| dugoff | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | **miss** 0.767 (-11%) | **miss** 0.422 (+284%) | ok 0.743 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mfSimple | ok | ok 8.16 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.755 (+1%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mf52Published | **miss** | **miss** 14.1 (+73%) | **miss** 18.3 (-20%) | ok 0.862 (-0%) | **miss** 0.195 (+77%) | ok 0.779 (+4%) | ok 0.862 (-0%) | **miss** 0.0875 (-27%) | **miss** 0.613 (-18%) | - | - | - |
| mf1989Published | ok | **miss** 7.3 (-11%) | ok 22.9 (+0%) | ok 0.862 (-0%) | **miss** 0.285 (+159%) | **miss** 0.801 (+7%) | ok 0.862 (-0%) | **miss** 0.0405 (-66%) | **miss** 0.458 (-39%) | - | - | - |
| brush | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.27 (+145%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.27 (+145%) | ok 0.0465 (-0%) |
| lugreSteadyState | ok | ok 8.16 (-0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.739 (-1%) | **no peak** | **no peak** | ok 0.748 (-0%) | - | - | - |

#### Rear, static load (Fz = 2682 N)

| Model | Zero slip | Ca/Fz [1/rad] | Cx/Fz | Fy peak/Fz | alpha at Fy peak [rad] | Fy sliding/Fz | Fx peak/Fz | kappa at Fx peak | Fx sliding/Fz | Trail [m] | Mz zero [rad] | Steering trail [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Anchor** | 0 | 14.2 | 22.9 | 0.8625 | 0.11 | 0.75 | 0.8625 | 0.12 | 0.75 | 0.03 | 0.11 | 0.04646 |
| linear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | **no peak** | **no peak** | **miss** 17 (+2172%) | **no peak** | **no peak** | **miss** 22.7 (+2923%) | ok 0.03 (+0%) | **none** | ok 0.0465 (+0%) |
| saturatedLinear | ok | ok 14.2 (+0%) | ok 22.9 (+0%) | ok 0.862 (+0%) | **miss** 0.061 (-45%) | **miss** 0.862 (+15%) | ok 0.862 (+0%) | **miss** 0.038 (-68%) | **miss** 0.862 (+15%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| dugoff | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | **miss** 0.789 (-9%) | **miss** 0.329 (+199%) | ok 0.746 (-1%) | **miss** 0.797 (-8%) | **miss** 0.271 (+126%) | ok 0.739 (-2%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mfSimple | ok | ok 14.2 (+0%) | ok 22.9 (-0%) | ok 0.862 (+0%) | ok 0.11 (+0%) | ok 0.761 (+2%) | ok 0.862 (+0%) | ok 0.12 (+0%) | ok 0.776 (+3%) | ok 0.03 (-0%) | ok 0.11 (+0%) | ok 0.0465 (-0%) |
| mf52Published | **miss** | **miss** 17.4 (+22%) | **miss** 18.6 (-19%) | ok 0.862 (-0%) | **miss** 0.158 (+44%) | ok 0.773 (+3%) | ok 0.862 (-0%) | **miss** 0.096 (-20%) | **miss** 0.622 (-17%) | - | - | - |
| mf1989Published | ok | **miss** 12.2 (-14%) | ok 22.9 (+0%) | ok 0.862 (-0%) | **miss** 0.17 (+55%) | **miss** 0.788 (+5%) | ok 0.862 (-0%) | **miss** 0.0405 (-66%) | **miss** 0.458 (-39%) | - | - | - |
| brush | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | **miss** 0.75 (-13%) | **miss** 0.158 (+43%) | ok 0.75 (+0%) | **miss** 0.75 (-13%) | **miss** 0.0895 (-25%) | ok 0.75 (+0%) | ok 0.03 (-0%) | **miss** 0.158 (+43%) | ok 0.0465 (-0%) |
| lugreSteadyState | ok | ok 14.2 (-0%) | ok 22.9 (-0%) | **no peak** | **no peak** | ok 0.745 (-1%) | **no peak** | **no peak** | ok 0.748 (-0%) | - | - | - |

The half-load table and the teaching extras (stages 0, 1, 3; `mf1989Fitted`) are printed by the script.

## 4. Sean's six models on the template plot, with the anchors as targets

Black **x**: the peaks (lateral at &plusmn;0.11 rad; longitudinal at slip ratio -0.12 braking and +0.12 traction, drawn at -12% and +10.7% on the template's slip axis) and the moment's zero crossings (&plusmn;0.11 rad). Black dotted lines through zero: the anchor slopes (C&alpha;/Fz, Cx/Fz, and t C&alpha;/(Fz Lp) on the moment panel, Lp = 6t = 0.18 m). Gray: peak (solid) and sliding (dashed) friction. The moment panel is scaled to the curves that bend over; the linear tire's straight line leaves the view. "MF hard" is drawn with its MF 5.2 set.

What to notice: all start on the same slope and end near the same sliding line, yet bend over in very different places, and only the simple Magic Formula passes through every target; the published MF 5.2 set starts steeper (its own C&alpha;) and its Fx falls well below sliding; Dugoff's peak is low and late. On the moment panel the saturated linear and Dugoff moments (falling trail) and the brush moment rise, fall and reach zero; only the brush tire's reaches zero late (0.22 rad).

![Sean's six tire models fitted to the anchors, front tire at half its static load, 2043 N](../Images/TireAnchors_frontHalfLoad.png)

![Sean's six tire models fitted to the anchors, front tire at its static load, 4086 N](../Images/TireAnchors_frontStatic.png)

![Sean's six tire models fitted to the anchors, front tire at its rated load, 6033 N: the cornering coefficient is 8.16, so the curves start shallower](../Images/TireAnchors_frontRated.png)

## 5. Is the repo's brush tire "LuGre brush type" in steady state? (D199: to check)

**Plain answer: no, not beyond "same family".** They share their origin (Lund; LuGre is Lund-Grenoble) and their idea (elastic bristles in the contact patch, with a slope at zero slip set by the bristle stiffness), but their steady-state curves differ, and the difference is large where the anchors are.

The equations, side by side (pure slip, one friction value; `fcn_VD_tireFromAnchors` codes both, and TEST case 20006 of its test script checks the numbers below):

| | Brush tire in the repo (Svendenius form) | Distributed LuGre, steady state |
|---|---|---|
| Source | Svendenius, *Tire Modeling and Friction Estimation*, PhD thesis, Lund 2007 (eq. 4.10-4.18, as cited in `fcn_VD_st5dofTireForcesBrush`); Svendenius and Wittenmark, ECC 2003 | Canudas de Wit, Tsiotras, Velenis, Basset and Gissinger, "Dynamic friction models for road/tire longitudinal interaction", *Vehicle System Dynamics* 39(3), 2003; Deur, Asgari and Hrovat, *VSD* 42, 2004 (closed-form steady state) |
| Pressure in the patch | parabolic | uniform in the basic form (others possible) |
| Friction law | Coulomb: one value in the repo (the code's comments name a peak value at eq. 4.13 and a sliding value at eq. 4.18, but it is passed one) | Stribeck: g(v) = &mu;<sub>c</sub> + (&mu;<sub>s</sub> - &mu;<sub>c</sub>) e<sup>-(v/v<sub>s</sub>)<sup>a</sup></sup>, a function of the **sliding speed**, plus a viscous term |
| Patch split | a sticking zone and a sliding zone with a sharp boundary | no sharp boundary: every bristle slips a little |
| Force, pure slip | F/(&mu;Fz) = 1 - (1 - &Psi;)&sup3;, &Psi; = C&alpha; tan&alpha;/(3&mu;Fz), and = 1 once &Psi; &ge; 1 (full slide at tan&alpha; = 3&mu;Fz/C&alpha;) | F/Fz = g (1 - (1 - e<sup>-x</sup>)/x), x = &theta;\|s\|/g, &theta; = 2 C/Fz: approaches g only as the slip grows without end |
| Depends on speed? | no | yes, through g(V s) |
| Internal state (dynamics) | none | the bristle deflection z(&zeta;, t) |

With the same slope and the same friction (the brush tire with &mu; = 0.75; LuGre with &mu;<sub>c</sub> = 0.75, &mu;<sub>s</sub> = 0.8625):

![The brush tire against steady-state LuGre, front tire, 4086 N: the same slope at zero, but LuGre rises far more slowly](../Images/TireAnchors_brushVsLuGre.png)

- At the brush tire's full slide (0.217 rad), LuGre without the Stribeck term is at 0.834 of &mu;Fz (exactly 1 - (1 - e<sup>-6</sup>)/6).
- With the Stribeck term (v<sub>s</sub> = 3.5 m/s, a = 0.5: **assumed values**, the order of the published ones), the largest force within 1.2 rad is 0.787 Fz at 1 m/s, 0.756 at 5 m/s, 0.742 at 20 m/s, and it comes at about 1 rad or more. So in steady state LuGre gives **no peak near 0.11 rad**: its "peak above sliding" is in the friction law, at low sliding speed, and by the time the patch slides at road speed the friction has already fallen.
- So the repo's brush tire is a fair stand-in for the **family** (D199 holds that far), but not for LuGre's curve: the brush tire saturates sharply, LuGre slowly. Its dynamics (the reason to use LuGre) are not in the brush tire at all.

## 6. What looks physically wrong, or needs Sean's choice

**6.1 The lateral anchors nearly contradict each other for the front tire.** A straight line with slope C&alpha; reaches the peak force at (peak/Fz)/(C&alpha;/Fz): **0.085 rad** at the static load, **0.106 rad** at the rated load, against a peak anchored at 0.11 rad. So the curve must stay nearly straight right up to its peak. The simple Magic Formula does it only with E = **-7.2** (front, static) and **-14.0** (front, rated), against -2.5 for the rear and -0.04 for the longitudinal force (whose anchors fit together: stage 1, E = 0, already meets them). The saturated linear tire shows the same thing from the other side: at the rated load it clips at 0.106 rad and "meets" anchor 7. For comparison, the brush tire peaks at 3 &times; the straight-line slip, the Magic Formula with E = 0 at 3.2 &times;. *Choice for Sean:* keep 0.11 rad for all tires, or let the slip at the peak follow the stiffness (for example a fixed multiple of peak/C&alpha;), or a value per axle.

**6.2 The "45.8" is the repo's brush setup, not the parameter file.** `fcn_VD_brushModelParameters` sets Cx = C&alpha; &times; (patch width / patch length); with its patch lengths (front 0.087 m, rear 0.060 m) that gives Cx/Fz = **22.9 front and 45.8 rear** (measured). The anchors use 22.9 for both, as D198 says; the brush setup was not changed. The same patch lengths give a brush trail a/3 of 0.0145 m front and 0.010 m rear, half or a third of the 0.030 m anchor.

**6.3 The sidewall says load index 89, not 91.** The file's `TireSidewallMarkings` is "P195/65R15 89S": index 89 is 580 kg = 5690 N; D198 assumed 91 (6033 N). `RatedLoad=5690` gives the sidewall's value.

**6.4 The load-sensitivity curve has a kink at the static load.** As coded, flat up to the static load, then falling. A real tire's curve is smooth; the one-set 1989 fit (`mf1989Fitted`) misses the static-load value by 7% (front) while meeting half load and rated load within 2%.

**6.5 The aligning moment's shape is pinned at only two points** (slope and zero crossing). With C = 2.4 and E = 0 the simple Magic Formula moment peaks at only 0.021 rad and about 15 N m (front, static) and stays slightly negative past the crossing; the brush, saturated linear and Dugoff moments peak near 0.05 rad. A peak anchor (size or slip) would pin the shape.

**6.6 The parameter file's CG and axle masses disagree.** `DistancesCGFromRearAxle` = 1.63 m puts 60.4% of the weight on the front axle (4086 N per front tire); `MassCurbFrontAxle` = 765.9 kg of 1380 kg puts 55.5% there (3757 N). The anchors, like `fcn_VD_brushModelParameters`, use the CG position.

**6.7 The 22.9 for Cx/Fz matches the Ferrari example exactly.** The 1989 longitudinal set from Genta's book (b4 = 229 N per percent per kN) gives Cx/Fz = 22.9 at every load, which is why `mf1989Published` "meets" anchor 4. If D198's 22.9 came from that example (likely, not checked), anchor 4 is a race tire's value; passenger tires are often quoted lower and with a load dependence.

**6.8 Dugoff cannot reach the peak anchor with friction falling linearly with slip.** Its force bends over so gradually that the friction has fallen before the force gets there: 0.777 Fz at 0.38 rad (front, static). A faster-rising force (or friction that stays at the peak longer) would be needed; D201 (c)'s form is kept as asked.

## 7. Files and checks

| File | What | Check |
|---|---|---|
| `Functions/TireModels/fcn_VD_tireAnchors.m` (new) | the anchors per tire | `script_test_fcn_VD_tireAnchors.m`: PASS |
| `Functions/TireModels/fcn_VD_tireFromAnchors.m` (new) | each model's parameters from the anchors (Sean's grid), and its curves | `script_test_fcn_VD_tireFromAnchors.m`: PASS (cases 20005 MF hard, 20006 LuGre) |
| `Functions/TireModels/fcn_VD_tireMeasureAnchors.m` (new) | measures each anchor (12 checks) on a model's curves | `script_test_fcn_VD_tireMeasureAnchors.m`: PASS; TEST 20002 is the pattern of 3.2 |
| `Functions/TireModels/fcn_VD_tireSaturatedLinear.m` (option added) | `TrailZeroCrossing`, default off (D201 (b)) | its test: PASS, new case 20005; old cases unchanged |
| `Functions/TireModels/fcn_VD_tireDugoff.m` (options added) | `FrictionSliding`, `SlidingSlip`, `PneumaticTrail`, `TrailZeroCrossing`, third output; default off (D201 (b), (c)) | its test: PASS, new case 20006; old cases unchanged |
| `Functions/TireModels/script_compare_tireModelsToAnchors.m` (new) | the tables of section 3 and the five images | ran hidden, 15 s; images saved only when their pixels change |

| `Functions/TireModels/fcn_VD_tireRelaxation.m` (new) | the relaxation-length layer (section 8) | `script_test_fcn_VD_tireRelaxation.m`: PASS (hidden, about 11:20 PM) |

The first five tests ran hidden in one `matlab -batch` (2026-12-17, about 11:15 PM). Not changed: the vehicle models, the menu demos, the Magic Formula functions, `fcn_VD_plotTireCurves`. Workaround in the comparison script: in the template plot's tiled layout, the degree axes that `fcn_VD_plotTireCurves` adds cannot be placed (MATLAB warns "Unable to set 'Position' ... TiledChartLayout") and the moment panel's lands on the lateral panel; the script removes them and puts the titles back. The fix belongs in `fcn_VD_plotTireCurves` / `fcn_VD_plotAddDegreeAxis` (card #44).

## 8. The relaxation length, as a layer on any model (D202)

`Functions/TireModels/fcn_VD_tireRelaxation.m`: a real tire does not build its force the instant the slip changes; the patch has to roll about one relaxation length &sigma; first. The function passes any tire model's steady force F<sub>ss</sub> (one column per channel: Fy, Mz, Fx, several tires) through

&nbsp;&nbsp;&nbsp;&nbsp;dF/dt = (|V|/&sigma;) (F<sub>ss</sub> - F),

so the lag is over **distance**: after one relaxation length of rolling, 63% of the way (1 - 1/e), at any speed; a wheel that does not roll keeps its force. &sigma; and V may change at every time step (&sigma; grows with C&alpha;, so with load). The step is exact when F<sub>ss</sub> changes linearly within a step, and stable at any step size.

Checked (its test): the 63% point after 0.5 m at 20 m/s; exact against exp(-s/&sigma;) at time steps 0.1 ms to 0.1 s; a ramp trails by &sigma;/V seconds; zero speed freezes the force; varying &sigma; and V within 2% of a 1-&mu;s Euler solution; on the simple Magic Formula's Fy and Mz together.

Not done, on purpose: it is not wired into the vehicle models (a subsystem switch, later, D202), and no relaxation length is chosen yet. A value from the anchors needs a carcass lateral stiffness k<sub>y</sub> (&sigma; = C&alpha;/k<sub>y</sub>); passenger-car values are commonly quoted in the 0.3 to 0.7 m range (Pacejka, chapter 5; not checked against a Prius tire).

## Plan
1. Sean answers the open questions below (6.1 matters most: it changes every smooth model's shape).
2. Later (W131, low priority, unattended): TMeasy, Fiala; MF 5.2's moment; a LuGre model with its dynamics (D202: not tonight; MF hard: Someday); the relaxation layer as a switch in the vehicle models.
3. Card #11 (the tire demo) can use `fcn_VD_tireFromAnchors` and the target drawing of `script_compare_tireModelsToAnchors.m`.

## Tests for the user
- T (number to be given by the main session): look at the three template plots in section 4 and the LuGre figure in section 5. Do the curves' differences read as modeling differences (same start, same end, different bend)? Is the moment panel's scale useful?

## Open questions
Q numbers to be given by the main session (this file was written in a side session, which does not hand out IDs).
- Slip angle at the lateral peak: keep 0.11 rad for all tires, or let it follow the stiffness (6.1)?
- Rated load: D198's 6033 N (index 91) or the sidewall's 5690 N (index 89) (6.3)?
- Load sensitivity: flat up to the static load then a straight line (as now), or one smooth line (6.4)?
- An anchor for the aligning moment's peak (6.5)?
- Which of the CG position and the axle masses is right (6.6)?
- Keep Cx/Fz = 22.9, or a passenger-tire value (6.7)?
- Which relaxation length (or carcass stiffness) for the Prius tire (section 8)?

## Change log
- 2026-12-17 11:03 PM: first version (card #2, D197, D198), written unattended in a side session.
- 2026-12-17 11:16 PM: Sean's model list (D199) and grid (D201): saturated linear clips at the peak; Dugoff and saturated linear get a falling trail, Dugoff a falling friction (options, default off); MF hard = the published sets with &lambda;<sub>&mu;</sub>; the steering trail checked; the brush = LuGre claim checked (section 5); the slopes measured as differences (a shifted curve is not zero at zero). Nothing in it reviewed yet.
- 2026-12-17 11:21 PM: section 8, the relaxation-length layer (D202), standalone, not wired into the vehicle models.
