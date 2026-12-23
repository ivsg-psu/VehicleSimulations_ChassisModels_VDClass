# VDClass: tire models compared on one template plot (W076)

*Words: a **tire curve** is a tire model's force (or moment) against its slip, at one load and one friction. This file is the README for comparing tire models: the template plot, the models drawn on it so far, and the plan for the next ones. The design of the tire-model interface itself is in `Documents/Documentation_VDClass_TireModels.md` (W032; its open questions are Q023 and Q024).*

## Review now
- **(Claude to user, 2026-12-09 10:10 AM)** New since your read:
  - section 2.1, the saturated linear tire (W083), now the third curve on the template plot;
  - B008 fixed the way you meant it (D119, 10:26 AM, replacing D115): `contact_patch_length` is the patch's full length everywhere, and the brush moment code (4 MATLAB functions, 13 Simulink blocks) halves it itself (section 3 item 2);
  - section 6.1: the diagram of where the trail a/3 comes from, and why it shrinks as the patch slides. The patch-length estimate compared with published data is still W085.

  The demo-facing summary is now its own file, `Documents/Documentation_VDClass_DemoExplanation_TireCurves.md` (D114).

Purpose (Sean, 2026-12-09 12:06 AM): "we really haven't compared the different tire models yet. Right now we've got the linear tire model, and a brush type tire model. Other models would include a saturated linear, the Dugoff model, the magic tire model, and the LuGre model." And (12:19 AM): "getting the plots of the models set up first is a good idea. That way we can visually tune the model behavior to match, for example, peak friction, sliding friction, cornering stiffness, etc. As well, we can establish sign conventions to make comparisons clearer."

## 1. Status

| Tire model | Code | On the template plot | Notes |
|---|---|---|---|
| Linear | `fcn_VD_st2dofTireForcesLinear` (lateral only) | yes | Fx and trail taken from the brush stiffnesses. Not yet in `Functions/TireModels/` (W084) |
| Brush (Svendenius) | `fcn_VD_st5dofTireForcesBrush`, `fcn_VD_st5dofAligningMomentsBrush` (and the dt7dof copies) | yes | Mz sign fixed (B001, B007); moment halved, the code now uses a = L/2 (B008, D119). Not yet in `Functions/TireModels/` (W084) |
| Saturated linear | `Functions/TireModels/fcn_VD_tireSaturatedLinear.m` | yes (section 2.1) | linear up to the full-skid force; Mz = trail × force (D116) |
| Magic Formula, stages 0–3 | `Functions/TireModels/fcn_VD_tireMagicFormula.m` (`Stage=0..3`) | yes (its own figure, section 4.1) | matched to the brush slope and peak |
| Magic Formula, load stages | `fcn_VD_tireMagicFormulaCoefficients1989`, `fcn_VD_tireMagicFormulaCoefficientsMF52` | yes (section 5.1) | Fx and Fy; MF 5.2 Mz not yet; a full published set needed |
| Dugoff, LuGre | not yet | | W079, after the W076 demo (D116); LuGre has internal states |

## 2. The template plot

`Functions/VD_plot/fcn_VD_plotTireCurves.m` (test: `script_test_fcn_VD_plotTireCurves.m`, PASS 2026-12-09, 5.7 s). It takes one structure per model and draws three panels:

| Panel | y | x |
|---|---|---|
| Lateral | Fy / Fz | slip angle α [rad] |
| Longitudinal | Fx / Fz | slip [%]: braking left of zero, traction right |
| Aligning moment | Mz / (Fz × Lp), Lp the contact patch's full length | slip angle α [rad] |

- **Divided by the normal force** (Sean 12:19 AM), so curves at any load are on one scale, and the friction limits are horizontal lines: peak μ light grey, sliding μ dark grey (`FrictionPeak=`, `FrictionSliding=`). With a peak given, the force panels show ±1.6 μ, so a model without a limit (linear) leaves the view instead of setting the scale.
- **Slip in percent, a different definition on each side** (Sean: "percent slip (different for traction and braking)"); V is the wheel's speed over the road along its heading, Rω its rolling speed:
  - braking: −100·(V − Rω)/V, so −100 % is a locked wheel;
  - traction: +100·(Rω − V)/(Rω), so +100 % is a wheel spinning in place.

  The vehicle models use one slip ratio, κ = (Rω − V)/V. It converts as: braking 100·κ; traction 100·κ/(1 + κ). The brush model's σx = κ/(1 + κ) is exactly the traction definition.
- **Signs are ISO** (README C1, C2; D105): a positive slip angle gives a negative Fy (Fy = −Cα·α near zero) and a positive Mz near zero. Each panel's title says so.
- **The moment is divided by the load and the patch length** (D112 ← Q123 B), so all three panels are free of units. Mz/Fz alone is a length (the trail); over the patch length it is the moment arm as a fraction of the patch, and tires of different sizes compare directly. The field is `MzOverFzPatch`. Near zero slip its slope is the cornering coefficient × trail / Lp (a code test, case 3a).

![The template plot with three tire models, Prius front axle, friction 1.0: lateral force over load against slip angle (left), longitudinal force over load against percent slip, braking left and traction right (middle), aligning moment over load times patch length against slip angle (right). The dashed linear model, the solid brush model and the dotted saturated linear model share their slopes at zero slip; the brush model bends over to the friction line, the saturated linear model meets it in a corner, and its moment stays at its largest value while the brush moment falls back to zero.](../Images/TireCurves_threeModels.png)

The curves are the Prius front axle at its static load (8173 N), friction 1.0, from the models' own functions (DEMO case 10001 of the test script; regenerate with `script_test_fcn_VD_plotTireCurves`). The parameters come from `fcn_VD_brushModelParameters`: cornering coefficient 8.0 per rad (the Prius file's `TireFrontCorneringCoefficient`), and contact patch length from the sidewall markings (`contact_patch_length`, the full length L = 0.0868 m; the brush formula uses half of it, a = 0.0434 m, D119).

### 2.1 The saturated linear tire (W083, D116)

Sean's definition (2026-12-09 10:06 AM): "It's simply the linear tire up to the force value that is equivalent to full skid. The moment diagram would come simply from the multiplication of the lateral force times the pneumatic trail value. This method is a very poor approximation, but is commonly used for control systems design because the model is very easy to represent in an optimization framework."

`Functions/TireModels/fcn_VD_tireSaturatedLinear.m`, `[Y, M] = fcn_VD_tireSaturatedLinear(slip, stiffness, saturationValue, PneumaticTrail=t)`:
- Y = stiffness × slip, clipped at ± saturationValue (μ·Fz, the force in a full skid);
- M = t × Y.

Like the Magic Formula function, it returns Y with no sign convention, and the caller sets ISO signs: Fy = −Y(α), Mz = +M(α), Fx = +Y(κ). Its test, `script_test_fcn_VD_tireSaturatedLinear.m`, PASS. On the template plot it uses the brush tire's stiffnesses and trail, so all three models share their slopes at zero slip (plot test case 3c).

What the plot shows:
1. **Force:** the same as the linear tire until the friction line, then flat on it. The brush tire bends over smoothly and reaches the line later (about 3μFz/Cα = 0.38 rad, against 0.125 rad here). So the saturated model gives more force than the brush tire at every slip below full sliding, by up to about 0.3 of the load near 0.125 rad.
2. **Moment:** levels off at μ × t/L = 1/6 on this panel, three times the brush tire's peak (0.053), and never falls. In a real tire, and in the brush tire, the trail shrinks as the patch starts sliding from its rear, so the moment drops back toward zero near the friction limit. That drop is what a driver feels as the steering going light. The saturated model has no such warning, and it overstates the moment most just where the drop matters.
3. **Longitudinal:** the same construction, with the brush tire's Cx. Here the two are close, because the brush Cx is so high that both saturate within a few percent of slip (section 3 item 1).

## 3. What the plot already shows about the current models (to check)

1. **The brush longitudinal stiffness is high:** Fx saturates by about 15 % slip. It comes from Cx = Cα × (patch width / patch length) (D051, D054), an estimate. A Magic Formula fit to a published tire (section 5) would give a measured value to compare with.
2. **Fixed 2026-12-09 10:35 AM (B008, D119): `contact_patch_length` means the patch's full length L everywhere, as its name says, and the brush moment code halves it itself** (a = L/2, in `fcn_VD_st5dofAligningMomentsBrush`, `fcn_VD_dt7dofAligningMomentsBrush`, both `...EstimateFrictionCoefficient` functions, and the 13 `tp0` blocks of the 8 Simulink models). Every vehicle now gets brush theory's trail, L/6 = 0.0145 m here, and peak, 0.053 on this panel (plot test cases 3a and 3b check both); the hand-built test vehicles' 0.15 m now means a full length, so their moment halved too. (A first fix at 10:10 AM, D115, made the builder store the half length instead; Sean, 10:26 AM: "In normal English, the word length means total length, not half length [...] It's the functions expectations and wording that are weird and seemingly wrong", so it was replaced.) As found, before the fix: **the brush moment was twice brush theory's for builder-made vehicles.** The trail at zero slip is patch length / 3 (0.0289 m here, with a full patch length of 0.0868 m), and the moment panel peaks at 0.105. Brush theory with a the **half** length gives a trail of a/3 and a peak Mz of 0.1055·μ·Fz·a (Mz = μ Fz a z(1 − z)³, largest at z = 1/4). The code's numbers match that theory exactly, with the field `contact_patch_length` used as a. So the moment code reads the field as the half length, while `fcn_VD_tireGeometryFromSidewall` puts the full length in it. With the full length, theory gives a trail of 0.0145 m and a peak of 0.053 on this panel. Fy and Fx do not use the length. The friction estimators invert the same formula, so their estimate is unaffected, and Mz does not feed back into the motion. The linear and saturated linear curves use the same trail, so all three agree at zero slip.
3. **The vehicle models clip κ at ±1** (`fcn_VD_st5dofWheelSlips`, lines 114–115). In traction that is 50 % on this plot's scale, so the models never reach the right half of the longitudinal panel. That is fine for braking; whether traction needs more is a question for later.

## 4. The Magic Formula, in stages (from Lesson 26)

Source: Sean's lecture `Lesson_26_Tire Modeling 1_MagicTireModel_2026_04_13.pptx` (VDCore, read only, 2026-12-09 12:25 AM). **Slide numbers here are the file's**; Sean's spoken numbers are one lower (his "slide 16" is the file's slide 17). Sean asked that each intermediate stage be coded too, "as it could teach students more directly what the terms in the model actually do in terms of the curve's shape."

| Stage | Formula (Y is Fx, Fy or Mz; X is slip or slip angle) | File slide | What the new term does |
|---|---|---|---|
| 0. Sine | Y = D sin(B X) | 17 | D = peak; D·B = slip stiffness. Wrong at large slip: the curve goes back down to zero. |
| 1. Shape | Y = D sin(C arctan(B X)) | 18–19 | C sets how much of the sine is used: the value at large slip is D sin(Cπ/2). B·C·D = stiffness at zero slip. Typical C: 1.65 Fx, 1.30 Fy, 2.40 Mz. |
| 2. Curvature | Y = D sin(C arctan(B Φ)), Φ = (1 − E) X + (E/B) arctan(B X) | 20–22 | E bends the curve near the peak without changing the stiffness or the peak (E < 0, E = 0, 0 < E < 1 on slide 22). |
| 3. Shifts | Φ uses X + S_h; Y gets + S_v | 23–24 | Offsets from ply steer, conicity, rolling resistance. "In summary, here's the Magic Tire Model" (slide 24). |
| 4. Load (1987) | D = a1 Fz² + a2 Fz; side: BCD = a3 sin(a4 arctan(a5 Fz)); brake and Mz: BCD = (a3 Fz² + a4 Fz) e^(−a5 Fz); E = a6 Fz² + a7 Fz + a8; C constant; B = BCD/(CD) | 25–32 | Peak, stiffness and curvature change with load. |
| 5. Camber | extra shifts and a change in B | 33–35 | Later; VDClass has no camber yet. |

Plan for the code (to be agreed):
- One function per stage is clearest for students; or one function with `Stage=0..4`. Each stage reduces to the one before when its new coefficient is zero (E = 0, S_h = S_v = 0), and **that is a code test**.
- **Matching the other models** (Sean: "how to approximate the magic tire formula coefficients such that they exactly match the linear tire model"): D = μ·Fz and B·C·D = Cα give the same slope at zero slip and the same peak as the brush model. Then only C and E are free to shape the curve, and they can be tuned on the plot.
- **ISO signs:** the slides write Y against X without a convention. In VDClass, Fy = −Y(α) (the force opposes the slip angle) and Mz = +Y(α). That sign is set once, in the code, and checked by the plot's sign tests.
- Stage 4's coefficients a1–a8 (Fz in kN in the 1987 paper) are the dated part Sean does not trust ("I don't actually trust these slides because they're quite dated"). So the load-dependent stage follows a published version instead (section 5).

### 4.1 Stages 0–3, coded (W077, 2026-12-09)

`Functions/TireModels/fcn_VD_tireMagicFormula.m` gives the formula's Y at each slip, for `Stage=0`, 1, 2 or 3. It uses no sign convention; the caller sets ISO signs (Fy = −Y(α), Mz = +Y(α), Fx = +Y(κ)). It is the first file in a new `Functions/TireModels/` folder (W016 plans tire models there; a `git mv` if Sean prefers another place). Its test, `script_test_fcn_VD_tireMagicFormula.m`, PASS. The checks are code, not things to judge by eye:
- each stage gives the one before when its new terms are zero;
- the slope at zero is B·D (stage 0) or B·C·D (stages 1–3);
- the peak is D and the large-slip value D sin(Cπ/2);
- E keeps the slope and the peak and moves only where the peak falls (E < 0: earlier);
- the curve is odd without shifts, and the shifts move it by exactly Sh and Sv;
- fast mode gives the same values.

![Magic Formula stages 0 to 3 for the Prius front axle, each matched to the brush tire (green): lateral force over load (left), longitudinal force over load against percent slip (middle), aligning moment over load times patch length (right). Stage 0, the plain sine (dotted blue), rises with the right slope but turns back down; stages 1 to 3 level off at the sliding value D sin(C pi/2).](../Images/TireCurves_magicFormulaStages.png)

Matched as in section 4 (D = μ, B·C·D = the brush stiffness over the load, C from Lesson 26: 1.30 Fy, 1.65 Fx, 2.40 Mz; for Mz, D is the brush curve's peak). Stage 2 adds E = −1 (−0.5 for Mz), stage 3 small shifts: these are illustrations, not fitted values. What the figure shows:
1. **Stage 0** has the right slope and peak but falls back to zero at B·X = π (drawn only that far).
2. **Stage 1's lateral peak comes later than the brush tire's:** at 0.428 rad (past the plot's edge), while the brush tire is fully sliding by 0.359 rad (atan(3μFz/Cα)). With the slope and the peak fixed, C and E are what move it, which is the tuning Sean described.
3. **Past the peak, the Magic Formula falls to D sin(Cπ/2)** (0.89 lateral, 0.52 longitudinal), a sliding friction below the peak. The brush tire as coded has sliding friction equal to the peak (`friction_ratio` 1).
4. **The Mz curves change sign past their peak and go negative**, as Sean described (W067), while the brush moment falls to zero and stays there.

## 5. Published Magic Formula versions with load sensitivity

Sean (12:25 AM): "would ask Claude to point to published versions of the magic tire formula that allow vertical load sensitivity to be modeled."

1. **Pacejka, *Tire and Vehicle Dynamics*, 3rd ed. (Butterworth-Heinemann, 2012), chapter 4** (the Magic Formula), with **Appendix 3** by I. Besselink: a full parameter set for a real passenger-car tire. *Recommended as the reference to code against.* Load enters through the normalized load increment dfz = (Fz − Fz0)/Fz0 around a nominal load Fz0:
   - the friction coefficient: μy = pDy1 + pDy2·dfz (and μx likewise), so the peak is D = μ·Fz;
   - the cornering stiffness, as I remember the book's form (to check against it): Kyα = pKy1·Fz0·sin(2·arctan(Fz/(pKy2·Fz0))). It rises with load, then levels off.

   Appendix 3 gives "real-world values to use" (Sean), for a published tire rather than invented numbers.
2. **Besselink, Schmeitz and Pacejka (2010)**, "An improved Magic Formula/Swift tyre model that can handle inflation pressure changes", *Vehicle System Dynamics* 48(sup1), DOI 10.1080/00423111003748088. This is MF-Tyre 6.1, today's industry version (built on MF 5.2), which adds inflation pressure.
3. **Pacejka and Bakker (1992)**, "The Magic Formula tyre model", *Vehicle System Dynamics* 21(sup1), DOI 10.1080/00423119208969994. Version 3: the start of the dfz-style load terms.
4. **Bakker, Nyborg and Pacejka (1987)**, "Tyre modelling for use in vehicle dynamics studies", SAE 870421. The a1–a8 load polynomials of Lesson 26, stage 4. Kept for history.
5. **Bakker, Pacejka and Lidner (1989)**, "A new tire model with an application in vehicle dynamics studies", SAE 890087. The step between 4 and 3.

Checking (Sean: "The approach listed in section 4 is exactly what I teach"):
- reproduce a figure from the chosen source;
- the stage reductions;
- matching the brush and linear models at small slip and at the peak;
- odd symmetry with no shifts.

Not checked against MATLAB's own Magic Formula blocks: Sean noted their code may come from his own group, which would make that check circular.

### 5.1 The two load stages, coded (W077, D111, 2026-12-09)

> **Known wrong, to be fixed in W086 (B010, B011; found by Sean 2026-12-09 10:18 AM).** Each figure below pairs two different tires: the lateral curves from one source, the longitudinal from another. A real tire's peak longitudinal force is about 5 % (at most 10 %) above its peak lateral force (Sean); here it is 69 % above (1989 form) and 11–18 % above (MF 5.2). The functions compute each direction from whatever coefficients they are given, so they reproduce published curves correctly; the error is in presenting the pair as one tire. Also to come in W086: an aligning moment from both functions, as the lateral force times a pneumatic trail estimated from the contact patch, instead of no moment.

Both functions return B, C, D, E, Sh, Sv for a given normal force, to pass to `fcn_VD_tireMagicFormula(..., Stage=3)`. Their tests are code checks: each factor by hand, the nominal-load values, the stiffness peak, the E limiter, fast mode. Both PASS.

**1. The 1989 form**, `fcn_VD_tireMagicFormulaCoefficients1989(Fz, coefficients, kind)`.
- Kinds and sources:
  - "longitudinal", b0–b10, the racer.nl form;
  - "moment", c0–c17, the racer.nl form, with zero camber;
  - "lateral", a0–a8, the Lesson 26 stage-4 form. The racer page has no lateral formula ("More on this later...").
- Units are as published: Fz in kN inside, slip angle in degrees, slip in percent.

![The 1989 load form at 2, 4 and 6 kN: lateral force over load (left, an illustration coefficient set), longitudinal force over load (middle, Racer's example set from Genta's book). The three longitudinal curves lie on top of each other.](../Images/TireCurves_magicFormulaLoad1989.png)

- **Longitudinal:** Racer's example set, from Genta's book, a Ferrari with a peak friction of 1.69. It has no load terms (b1 = b3 = b5 = 0), so Fx/Fz is the same at every load and the three curves are one. The Racer page notes the same about it.
- **Lateral:** an **illustration set, not published values.** It is chosen so that at the Prius front wheel load (4.09 kN) the peak is μ = 1 and the stiffness is the Prius file's 10.2 per rad. The cornering coefficient falls with load: 13.2, 10.2 and 7.3 per rad at 2, 4 and 6 kN. No published a-set was found in a freely readable source; the slides' table, if they have one, is a picture.
- **Moment:** coded and tested by hand, but not drawn: there are no c-values to draw it with.

**2. The MF 5.2 form**, `fcn_VD_tireMagicFormulaCoefficientsMF52(Fz, tireParameters, kind)`.
- Kinds: "longitudinal" and "lateral". The equations follow the racer.nl page's MF 5.2 code, which agrees with TNO's slide for pure longitudinal slip.
- Pure slip only, zero camber, scaling factors 1. Parameters go by their MF-Tyre names (FNOMIN, PCX1, PDX1, …).
- The slip-sign terms PEX4 and PEY3 are refused for now.
- The MF 5.2 aligning moment is not coded yet. It has a different structure (a trail times Fy, plus a residual moment) and needs q-coefficients that no free source gives.

![The MF 5.2 load form at 2, 4 and 6 kN: lateral force over load (left, Racer's example extract), longitudinal force over load (middle, TNO's fitted set). The longitudinal peak falls as the load rises.](../Images/TireCurves_magicFormulaLoadMF52.png)

- **Longitudinal:** TNO's fitted set (FNOMIN 4000 N, PCX1 1.5676, PDX1 1.1887, PDX2 −0.0665, PEX1–3, PHX1–2, PKX1 21.13, PKX2 0.3673), as I read it from the presentation. PKX3, PVX1 and PVX2 are not given there and are zero here. The peak of Fx/Fz falls with load: 1.222, 1.189 and 1.155 at 2, 4 and 6 kN. That is the load sensitivity the 1989 example lacks.
- **Lateral:** the example extract on the racer page (PCY1 1.34, PDY1 1.04, PKY1 −25, PKY2 2.71). Its nominal load is not given; 4000 N is assumed (E). PKY1 is negative (the "adapted ISO" convention of MF-Tyre sets), so Y is Fy directly, already in VDClass's ISO sign.
- **For a real tire,** a full published set is the next step: Pacejka's Appendix 3, paywalled, so Sean would need to supply it (the test script's TO-DO). Reproducing one of its figures would then check the code against the source.

## 6. Parameters

- Everything uses the Prius (`Data/vehicleParameters_2013ToyotaPriusFour.mat`), as the rest of the repo does (Sean 12:19 AM).
- **Not in the parameter file yet:** pneumatic trail and the kingpin geometry (kingpin inclination, caster, scrub radius). Sean: "I don't think these specific parameters are even contained in the parameter definitions. which suggests that we want to eventually add these and put that in [...] the parameter entry code elsewhere in this same repo. But we can use some reasonable approximations to start." For now:
  - the trail comes from the brush model: a/3, with a half the patch length, so L/6 (section 6.1; B008, D119);
  - the kingpin geometry is not needed for the tire's own Mz. It matters for the steering moment, later.

  Adding them is W078.

### 6.1 Where the trail a/3 comes from

Sean (10:06 AM): "the assumption about the trail used to calculate the aligning moment [...] it comes from the brush model as patch length divided by 3 [...] a diagram of that meaning would be very helpful." And (10:28 AM): "codes are often shared and developed without clear documentation or diagrams. And unless we add diagrams and explanation to our own work, we're just continuing the same problem forward."

![The contact patch seen from the side of the force distribution, leading edge on the right. Left: at a slip angle near zero, the sideways force along the patch is a triangle, zero at the leading edge and largest at the trailing edge; its resultant acts a/3 behind the patch center, so the trail is a/3 = L/6, with L the full patch length and a = L/2. Right: at half of full sliding, the rear half of the patch slides and its force is capped by friction times the local pressure (a parabola); the resultant moves forward, and the trail shrinks to 0.07 a.](../Images/TireCurves_brushTrailDiagram.png)

The diagram is computed, not sketched: the brush model's force per unit length, with a parabolic pressure, in units where a = 1 and μFz = 1 (Claude's scratch script `claudeRun_W085_diagram.m`; to move into a repo plot function if the figure is kept, W085). Its right panel agrees with the moment formula the code uses: at half of full sliding, Mz/(Fy·a) = θ(1 − θ)³/(3θ − 3θ² + θ³) = 0.0625/0.875 = 0.071.

In words:
1. **The patch.** Call the patch's full length L, and a = L/2 its half length, measured from the patch's center. The leading edge is at +a, the trailing edge at −a.
2. **The deflection.** In the brush model, each bristle (a bit of tread) touches the road at the leading edge with no sideways deflection. With the wheel at slip angle α, the wheel carries the bristle's base sideways while its tip stays put on the road. So the deflection grows in a straight line along the patch, from zero at the leading edge to its largest value, 2a·tan α, at the trailing edge.
3. **The force.** Each bristle pushes with a force in proportion to its deflection. So at small slip, before any bristle slides, the sideways force along the patch is a triangle: zero at the front, largest at the back.
4. **The trail.** A triangle's centroid is one third of its base from its tall side. The triangle's base is the full length 2a, so the resultant force acts 2a/3 ahead of the trailing edge: a/3 behind the patch center. That offset is the pneumatic trail: t = a/3 = L/6.
5. **The moment.** The force acting behind the center turns the wheel back toward straight ahead: Mz = t × Fy, the self-aligning moment.
6. **Sliding.** As the slip grows, the bristles at the back reach the friction limit and slide first. The triangle's tall end is cut off, the centroid moves forward, and the trail shrinks. That is why the brush moment peaks (at 0.1055 μ Fz a) and falls to zero at full sliding.

**Why the confusion arose (B008):** the code's formula is written with a, the half length, as brush theory papers write it, but it read a straight from a field named `contact_patch_length`, which the builder filled, rightly, with the full length L. That doubled the trail and the moment. Now the field means what its name says, the full length, everywhere, and the four brush functions and the Simulink blocks halve it themselves, each with a comment saying why (D119).

**The patch-length estimate (W085, to check):** `fcn_VD_tireGeometryFromSidewall` estimates the patch area as load / inflation pressure, and the length as area / tread width. Sean expects this rough estimate to overpredict the length slightly, which would make the trail, and so the aligning moment, slightly too high. Claude's reading, to be checked against published patch measurements in W085:
- the direction agrees: trail and moment both scale with a, so a long estimate gives a large moment;
- the load / pressure area ignores the carcass's own stiffness. That stiffness carries part of the load, so the real area is usually smaller, and the estimate's length longer;
- but the width pulls the other way. The builder uses the full section width, 0.195 m (`TreadWidthFraction` 1, `fcn_VD_tireGeometryFromSidewall` lines 170–171), and a real patch is narrower than the section. Dividing by too wide a width makes the length come out short. So the two errors partly cancel, and which one wins for the Prius is for the published data to say.
- LuGre's physical parameters (bristle stiffness, damping, Stribeck speed) come later, with that model.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-23, Claude (W147): the friction limits are solid lines, light and dark grey; the pictures of the three models and of the Magic Formula stages redrawn (their curves keep the test scripts' own line styles, and use today's tire parameters, so sections 2, 2.1, 3 and 4's numbers for them were brought up to date: 8.0 per rad, was 10.20).
- 2026-12-09 10:35 AM (Claude): **B008 fixed again, the intended way (D119, replacing D115).** Sean, 10:26 AM: "The intended correction was to allow the user to actually enter the patch length as the total length of the contact patch. As the name implies. And have the brush moment code divided by 2. Not change the definition of length throughout the entire code set to meet the expectations of one minor function." That is option B of Q125 as written below; the 10:10 AM fix had applied option A. Now: the builder stores the full length again; 4 MATLAB functions and 13 Simulink `tp0` blocks (8 models, each saved back in its own release; originals backed up) use half of it. Tests: 21 MATLAB and MATLAB-vs-Simulink scripts PASS, and the 5 Simulink model tests PASS when run in the base workspace. Section 6.1 has its diagram.
- 2026-12-09 10:10 AM (Claude):
  - **Q125 → A (D115), answered by Sean 10:07 AM:** "Q125 (A) - the writeup on this, as just requested by Sean, is to clarify this question further and document the results. For now, let's use (A)." The question as written here: "The brush moment reads `contact_patch_length` as the half length, while the parameter builder fills it with the full length (section 3 item 2, B008). Which fix? A: the builder passes half the length (the field is documented as the half length a). One line in `fcn_VD_brushModelParameters`; Mz halves for builder-made vehicles; Simulink unchanged. B: the moment formula and the estimators use length/2: 4 MATLAB functions and 4 Simulink subsystems change, and the hand-built test vehicles' Mz halves. C: keep both as they are and document the factor." Applied as option A; replaced at 10:35 AM by D119 (above).
  - section 2.1, the saturated linear tire (W083); the template plot redrawn with three models (image renamed `TireCurves_threeModels.png`); section 6.1, the trail in words; the Magic Formula stages figure redrawn (its moment panel halved with B008).
- 2026-12-09, between 1:42 and 2:02 AM (Claude; the clock was read only at 2:02):
  - the two load stages coded (section 5.1); tests PASS;
  - Magic Formula stages 0–3 coded (section 4.1); test PASS;   - the moment panel is now Mz/(Fz × patch length) (D112), test PASS, figure redrawn. Drawing it showed B008 (section 3 item 2); Q125 opened.
- 2026-12-09 1:32 AM: answered (Sean, clickable):
  - **Q122 → C (D111):** both versions, as two load stages. Correction from reading the saved racer page (Claude, 1:37 AM): its coefficient set is the 1989 version ("Pacejka89"), not '94 as option A said. The decision stands as meant: the racer.nl form first, then MF 5.2/6.x. Question as asked: "Which Magic Formula version does the load stage (stage 4, section 4) follow? A: the "Pacejka '94" form on racer.nl (b0–b13, a0–a17, c0–c17; Fz in kN, degrees, percent); B: the MF-Tyre 5.2/6.x form (TNO; dfz = (Fz − Fz0)/Fz0, pCy1, pDy1, …); C (recommended): both, as two stages."
  - **Q123 → B (D112):** "How is the aligning-moment panel scaled? A: Mz/Fz in meters, as before; B: Mz/(Fz × patch length), no units."
  - **Q124 → A (D113):** "How can Claude read Sean's two references? A: Sean saves both into `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W077_refs\`; B: Claude codes from memory, marked (E)." Sean saved both at 1:36 AM; Claude read every page of each: neither is corrupted.
- 2026-12-09 1:30 AM (Claude): Q119 and Q120 had been written only here, never asked in the chat as clickable questions. Sean, 1:28 AM: "I'm looking for Q119 and Q120 in the history, but not finding them [...] Some links give 404 errors, some require payment (paywall)". They are replaced by Q122 and Q123, with new options built on Sean's two references, plus Q124 on how Claude can read those references. Sources rewritten: the 404 link (a copy of the 1992 paper) is removed, links that land on a paywall are marked, and Sean's two freely readable references are added.
- 2026-12-09 12:28 AM: first write (W076): template plot, linear and brush curves, the Magic Formula plan from Lesson 26, and the published sources (Claude).

## Sources
*The papers, the book and the presentation are all under copyright. VDClass codes their equations with a citation, the usual practice for methods. It copies no text, figures or tables from them. Published parameter values are used with their source named (this is Claude's understanding, not legal advice).*

**Freely readable (Sean, 2026-12-09 1:28 AM: "The refs I could find, and we need to cite these in the code"):**
- Racer (R. van Gaal), "Pacejka's Magic Formula" (the 1989 coefficient set, and MF 5.2 source code; page last updated 2014-04-17): http://www.racer.nl/reference/pacejka.htm. Its HTTPS certificate had expired when checked on 2026-12-09; it opens in a browser that accepts it.
- A. Schmeitz (TNO), "MF-Tyre/MF-Swift" presentation, 2013: https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf

**Behind a paywall, or a record of the paper only** (checked 2026-12-09):
- Pacejka, *Tire and Vehicle Dynamics*, 3rd ed., Butterworth-Heinemann, 2012 (book; Appendix 3 by I. Besselink).
- Besselink, Schmeitz and Pacejka (2010), *Vehicle System Dynamics* 48(sup1), DOI 10.1080/00423111003748088 (paywall).
- Pacejka and Bakker (1992), *Vehicle System Dynamics* 21(sup1), DOI 10.1080/00423119208969994 (paywall).
- Bakker, Nyborg and Pacejka (1987), SAE 870421 (abstract page loads: https://saemobilus.sae.org/papers/tyre-modelling-use-vehicle-dynamics-studies-870421; paper paywalled).
- Bakker, Pacejka and Lidner (1989), SAE 890087 (SAE paywall).

**Other:**
- Sean's lecture: `...\VDCore\Documents\Lesson 26 - Tire Modeling - Magic Tire Model\Lesson_26_Tire Modeling 1_MagicTireModel_2026_04_13.pptx`. Read only; its text and equation pictures are unpacked to `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W076_slides\` (not committed).
- MathWorks, "Tire-Road Interaction (Magic Formula)" block page: https://www.mathworks.com/help/sdl/ref/tireroadinteractionmagicformula.html. Used only to confirm the dfz notation; not a check of our code (Sean: MATLAB's code may come from his own group).
- J. Svendenius, *Tire Models for Use in Braking Applications*, licentiate thesis ISRN LUTFD2/TFRT--3232--SE, Lund Institute of Technology, November 2003 (the brush model; equations and pages in `fcn_VD_tireBrush`).
