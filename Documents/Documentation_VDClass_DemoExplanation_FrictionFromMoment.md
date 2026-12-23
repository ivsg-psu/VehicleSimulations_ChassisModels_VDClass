# Demo: reading the road's friction from a tire's aligning moment

*`DemoScripts/script_demo_VD_frictionFromMoment.m` (menu: "Reading the road's friction from a tire's aligning moment"); it shows `fcn_VD_dt7dofEstimateFrictionCoefficient` without and with its input `wheel_slip`, and `fcn_VD_tireBrushFrictionFromMoment`, which gives the answer with it (W142). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The estimator's limits are in `Documentation_VDClass_TireAnchors.md`, section 6.9.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude). Approved by Sean with three panels (Q349 A, D272); the Simulink panel (3) was added after that (W151): **waiting for Sean's review of it** (no merge before it, D269).

## Review now
- Panel 3, the same estimator inside a Simulink model.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_frictionFromMoment
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_frictionFromMoment
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4, steps 1 to 3 | One front tire of the Prius: its moment against slip angle on three roads; then the moment each friction would give at one slip angle, coasting and with 2.5% braking slip | Read backward, from moment to friction. Braking moves the curve: the same moment read off the coasting curve says 1.32, off the right one 0.90. |
| 2 of 4, steps 1 to 3 | dt7dof turns at 20 m/s and from 3 s also brakes (about 0.4 g). The friction read at the front left tire, ignoring the wheel slip, then told it; then with the moment measured 5% wrong | Ignoring the slip: right while cornering, above 3 at the end (off the plot). Told the slip: on the true 0.9. A 5% measuring error reads 0.68 to 1.79 at the end, where the slip angle has become small. |
| 3 of 4, steps 1 and 2 | The estimator inside the Simulink model `mdl_VD_dt7dofModelFriction`, on the car that model was built with, braking through one bend (left out without Simulink) | Ignoring the wheel slip reads too low here (about 0.75), where panel 2 read too high; told the slip, 0.90. |
| 4 of 4, steps 1 to 3 | The three cases where the moment cannot tell: straight ahead; the whole patch sliding; a tire stiffer sideways than lengthwise, braking hard | The estimator answers NaN; an upper bound; the smaller of two frictions, with a flag (it says 0.64, the truth is 0.9). |

## The idea
```matlab
% slip angles, loads, moments and wheel slips: one row per wheel, FL RL RR FR
friction = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoments, tires, wheelSlips);
```
Leave `wheelSlips` out and the estimator assumes none, as in the paper it comes from.

## The last panel
![The friction demo's last panel: the aligning moment against friction for a tire stiffer sideways than lengthwise, braking hard. The curve dips below zero, so one measured moment fits two frictions, 0.64 and 0.9.](../Images/DemoExplanation_FrictionFromMoment_lastPanel.png)

**What to take away:** the moment can tell the friction while braking, if the wheel slip is known, the tire is cornering, and the moment is measured well.

## Design questions and choices
1. **Where do the "measured" moments come from?** From the same brush tire model the estimator turns around. So the perfect reading in panel 2 checks the calculation, not the method on a real tire. That is why step 3 adds a measuring error.
2. **Why does the old reading go up here, when the Simulink models read too low?** The direction depends on the tire: the Prius's tires are stiffer lengthwise than sideways, those of the Simulink models' car the other way around.
3. **Who tells the estimator the wheel slip?** Here the simulation. A real car must estimate it from its sensors (W140).

**Left out on purpose:** the other four Simulink models with the same estimator block; their tests check them (for example TEST case 20003 of `script_test_mdl_VD_dt7dofModelWithSteeringControl`).

## Tests for the user
1. Is the point of panel 1, that braking moves the curve, clear without knowing the tire model?
2. Is panel 2's step 3 (the 5% measuring error) worth showing, or a distraction?
3. Are the last panel's three cases in a sensible order?

## Where it is tested
The function: `script_test_fcn_VD_tireBrushFrictionFromMoment`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20023. Its panels: Claude's hidden panel check (PASS 2026-12-22, 4 panels, 11 steps).

## Change log
- 2026-12-22, Claude: first version (Q345 A, D270).
- 2026-12-22, Claude (W151, D272): new panel 3, the estimator in Simulink.
