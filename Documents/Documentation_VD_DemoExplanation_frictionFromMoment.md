# Demo: reading the road's friction from a tire's aligning moment

*`DemoScripts/script_demo_VD_frictionFromMoment.m` (menu: "Reading the road's friction from a tire's aligning moment"); it shows `fcn_VD_tireBrushFrictionFromMoment` without and with its input `wheel_slip`, which gives the answer with it (W142). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The estimator's limits are in `Documentation_VDClass_TireAnchors.md`, section 6.9.*

**Status:** 2026-12-22, Sean Brennan (drafted with Claude). Approved by Sean (Q349 A, Q355 A; D272, D276).

## Review now
(none)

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
Units: moments in N-m, speeds in m/s, times in s, and angles in rad and deg, as in the figure; friction and wheel slip are ratios, without a unit.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 3, steps 1 to 3 | One front tire of the Prius: its moment against slip angle on three roads; then the moment each friction would give at one slip angle, coasting and with 2.5% braking slip | Read backward, from moment to friction. Braking moves the curve: the same moment read off the coasting curve says 1.32, off the right one 0.90. |
| 2 of 3, steps 1 to 3 | dt7dof turns at 20 m/s and from 3 s also brakes (about 0.4 g). The friction read at the front left tire, ignoring the wheel slip, then told it; then with the moment measured 5% wrong | Ignoring the slip: right while cornering, above 3 at the end (off the plot). Told the slip: on the true 0.9. A 5% measuring error reads 0.68 to 1.79 at the end, where the slip angle has become small. |
| 3 of 3, steps 1 to 3 | A map: steering angle against road friction, the car cornering steadily at 20 m/s, not braking. Which area reads the friction well when the moment is measured with an error of 5% plus 0.5 N-m | Too little steering (left): the moment is nearly the same on every road. The tire slides (lower right): the moment is gone; the tire's slip tells more there. Between them it works: from 2.5&deg; on a dry road, 1.8&deg; on a wet one, 1.2 to 5.2&deg; on snow. |

## The idea
```matlab
% slip angles, loads, moments and wheel slips: one row per wheel, FL RL RR FR
friction = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoments, wheelSlips, tires);
```
Leave `wheelSlips` out and the estimator assumes none, as in the paper it comes from.

## The last panel
![The friction demo's last panel: a map of steering angle against road friction. A large green area in the middle is marked "works"; a strip at the left is marked "too little steering", and an area at the lower right "the tire slides: use its slip instead".](../Images/DemoExplanation_frictionFromMoment_lastPanel.png)

**What to take away:** the moment can tell the friction while braking, if the wheel slip is known and the car corners firmly without sliding.

## Design questions and choices
1. **Where do the "measured" moments come from?** From the same brush tire model the estimator turns around. So the perfect reading in panel 2 checks the calculation, not the method on a real tire. That is why step 3 adds a measuring error.
2. **Which way is the old reading wrong?** Too high for this car, whose tires are, as normal, stiffer lengthwise than sideways.
3. **Who tells the estimator the wheel slip?** Here the simulation. A real car must estimate it from its sensors (W140).
4. **Why a map at the end?** The first version ended with three cases where the method fails, which made the whole method look poor (Sean, D275). The map shows both: where to use it and where not.
5. **What does the map assume?** This car, 20 m/s, no braking, and a sensor error of 5% plus 0.5 N-m. The error is an assumption, not a measured one: a better sensor moves the red and yellow borders to the left. Green is read within 20%, yellow within 50%.
6. **Two answers for one moment?** Only for a tire stiffer sideways than lengthwise, which normal tires are not (lengthwise is about twice as stiff), so the demo leaves it out (Sean, D275).

**Left out on purpose:** the five Simulink models with the same estimator; only their tests check them (for example TEST case 20003 of `script_test_mdl_VD_dt7dofModelWithSteeringControl`).

## Tests for the user
1. Is the point of panel 1, that braking moves the curve, clear without knowing the tire model?
2. Is panel 2's step 3 (the 5% measuring error) worth showing, or a distraction?
3. Is the map clear without the narration?

## Where it is tested
The function: `script_test_fcn_VD_tireBrushFrictionFromMoment`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20023. Its panels: Claude's hidden panel check (PASS 2026-12-22, 3 panels, 9 steps).

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and ratios no longer carry "[-]". The picture is redrawn; no result has changed.
- 2026-12-22, Claude: first version (Q345 A, D270).
- 2026-12-22, Claude (W151, D272): new panel 3, the estimator in Simulink.
- 2026-12-22, Claude (D275): the Simulink panel and the three failure cases taken out; the map in their place; results stored, so the demo starts at once.
