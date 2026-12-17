# Demo: the model ladder animated, five models on one winding road

*`DemoScripts/script_demo_VD_modelLadderAnimated.m` (menu: "The model ladder animated"); it shows `fcn_VD_simulateModel` (one call for any model, here with one path-following driver for all), `fcn_VD_fillStandardReferencePath('windingRoad')` and `fcn_VD_plotVehicleStickFigure`. A demo explanation (D114). The design and its decisions are in `Documentation_VDClass_DemoModelLadderAnimated.md`.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W070, W095). Built unattended; the look waits for Sean (Q181: how many roads the view shows).

## Review now
- **(Claude to user)** Q181: at the 15 m view of D145, in the demo's wide plot box, the view holds one road and slivers of its neighbours; D147 expected up to three models in view. The view width and road spacing are the first two settings of the script.

## How to run it
First run `script_demo_VD` from the repo root, then choose the demo from its menu, or type:
```matlab
script_demo_VD_modelLadderAnimated
```
To open it at the drive itself:
```matlab
demoStartPanel = 3; script_demo_VD_modelLadderAnimated
```
The drive is one panel of about 115 steps (0.4 s of driving each). The blue ticks on the progress bar mark where each zone of the road begins, where the camera climbs to the next pair of models; a click near one lands on it. The buttons under the drive ("1&2" to "4&5") jump the camera to two neighboring models, also while paused; "auto" gives it back to the zones.

## Panel by panel
*(Redone 2026-12-17 after Sean's menu review, D171; the numbers in the narration come from the run.)*

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal; every model at the start, zoomed out, with the legend of the drawing | Green arrows drive, red brake, purple push sideways; 1 m of arrow is 1000 N. |
| 2 of 8 | The setup; the whole road and its five copies | One road, copied 10 m apart, one copy per model, simplest at the bottom; four zones. |
| 3 of 8 | The drive | A sharp-curve sign where the danger bend begins, a slippery-road sign where the ice begins, beside the bottom and top roads in view. Dashed outlines ("would have slid here") mark where a model with no grip limit asked more than the road's grip. |
| 4 of 8 | Summary: lateral acceleration and steering against the station, the whole road | The dashed line is the grip the road has; dotted bars mark crashes. |
| 5 of 8 | Focus 1, gentle bends | Nearly all the models agree. |
| 6 of 8 | Focus 2, tighter bends | The models with more degrees of freedom show higher lateral acceleration, more overshoot, and more steering. |
| 7 of 8 | Focus 3, the danger bend | Passable only by braking first; any crash here is named at its bar. |
| 8 of 8 | Focus 4, the ice | No real vehicle can make it: st5dof and dt7dof slide off; the three models with no grip limit pass through, which is wrong. |

## The idea
Every model gets the same road and the same driver; only the model changes, so any difference on screen comes from the model. The call, for one model, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
[roadPath, roadInfo] = fcn_VD_fillStandardReferencePath('windingRoad', FigNum=-1);
driver = struct('Type', 'lookAheadP', 'ReferencePath', roadPath, 'Parameters', ...
    struct('LookAheadDistance', 15, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
st2dofRun = fcn_VD_simulateModel("st2dof", [0 0; 40 0], vehicleParameters, 20, ...
    SteeringController=driver, FigNum=-1);
```
`st2dofRun.TireForces`, `.SlipAngles` and `.SteeringAngles` are what the stick figure draws.

## The last panel
![The animated ladder's last panel: the road-wheel steering of the five models along the winding road; the tire models steer more than the kinematic ones for the same bends.](../Images/DemoExplanation_ModelLadderAnimated_lastPanel.png)

## Design questions and choices
1. **Why one road copied, not five different roads?** Copies moved straight sideways have the same shape and length, so the models stay level with each other. Roads offset along the road's normal would be longer on the outside of every bend.
2. **Why does the road's heading stay within 35°?** So copies 8 m apart never come closer than 6.5 m: a 12 ft road and a strip of trees always fit between them.
3. **Why hold st5dof's and dt7dof's speed?** Cornering scrubs speed off real tires; without a speed controller the two upper models fell 25 m behind the others in 40 s, out of the 15 m view. With a stiff hold (0.25 s) they end about 6 m behind.
4. **Why does the point mass's body not turn?** A point mass has no heading of its own (W072, D148); it is drawn along its direction of travel.
5. **Why draw angles 3 times larger?** At 20 m/s the slip angles are a degree or two: drawn true, the gap between a wheel and its direction of travel cannot be seen (D142).

**Left out on purpose:**
- **The ladder at the limit:** the bends ask at most about 7 m/s², below the tires' grip; past it the dynamic models would slide while the kinematic ones cannot.
- **Braking:** the speed is held; braking and swerving are in the brake-and-swerve demo.

## Try this
- Set `viewWidth = 30;` in the script's settings: more roads in view, smaller cars.
- Set `roadSeed = 2;`: another road, with other bends.

## Where it is tested
`script_test_fcn_VD_simulateModel` (TEST 20008: every model follows a lane change with one driver, speed held), `script_test_fcn_VD_fillStandardReferencePath` (TEST 20011: the road's shape), `script_test_fcn_VD_plotVehicleStickFigure`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Plan
1. ~~The road and one driver for every model (W095).~~ 2026-12-17.
2. ~~The demo (W070).~~ Draft 2026-12-17.
3. Sean's look (Q181), then the GIF for the README (G1).

## Tests for the user
(none: the look is judged in the overnight review sheet)

## Open questions

### Question list
- Q181 (2026-12-17): the view's size against the number of roads in view; see "Review now".

## Change log
- 2026-12-17, Claude (W070, W095, unattended, D157): first write.
- 2026-12-17, Claude (W128, D176): "How to run it" and "Panel by panel" redone for the 8 panels after Sean's menu review (MF3 to MF6). The rest of this file still describes the first version (8 m spacing, the winding road, speed held) and needs a pass of its own.

## Sources
- `DemoScripts/script_demo_VD_modelLadderAnimated.m` and the preview run `scratch\claudeRun_W095_ladderPreview.m` (2026-12-17).
