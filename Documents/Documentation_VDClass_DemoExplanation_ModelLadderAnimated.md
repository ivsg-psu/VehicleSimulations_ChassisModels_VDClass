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
The drive is one panel of about 420 steps (0.1 s of driving each). The blue ticks on the progress bar mark the moments the camera arrives on each model's road; a click near one lands on it.

## Panel by panel
| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4 | The goal; the whole road and its five copies | One road, copied 8 m apart, one copy per model, simplest at the bottom. |
| 2 of 4 | The setup: every model at the start, zoomed out, with the legend of the drawing | Green arrows drive, red brake, purple push sideways; 1 m of arrow is 1000 N. |
| 3 of 4 | The drive | The camera rests on each road, then climbs to the next. The kinematic models' wheels point exactly where they go; st2dof's tires slip and push sideways (purple only); st5dof's tires also drive (green) to hold the speed; dt7dof's four tires each carry their own load, so the outer wheels push harder in a bend. |
| 4 of 4 | Summary: each model's steering along the road | The tire models need more steering for the same bend: about 2.4° for the kinematic models, 3.5° for st2dof, 4.4° and 5.5° for st5dof and dt7dof at the tightest bends. |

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

## Sources
- `DemoScripts/script_demo_VD_modelLadderAnimated.m` and the preview run `scratch\claudeRun_W095_ladderPreview.m` (2026-12-17).
