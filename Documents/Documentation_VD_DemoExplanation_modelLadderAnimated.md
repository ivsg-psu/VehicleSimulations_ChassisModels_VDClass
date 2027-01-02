# Demo: the model ladder animated, five models on one winding road

*`DemoScripts/script_demo_VD_modelLadderAnimated.m` (menu: "The model ladder animated: all five models on one winding road, side by side"); it shows `fcn_VD_simulateModel` (one call for any model, here with one path-following driver and one speed plan for all), `fcn_VD_fillStandardReferencePath('ladderRoad')`, `fcn_VD_planSpeedFrictionLimited` and `fcn_VD_plotVehicleStickFigure`. A demo explanation (D114). The design and its decisions are in `Documentation_VDClass_DemoModelLadderAnimated.md`.*

**Status:** DRAFT 2, 2026-12-17, Sean Brennan (drafted with Claude, W070, W095, W128). Redone after Sean's two looks at the menu (D171 to D173; D178, MF19 to MF26).

## Review now
- **(Claude to user)** After MF19 to MF26: do the zone shading on panel 2, the comparison choices along the bottom of the drive, the zoom buttons in the top-right corner (the demo player's own since 2027-01-01), and the column of signs read as intended?

## How to run it
First run `script_demo_VD` from the repo root, then choose this demo from its menu, or type:
```matlab
script_demo_VD_modelLadderAnimated
```
To open it at the drive itself:
```matlab
demoStartPanel = 3; script_demo_VD_modelLadderAnimated
```
The drive is one panel of about 115 steps (0.4 s of driving each). The blue ticks on the progress bar mark where each zone of the road begins, where the camera climbs to the next pair of models. On the drive panel:
- **Camera on:** check boxes along the bottom of the plot, one per pair of neighboring models ("point mass vs kinematic bicycle" up to "st5dof vs dt7dof"), and "auto (follows the zones)". The ticked one is where the camera is; a choice works while paused too.
- **Zoom:** the small - and + buttons in the plot's top-right corner, where MATLAB's own axes toolbar would appear (that toolbar is taken off on the drive panel). Three presses of - (0.33x) show all five roads at once, also while paused; the scroll wheel works too, and the zoom is kept from frame to frame. Another panel starts at 1.0x again.

## Panel by panel
*(The numbers in the narration come from the run.)* Units: speeds in m/s, distances in m and steering in rad.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 8 | The goal; every model at the start, zoomed out, with the legend of the drawing | Green arrows drive, red brake, purple push sideways; 1 m of arrow is 1000 N. |
| 2 of 8 | The setup; the whole road and its five copies, the Danger Bend shaded grey and the Icy Downslope shaded blue | One road, copied 10 m apart, one copy per model, simplest at the bottom; four zones, the two special ones visible before the drive starts. |
| 3 of 8 | The drive | About 1 s of driving before the Danger Bend, a column of sharp-curve signs, from the right of the lowest road to the left of the highest, one in each gap between roads; before the Icy Downslope, slippery-road signs. Outlines with no fill ("would have slid here"), in the model's color, mark where a model with no grip limit asked more than the road's grip. |
| 4 of 8 | Summary: lateral acceleration and steering against the station, the whole road | The purple line is the grip the road has; vertical bars in a model's color mark crashes. |
| 5 of 8 | Focus 1, gentle bends | Nearly all the models agree. |
| 6 of 8 | Focus 2, tighter bends | The models with more degrees of freedom show higher lateral acceleration, more overshoot, and more steering. |
| 7 of 8 | Focus 3, the Danger Bend | Passable only by braking first; any crash here is named at its bar. |
| 8 of 8 | Focus 4, the Icy Downslope | No real vehicle can make it: st5dof and dt7dof slide off (about 852 m); the three models with no grip limit drive on beyond that station, ignoring the limits that turning on ice imposes, so they are clearly wrong. |

## The idea
Every model gets the same road, the same driver and the same speed plan; only the model changes, so any difference on screen comes from the model. The call, for one model, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
[roadPath, roadInfo] = fcn_VD_fillStandardReferencePath('ladderRoad', FigNum=-1);
driver = struct('Type', 'lookAheadPCurvature', 'ReferencePath', roadPath, 'Parameters', ...
    struct('LookAheadDistance', 15, 'MinLookAheadDistance', 4, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
st2dofRun = fcn_VD_simulateModel("st2dof", [0 0 0; 40 0 0], vehicleParameters, 20, ...
    SteeringController=driver, FigNum=-1);
```
`st2dofRun.TireForces`, `.SlipAngles` and `.SteeringAngles` are what the stick figure draws.

## The road: four zones
`fcn_VD_fillStandardReferencePath('ladderRoad')` (D163, D167) gives one road of about 914 m in four zones, each with its lesson:
1. **Gentle bends** (about 355 m): no tire near its grip, so every model drives them alike.
2. **Tighter bends** (about 273 m): the tire models turn in later and need more steering.
3. **The Danger Bend**: a 36 m radius bend that asks more than dry grip at 20 m/s; passable only by braking first. The speed plan (80% of dry grip, D168) does brake for it.
4. **The Icy Downslope**: ice (friction 0.15) on a 12° downgrade into a 20 m curve. On that slope even a fully braked car speeds up, so no driver could make the curve: a test of realism, not of the driver.

## The last panel
![The animated ladder's last panel, Focus 4 on the Icy Downslope: lateral acceleration and steering against the station; st5dof and dt7dof crash at about 852 m while the three models with no grip limit drive on past the grip line](../Images/DemoExplanation_modelLadderAnimated_lastPanel.png)

## Design questions and choices
1. **Why one road copied, not five different roads?** Copies moved straight sideways have the same shape and length, so the models stay level with each other. Roads offset along the road's normal would be longer on the outside of every bend.
2. **Why two roads in view, the camera climbing?** At a view about 15 m wide (D145) the cars and their arrows can be seen; two roads fit in it. At each new zone the camera climbs one road, so each zone shows the two models it is about. Zooming out shows all five at once, with smaller cars.
3. **Why one speed plan for all?** A plan made for dry grip (D168, W116) is the same input for every model; st5dof and dt7dof reach it through a speed controller (wheel torque), the others take it as their speed.
4. **Why does the point mass's body not turn?** A point mass has no heading of its own (W072, D148); it is drawn along its direction of travel.
5. **Why draw angles 3 times larger?** At 20 m/s the slip angles are a degree or two: drawn true, the gap between a wheel and its direction of travel cannot be seen (D142).
6. **Why the names Danger Bend and Icy Downslope everywhere?** One name per place, in the plots, the signs and the narration (MF20), so a reader never wonders whether two words mean one place.

**Left out on purpose:**
- **ABS:** braking hard on a wet stretch, with and without ABS, is its own demo (card #43), once the ABS controller exists.
- **Grade for the models without forces:** the point mass and the kinematic bicycle cannot feel the downgrade; only st5dof and dt7dof have a grade term (W115).

## Try this
- Set `roadsInView = 3;` in the script's settings: three roads in view, smaller cars.
- Set `speedChoice = "constant";`: every model holds 20 m/s, and the Danger Bend catches the grip-limited ones too.
- Set `roadSeed = 2;`: another road, with other bends.

## Where it is tested
`script_test_fcn_VD_simulateModel` (TEST 20008: every model follows a lane change with one driver; TEST 20011: the icy slope), `script_test_fcn_VD_fillStandardReferencePath` (the road's shape and zones), `script_test_fcn_VD_plotVehicleStickFigure`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (its check C3 expects a "Press the x" closing line, which this demo no longer has, MF26), and `scratch\claudeRun_MF19_ladderCheck.m` (the signs, the zoom-out showing all five, the comparison choices).

## Plan
1. ~~The road and one driver for every model (W095).~~ 2026-12-17.
2. ~~The demo (W070).~~ 2026-12-17.
3. ~~Sean's menu reviews (D171, D178).~~ MF3 to MF6 and MF19 to MF26 done 2026-12-17.
4. Sean's next look.

## Tests for the user
(none: the look is judged in the menu)

## Open questions

### Question list
(none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the drive's panel. The picture is redrawn; no result has changed.
- 2026-12-17, Claude (W070, W095, unattended, D157): first write.
- 2026-12-17, Claude (W128, D176): "How to run it" and "Panel by panel" redone for the 8 panels after Sean's menu review (MF3 to MF6).
- 2026-12-17, Claude (W128, D178): the whole file redone for the current demo (the ladder road, two roads in view, the speed plan) and MF19 to MF26. Q181 (the view's size against the number of roads in view) closed: the setting `roadsInView = 2` came from Sean's 3:36 AM look, and zoom out now reaches all five roads (Claude's reading of the record; Sean may reopen it).
- 2026-12-23, Claude (W147, W148): solid lines only, told apart by color and width; the picture redrawn; "lag" kept for a pure delay.
- 2027-01-01, Claude (W189): the zoom buttons are the demo player's own (`AnimationControls`), no longer a strip this demo drew. Checked hidden with `scratch\claudeRun_W189_ladderCheck.m`, which replaces `claudeRun_MF19_ladderCheck.m` for the zoom and the comparison choices.

## Sources
- `DemoScripts/script_demo_VD_modelLadderAnimated.m`; the hidden runs `scratch\claudeRun_W109_panelCheck.m` and `scratch\claudeRun_MF19_ladderCheck.m` (2026-12-17).
