# Demo: the last chance to avoid an obstacle in the lane, at every speed

*`DemoScripts/script_demo_VD_lastChance.m` (menu: "The last chance to avoid an obstacle in the lane, at every speed"); it shows `fcn_VD_maneuverEnvelopesCapability`, `fcn_VD_maneuverEnvelopesPrimitives`, `fcn_VD_maneuverEnvelopesSimulate` and `fcn_VD_maneuverEnvelopesPointOfNoReturn` (W042, D059). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. It is step 8 of the maneuver-envelope demo on its own; that demo's explanation, `Documentation_VD_DemoExplanation_maneuverEnvelopes.md`, builds up the envelopes and the point of no return step by step.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** The crossing speeds, printed to the Command Window before, are now told in panel 6 and marked with circles. Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_lastChance
```
To open it at a panel, for example where the curves cross:
```matlab
demoStartPanel = 6; script_demo_VD_lastChance
```
It opens at once, from stored results (`demoRecompute = true` first runs everything again). The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
A car (2013 Prius) drives straight at a 10 in (0.254 m) cube in its lane. Each curve is the gap from the front bumper to the cube at the **point of no return**, against speed (4 to 81 mph); blue is a dry road, orange a wet one. Units: speeds in mph and distances in m, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal, empty axes | The question: how close can the car get before nothing the driver does will miss the cube? |
| 2 of 7 | The setup | 18 speeds, two surfaces; for each, the maneuver envelope (41 steering commands over 3 s). |
| 3 of 7 | Braking only (light) | It grows with the square of speed, the stopping distance: at 81 mph about 88 m dry and 147 m wet. |
| 4 of 7 | Steering only (dark) added | It grows about in proportion to speed; at low speed it is the worse choice (about 4 m even at walking pace: the room to swing the car's corner past the cube). |
| 5 of 7 | Either (wide) added | The last chance is whichever still works: the smaller of the two at each speed. |
| 6 of 7 | Where the curves cross (circles) | Steering beats braking from about 27 mph dry, 18 mph wet. |
| 7 of 7 | Summary | At 81 mph the driver must act at least about 19 m (dry) or 24 m (wet) before the cube, and only steering still works there. Braking alone needs about 88 m (dry) or 147 m (wet). Each point names the panel that shows it. |

## The idea
For each speed, the envelope of everything the car can still do is simulated once, and the point of no return is the last place along the path where some maneuver in it still misses the cube. One speed on a dry road, as a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
mu = fcn_VD_roadFrictionCoefficient("dry");
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 20, FrictionCoefficient=mu, FigNum=-1);
times = (0:0.01:3)';
primitives = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=41, FigNum=-1);
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, primitives, FigNum=-1);
noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cube, ...
    FrictionCoefficient=mu, VehicleParameters=vehicleParameters, FigNum=-1);   % noReturn.StationEither, ...
```
(`pathPoses` is the straight path to the cube, `[X Y yaw]` rows; `cube` its corners.)

## The last panel
![The last chance to avoid a 10 in cube in the lane, 2013 Prius: the gap from the front bumper at the point of no return against speed, for braking only (light), steering only (dark) and either (wide), on a dry (blue) and a wet (orange) road, with circles where steering starts to beat braking.](../Images/DemoExplanation_lastChance_lastPanel.png)

**What to take away:** above about 20 to 30 mph, steering, not braking, is the last chance, and on a wet road the crossing comes sooner. A driver (or an automated system) that only brakes has to see the obstacle much earlier.

## Design questions and choices
1. **Why a 10 in cube?** A small object in the lane, the kind a driver sees late; small enough that steering past it needs only a little sideways room (W042, D059).
2. **Why the gap from the front bumper, not from the CG?** It is the distance a driver would see. The envelope demo's step 7 gives the CG version.
3. **Why dry and wet only?** Two surfaces show the trend; the speeds and surfaces are in the demo's EDIT HERE block (`speedsLastChance`, `surfaces`), so others are one edit away.
4. **Why 41 primitives here (21 in the envelope demo)?** A finer set of steering commands gives a smoother "steering only" curve; the speed is still fine.
5. **Why one curve kind per panel?** Braking, steering and either each have their own reason for their shape; adding them one at a time lets each be explained before the next covers it.

**Left out on purpose:**
- **Reaction time:** the gap is where the driver must *act*, not where they must *see*; adding a reaction time moves every curve up by speed × time.
- **Combined braking and steering:** "either" is the better of the two, not a blend.

## Try this
- Add `"snow"` to `surfaces` (and a third color to `sceneData.SurfaceColors`): the braking curve climbs further still.
- Set `speedsLastChance = 2:1:20;` to look closely at where the curves cross.

## Where it is tested
The envelope functions: `script_test_fcn_VD_maneuverEnvelopesCapability`, `..._Primitives`, `..._Simulate`, `..._PointOfNoReturn`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo (W042).~~ Done 2026-12-05.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Give the figure a name.~~ Done by W106 (2026-12-12), and now by the navigator.
4. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
- **T045** Do the panel numbers in the text, and the units, read well? This demo is the sample for all the others.

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, the axes' units are in square brackets, and the summary names the panels. The picture is redrawn; no result has changed.
- 2026-12-23, Claude (L041): opens at once, from stored results.
- 2026-12-11, Claude: first write (W082, D114), from the demo's printed summary and its figure.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; panel table, how to run it, the idea, try this; the crossing speeds marked on the plot instead of printed; the picture is the new last panel, `..._lastPanel.png` (L024). The highway numbers are now given at the top speed, 81 mph (19 m dry, 24 m wet); the old text's 13 m and 17 m came from a lower speed.
- 2026-12-23, Claude (W147): solid lines only, told apart by shade and width; the picture redrawn.

## Sources
- `DemoScripts/script_demo_VD_lastChance.m` and its panels (hidden run, 2026-12-17).
