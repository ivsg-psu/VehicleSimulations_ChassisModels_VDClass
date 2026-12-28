# Demo: a quarter-car on its spring, moved by the road

*`DemoScripts/script_demo_VD_quarterCar.m` (menu: "A quarter-car on its spring and damper, moved up and down by the road"); it shows `fcn_VD_suspensionQuarterCarRigidTire` and draws the spring with `fcn_VD_plotSpringPoints` (W178, W180, D318, D320). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The suspension models this leads to are planned in `Documentation_VDClass_SuspensionModels.md`.*

**Status:** 2026-12-28, Sean Brennan (drafted with Claude); waiting for Sean's look (T022b).

## Review now
1. T022b: do the box, the spring and the rigid tire read well together, and is the body's motion believable?

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_quarterCar
```
To open it at panel 2:
```matlab
demoStartPanel = 2; script_demo_VD_quarterCar
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 2 | The parts at rest: a box, a quarter of the car's body, on a spring from the tire's center; the rigid tire; and the point where the road acts | The damper is in the motion but is not drawn |
| 2 of 2, 121 steps | The quarter-car drives along a random road at 10 m/s for 12 s. Above: the side view, moving with the tire. Below: the changes of road height (the tire's too), body height and spring length, all in cm | The spring gets about 6 cm shorter and longer; the two blue marks on the progress bar jump to those moments. On long waves the body rides along with the road and the spring hardly changes; on shorter ones the body overshoots the road |

![Panel 2 where the spring is shortest: the black tire sits on the gray road in a dip, the orange box above it has sunk, and the blue spring between them is compressed; below, the curves of road height, body height and spring length up to that moment.](../Images/DemoExplanation_QuarterCar_shortest.png)

## The idea
Both ends of the spring move: the lower one with the tire, which is rigid and so moves exactly as the road does (`zr`), the upper one with the body (`z`). Both heights are measured from rest, so the weight cancels out:

    body mass x body acceleration = spring rate x (zr - z) + damper rate x (their speeds)

As a student would type it:
```matlab
roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));   % the road's height, and its rate of change
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, (0:0.01:5)', FigNum=1);
springPoints = fcn_VD_plotSpringPoints(results.SpringElongations(100));   % the spring to draw at that moment
```

## Design questions and choices
1. **Where do 306 kg come from?** A quarter of the 2013 Prius' sprung mass, about 1225 kg (Sean, D320). The 1225 kg is an estimate: Toyota publishes no split. A front corner of the real car carries more than this average, a rear one less.
2. **What are the spring and the damper?** They follow from the mass, a natural frequency of 1.5 Hz and a damping ratio of 0.45 (Sean, D320): 27.2 kN/m and 2.6 kN s/m. Under its weight alone, the spring is 11 cm shorter than when free.
3. **Does the mass change the motion?** No. With the frequency and the damping ratio given, the spring and damper grow with the mass, and the motion stays the same; a test checks it. The forces do grow.
4. **Why does the tire's mass not appear?** The tire is rigid and stays on the road, so the road alone sets its motion. Its mass would only change the road's push.
5. **Why does the road act at one point only?** Asked for by Sean (D318): the tire's roundness is left out for now.
6. **Why is the road a sum of sine waves?** It is smooth, it never repeats in an obvious way, and its slope is known exactly, which the damper needs. The mix of waves is not fitted to a measured road.

**Left out on purpose:**
- **The damper's drawing** (Sean, D318: later, or not at all).
- **The tire's own spring and mass:** later models of the family, to be compared with this one (D320, W155).
- **Lift-off.** The model keeps the tire on the road, even where the road would have to pull. On this road it never has to: with a wheel of 20 to 42 kg, the road's push stays above 1000 N, and a test checks that it stays above 0.

## Try this
- Set `dampingRatio = 0.1;`: the body keeps bouncing after each wave, and the spring changes twice as much. The suspension would then at moments pull the tire up, so a real tire might leave the road.
- Set `naturalFrequency = 5;`: the body follows the road closely and the spring hardly moves.

## Where it is tested
The model: `script_test_fcn_VD_suspensionQuarterCarRigidTire` (against the textbook's free swing and steady sine response). The road: `script_test_fcn_VD_roadSurfaceRandomHeight`. The spring's points: `script_test_fcn_VD_plotSpringPoints`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20028. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-28, Claude: the mass is a quarter of the body, above a rigid tire (D320); before, it was a 20 kg wheel. The file, the demo and the model were renamed with it. T022 (the 20 kg wheel): "The animation is a good start", with this change asked for.
- 2026-12-27, Claude: first write (W180).
