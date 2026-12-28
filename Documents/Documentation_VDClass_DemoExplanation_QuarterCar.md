# Demo: a quarter-car on its spring, moved by the road

*`DemoScripts/script_demo_VD_quarterCar.m` (menu: "A quarter-car on its spring and damper, moved up and down by the road"); it shows `fcn_VD_suspensionQuarterCarRigidTire` and draws the spring with `fcn_VD_plotSpringPoints` and the damper with `fcn_VD_plotDamperPoints` (W178, W180 to W182, D318, D320, D321). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The suspension models this leads to are planned in `Documentation_VDClass_SuspensionModels.md`.*

**Status:** 2026-12-28, Sean Brennan (drafted with Claude). Panels 2 and 3 are approved as drawn before the damper came in (T022b); the damper and panels 1 and 4 wait for Sean's look (T023).

## Review now
1. Q413 and Q414: which damper style, and which position, should be the default (panel 1)?
2. T023: is the damper's sliding easy to see, and is it clear in panel 4 when and why the tire lifts off?

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_quarterCar
```
To open it at panel 4:
```matlab
demoStartPanel = 4; script_demo_VD_quarterCar
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 4, a short animation | The ways to draw the damper (the "shock") with the spring: two styles (rows) in three positions (columns), all moving together by 10 cm up and down | The damper's lower part stands on the tire and its upper part hangs from the body; neither changes its length, one slides in the other |
| 2 of 4 | The parts at rest: a box, a quarter of the car's body, on a spring and a damper from the tire's center; the rigid tire; and the point where the road acts | The rest of the demo uses one style and one position, set at the top of the script |
| 3 of 4 | The quarter-car drives along a random road at 10 m/s for 12 s. Above: the side view, moving with the tire. Below: the changes of road height (the tire's too), body height and spring length, all in cm | The spring gets about 6 cm shorter and longer; the two blue marks on the progress bar jump to those moments. On long waves the body rides along with the road and the spring hardly changes; on shorter ones the body overshoots the road |
| 4 of 4, at half speed | The same drive over bumps as high, but half as long. Below: the road's push on the tire, red where it is below 0 | Four times in 12 s the road would have to pull to keep the tire down: there a real tire lifts off. The blue marks jump to those moments. The spring is then longer than at rest: the body is being thrown up and pulls the tire with it |

![Panel 1: six small quarter-cars, all with the spring stretched. Top row: the damper as a dark green rod in a light green tube, inside the spring, to its right, and with the pair centered. Bottom row: the same with a T-shaped piston in an open box, drawn as lines.](../Images/DemoExplanation_QuarterCar_damperLooks.png)

![Panel 3 where the spring is shortest: the black tire sits on the gray road in a dip, the orange box above it has sunk, and the blue spring between them is compressed; below, the curves of road height, body height and spring length up to that moment.](../Images/DemoExplanation_QuarterCar_shortest.png)

![Panel 4 at the last lift-off: the contact point is red, with the words "tire lifts off"; below, the road's push over time, with the stretches below zero in red.](../Images/DemoExplanation_QuarterCar_liftOff.png)

## The idea
Both ends of the spring move: the lower one with the tire, which is rigid and so moves exactly as the road does (`zr`), the upper one with the body (`z`). Both heights are measured from rest, so the weight cancels out:

    body mass x body acceleration = spring rate x (zr - z) + damper rate x (their speeds)

**Lift-off.** To keep the tire on the road, the road must push with

    road's push = push of spring and damper on the tire + tire mass x (gravity + road's vertical acceleration)

A road can push, but it cannot pull. Where this comes out below 0, a real tire leaves the road.

As a student would type it:
```matlab
roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));   % the road's height, and its rate of change
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, (0:0.01:5)', FigNum=1);
any(results.IsLiftOff)                                                    % does the tire lift off anywhere?
springPoints = fcn_VD_plotSpringPoints(results.SpringElongations(100));   % the spring to draw at that moment
damperShapes = fcn_VD_plotDamperPoints(results.SpringElongations(100), DrawStyle="line", Position="right");   % the damper
```

## Design questions and choices
1. **Where do 306 kg come from?** A quarter of the 2013 Prius' sprung mass, about 1225 kg (Sean, D320). The 1225 kg is an estimate: Toyota publishes no split. A front corner of the real car carries more than this average, a rear one less.
2. **What are the spring and the damper?** They follow from the mass, a natural frequency of 1.5 Hz and a damping ratio of 0.45 (Sean, D320): 27.2 kN/m and 2.6 kN s/m. Under its weight alone, the spring is 11 cm shorter than when free.
3. **Does the mass change the motion?** No. With the frequency and the damping ratio given, the spring and damper grow with the mass, and the motion stays the same; a test checks it. The forces do grow.
4. **What does the tire's mass do?** The tire is rigid and held on the road, so the road alone sets its motion. Its mass, 20 kg (Sean, Q410), changes only the road's push. With 42 kg, the most in the source of the 1225 kg, the tire still lifts off 4 times in panel 4.
5. **Why does the model not let the tire fly?** Sean asked to identify the moments of lift-off (D321), and for that the simplest model is enough. From the first lift-off on, its motion is only an approximation: a real tire would fly, land, and change what comes after. The next models of the family let it fly (W155).
6. **Why these bumps in panel 4?** They are panel 3's bumps with every wave half as long (2 to 10 m instead of 4 to 20 m) and as high. The road then shakes the car twice as fast: the same as driving panel 3's road at 20 m/s.
7. **Why does the road act at one point only?** Asked for by Sean (D318): the tire's roundness is left out for now.
8. **Why is the road a sum of sine waves?** It is smooth, it never repeats in an obvious way, and its slope is known exactly, which the damper needs. The mix of waves is not fitted to a measured road.

**Left out on purpose:** the tire's own spring, and a tire that flies and lands: later models of the family, to be compared with this one (D320, W155).

## Try this
- Set `damperStyle = "line";` and `damperPosition = "split";`: panels 2 to 4 in another look.
- Set `speed = 7;`: on the rougher road, the tire lifts off only once.
- Set `dampingRatio = 0.1;`: the body keeps bouncing after each wave, and the spring changes twice as much. The tire then lifts off even on the smoother road, and on the rougher one the spring moves so far that the drawn damper comes apart.

## Where it is tested
The model: `script_test_fcn_VD_suspensionQuarterCarRigidTire` (against the textbook's free swing and steady sine response, and the wave height at which lift-off starts). The road: `script_test_fcn_VD_roadSurfaceRandomHeight`. The spring's and the damper's points: `script_test_fcn_VD_plotSpringPoints`, `script_test_fcn_VD_plotDamperPoints`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20028. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-28, Claude: the damper is drawn, with panel 1 to compare its looks (W181), and panel 4 finds lift-off on a rougher road (W182, D321). T022b: "Looks right", for the quarter-car before these additions.
- 2026-12-28, Claude: the mass is a quarter of the body, above a rigid tire (D320); before, it was a 20 kg wheel. The file, the demo and the model were renamed with it. T022 (the 20 kg wheel): "The animation is a good start", with this change asked for.
- 2026-12-27, Claude: first write (W180).
