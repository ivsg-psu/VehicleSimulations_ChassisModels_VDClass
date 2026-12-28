# Demo: a quarter-car on its spring, moved by the road

*`DemoScripts/script_demo_VD_quarterCar.m` (menu: "A quarter-car on its spring and damper, moved up and down by the road"); it shows `fcn_VD_suspensionQuarterCarRigidTire` and `fcn_VD_suspensionQuarterCarAirborne`, and draws the spring with `fcn_VD_plotSpringPoints` and the damper with `fcn_VD_plotDamperPoints`; the whole car is `fcn_VD_plotVehicleStickFigureSide` (W178, W180 to W184, D318, D320 to D324). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The suspension models this leads to are planned in `Documentation_VDClass_SuspensionModels.md`.*

**Status:** 2026-12-28, Sean Brennan (drafted with Claude). Panels 1 to 5 are approved (D321 to D324). Panel 6 waits for Sean's look (T024).

## Review now
1. T024: does the whole car in panel 6 read well from the side: body shape, springs, pitching?

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_quarterCar
```
To open it at panel 6:
```matlab
demoStartPanel = 6; script_demo_VD_quarterCar
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6, a short animation | The ways to draw the damper (the "shock") with the spring: two styles (rows) in three positions (columns), all moving together by 10 cm up and down | The damper's lower part stands on the tire and its upper part hangs from the body; neither changes its length, one slides in the other |
| 2 of 6 | The parts at rest: a box, a quarter of the car's body, on a spring and a damper from the tire's center; the rigid tire; and the point where the road acts | The rest of the demo uses one style and one position, set at the top of the script |
| 3 of 6 | The quarter-car drives along a random road at 10 m/s for 5 s. Above: the side view, moving with the tire. Below: the changes of road height (the tire's too), body height and spring length, all in cm | The spring gets about 6 cm shorter and 4 cm longer; the two blue marks on the progress bar jump to those moments. On long waves the body rides along with the road and the spring hardly changes; on shorter ones the body overshoots the road |
| 4 of 6, at half speed | The same drive over bumps as high, but half as long. Below: the road's push on the tire, red where it is below 0 | Three times in 5 s the road would have to pull to keep the tire down: there a real tire lifts off. Each time lasts less than 0.1 s, too short to see as a gap, but the red marks show it. The spring is then longer than at rest: the body is being thrown up and pulls the tire with it |
| 5 of 6, at half speed | An extreme road: bumps four times as high, at 15 m/s, with a model that lets the tire fly and limits the spring's travel. Below: the heights of road and tire, red while the tire is in the air | The tire flies four times. The first flight lasts 0.7 s and reaches 82 cm above the road, because the road also falls away under it. In the air the spring stretches to its longest, 11 cm: nothing holds the tire up any more |
| 6 of 6 | The whole car from the side, at 10 m/s over panel 3's bumps, 1.7 times as high, with the same spring and damper at each axle. Below: the change of length of the front and the rear spring | The rear axle meets each bump 0.27 s after the front one, so the rear spring's curve repeats the front one's, and the car pitches, up to 4.6 degrees nose down and 6.4 degrees nose up (the blue marks) |

![Panel 1: six small quarter-cars, all with the spring stretched. Top row: the damper as a dark green rod in a light green tube, inside the spring, to its right, and with the pair centered. Bottom row: the same with a T-shaped piston in an open box, drawn as lines.](../Images/DemoExplanation_QuarterCar_damperLooks.png)

![Panel 3 where the spring is shortest: the black tire sits on the gray road in a dip, the orange box above it has sunk, and the blue spring between them is compressed; below, the curves of road height, body height and spring length up to that moment.](../Images/DemoExplanation_QuarterCar_shortest.png)

![Panel 4 at the last lift-off: the contact point is red, with the words "tire lifts off"; below, the road's push over time, with the stretches below zero in red.](../Images/DemoExplanation_QuarterCar_liftOff.png)

![Panel 5 at the highest point: the quarter-car hangs in the air with its spring stretched, a red line shows the 82 cm between tire and road; below, the tire's height leaves the road's and is drawn in red.](../Images/DemoExplanation_QuarterCar_jump.png)

![Panel 6 with the nose furthest down: an orange car seen from the side, its rear wheel on a bump with a long spring and its front wheel past it with a short one; below, the lengths of the front and the rear spring over time.](../Images/DemoExplanation_QuarterCar_wholeCar.png)

## The idea
Both ends of the spring move: the lower one with the tire, which is rigid and so moves exactly as the road does (`zr`), the upper one with the body (`z`). Both heights are measured from rest, so the weight cancels out:

    body mass x body acceleration = spring rate x (zr - z) + damper rate x (their speeds)

**Lift-off.** To keep the tire on the road, the road must push with

    road's push = push of spring and damper on the tire + tire mass x (gravity + road's vertical acceleration)

A road can push, but it cannot pull. Where this comes out below 0, a real tire leaves the road.

**In the air** (panel 5) the tire has its own height. Nothing but gravity acts on body and tire together, so their center of mass falls as a thrown stone does; the spring and the damper only move the two against each other. When the tire comes down, it takes the road's vertical speed at once.

**Travel limits** (panel 5): when the spring is 11 cm shorter or longer than at rest, the suspension is on its stop, and body and tire move as one until something parts them.

As a student would type it:
```matlab
roadMotion = @(t) deal(0.15*sin(3*pi*t), 0.15*3*pi*cos(3*pi*t));   % the road's height, and its rate of change
times = (0:0.01:5)';
[~, heldDown] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times);
any(heldDown.IsLiftOff)                                             % would the tire lift off anywhere?
[bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roadMotion, times, FigNum=1);   % then let it fly
max(results.Clearances)                                             % how high above the road, in m
springPoints = fcn_VD_plotSpringPoints(results.SpringElongations(100));   % the spring to draw at that moment
damperShapes = fcn_VD_plotDamperPoints(results.SpringElongations(100));   % the damper
```

## Design questions and choices
1. **Where do 306 kg come from?** A quarter of the 2013 Prius' sprung mass, about 1225 kg (Sean, D320). The 1225 kg is an estimate: Toyota publishes no split. A front corner of the real car carries more than this average, a rear one less.
2. **What are the spring and the damper?** They follow from the mass, a natural frequency of 1.5 Hz and a damping ratio of 0.45 (Sean, D320): 27.2 kN/m and 2.6 kN s/m. Under its weight alone, the spring is 11 cm shorter than when free.
3. **Where do the 11 cm of travel come from?** From the stroke of a replacement rear shock for the 2010 to 2015 Prius, 0.22 m (0.385 m compressed, 0.606 m extended), split about evenly (Sean, D323). An estimate, again: Toyota publishes no wheel travel, and the front may differ. The match with choice 2 is by chance: at 11 cm longer, this spring is also just slack.
4. **Does the mass change the motion?** On the road, no. With the frequency and the damping ratio given, the spring and damper grow with the mass, and the motion stays the same; a test checks it. The forces do grow.
5. **What does the tire's mass do?** While it is on the road, the road alone sets its motion. Its mass, 20 kg (Sean, Q410), changes only the road's push. With 42 kg, the most in the source of the 1225 kg, the tire still lifts off 3 times in panel 4.
6. **Why two models?** Panel 4's holds the tire down and only says where the road would have to pull; it shows the cause. Panel 5's lets it fly. On a gentle road both give the same motion, to 0.02 mm. Panel 3 and 4 have no travel limits, but the spring stays inside them there.
7. **How hard does it land?** This model cannot say. Landing and hitting a stop are sudden and without bounce, which would take an endless force. A real landing is softened by the tire's own spring and the stops' rubber: the next model of the family (W155).
8. **Why these bumps?** Panel 4 has panel 3's bumps with every wave half as long (2 to 10 m instead of 4 to 20 m) and as high: the same as driving panel 3's road at 20 m/s. Panel 5's road was picked from a scan of 108 combinations of road and speed for a long, high flight that still fits the view. It is not a road anyone should drive at 15 m/s.
9. **Why is the damper drawn as patches, inside the spring?** Sean's choice from panel 1 (Q413, Q414, D322): compact, still clear enough, and how most cars are built.
10. **Why does the road act at one point only?** Asked for by Sean (D318): the tire's roundness is left out for now.
11. **Why is the road a sum of sine waves?** It is smooth, it never repeats in an obvious way, and its slope is known exactly, which the damper needs. The mix of waves is not fitted to a measured road.
12. **Is panel 6 a model of the whole car?** No, a drawing of one, moved by two quarter-cars that do not feel each other. That would be exact if the body's pitch inertia equaled mass x (distance from the center of gravity to the front axle) x (to the rear axle). For this car it is about 70% of that (1700 against 1380 x 1.07 x 1.63 = 2407 kg m²), so a real one would pitch somewhat differently. The model of the whole car is W156.
13. **Why does the body sit so high in panel 6?** So the springs can be seen. The car's length, wheelbase and roof height are the Prius'.

**Left out on purpose:** the tire's own spring, and with it the force of a landing (D320, W155).

## Try this
- Set `damperStyle = "line";` and `damperPosition = "split";`: panels 2 to 6 in another look.
- Set `speed = 7;` and `jumpSpeed = 10;`: in panel 4 the tire no longer lifts off, and in panel 5 it flies twice, at most 9 cm high.
- Set `travelLimits = [-0.05 0.05];`: a stiffer-looking jump, on its stops more often.
- Set `dampingRatio = 0.1;`: the body keeps bouncing after each wave. In panels 3 and 4, which have no travel limits, the spring then moves further than a real one could, and the drawn damper comes apart in panel 4.

## Where it is tested
The models: `script_test_fcn_VD_suspensionQuarterCarRigidTire` (against the textbook's free swing and steady sine response, and the wave height at which lift-off starts) and `script_test_fcn_VD_suspensionQuarterCarAirborne` (against the first model on a gentle road, the moment of lift-off, and a free fall at g). The road: `script_test_fcn_VD_roadSurfaceRandomHeight`. The spring's and the damper's points: `script_test_fcn_VD_plotSpringPoints`, `script_test_fcn_VD_plotDamperPoints`. The whole car's drawing: `script_test_fcn_VD_plotVehicleStickFigureSide`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20028. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2026-12-28, Claude: panel 6 shows the springs and dampers on a whole car, from the side (W184). T023b: "Looks right, go on" (D324).
- 2026-12-28, Claude: panels 3 and 4 are shorter (5 s of driving instead of 12), and panel 5 shows an extreme road with a tire that flies and limited travel (W183, D323). T023: the lift-offs of panel 4 are too short to see, "which is OK". Q413 and Q414 closed: "patch" and "inside" stay the defaults (D322).
- 2026-12-28, Claude: the damper is drawn, with panel 1 to compare its looks (W181), and panel 4 finds lift-off on a rougher road (W182, D321). T022b: "Looks right", for the quarter-car before these additions.
- 2026-12-28, Claude: the mass is a quarter of the body, above a rigid tire (D320); before, it was a 20 kg wheel. The file, the demo and the model were renamed with it. T022 (the 20 kg wheel): "The animation is a good start", with this change asked for.
- 2026-12-27, Claude: first write (W180).
