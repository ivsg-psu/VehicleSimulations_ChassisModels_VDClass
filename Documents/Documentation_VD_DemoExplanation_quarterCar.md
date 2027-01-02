# Demo: a quarter-car on its spring, moved by the road

*`DemoScripts/script_demo_VD_quarterCar.m` (menu: "A quarter-car on its spring and damper, moved up and down by the road"); it shows `fcn_VD_suspensionQuarterCarRigidTire`, `fcn_VD_suspensionQuarterCarAirborne` and `fcn_VD_suspensionQuarterCarFlexibleTire`, and draws the spring with `fcn_VD_plotSpringPoints` and the damper with `fcn_VD_plotDamperPoints` (W178, W180 to W183, W186, D318, D320 to D326). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The suspension models this leads to are planned in `Documentation_VDClass_SuspensionModels.md`.*

**Status:** 2026-12-29, Sean Brennan (drafted with Claude). Approved, all nine panels (D321 to D324, D327, D340).

## Review now
(nothing)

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
Units: speeds in m/s, distances in m, heights in cm or mm, forces in kN and masses in kg, as in the figure.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 9, a short animation | The ways to draw the damper (the "shock") with the spring: two styles (rows) in three positions (columns), all moving together by 10 cm up and down | The damper's lower part stands on the tire and its upper part hangs from the body; neither changes its length, one slides in the other |
| 2 of 9 | The parts at rest: a box, a quarter of the car's body, on a spring and a damper from the tire's center; the rigid tire; and the point where the road acts | The rest of the demo uses one style and one position, set at the top of the script |
| 3 of 9 | The quarter-car drives along a random road at 10 m/s for 5 s. Above: the side view, moving with the tire. Below: the changes of road height (the tire's too), body height and spring length, all in cm | The spring gets about 6 cm shorter and 4 cm longer; the two blue marks on the progress bar jump to those moments. On long waves the body rides along with the road and the spring hardly changes; on shorter ones the body overshoots the road |
| 4 of 9, at half speed | The same drive over bumps as high, but half as long. Below: the road's push on the tire, red where it is below 0 | Three times in 5 s the road would have to pull to keep the tire down: there a real tire lifts off. Each time lasts less than 0.1 s, too short to see as a gap, but the red marks show it. The spring is then longer than at rest: the body is being thrown up and pulls the tire with it |
| 5 of 9, at half speed | An extreme road: bumps four times as high, at 15 m/s, with a model that lets the tire fly and limits the spring's travel. Below: the heights of road and tire, red while the tire is in the air | The tire flies four times. The first flight lasts 0.7 s and reaches 80 cm above the road, because the road also falls away under it. In the air the spring stretches to its longest, 11 cm: nothing holds the tire up any more |
| 6 of 9, 5 times slower than real | A tire that can be compressed, at 5 m/s over a square pothole, a square bump and a triangle, 5 to 8 cm high. The road flattens the tire; the rim inside keeps its shape. Below: the heights of road, wheel and body | At rest the tire is squeezed 1.7 cm, at the hardest hit 6.9 cm. The wheel cannot follow a square edge, and the body hardly notices it. The road still acts at one point: at the pothole's edge the tire is "in the air" although the drawing still touches it |
| 7 of 9, 5 times slower than real | A round tire at 3 m/s, with the road's push on it as an arrow. Below: the body's height with one contact point (wide and pale) and with the round tire (thin), at 3 and at 15 m/s | The tire meets an edge before its center does, and the road pushes it back; as it rolls off, forward, but less, since the wheel is then leaving the road. The body is at most 15 mm apart at 3 m/s and 5 mm at 15 m/s; the wheel 45 mm and 11 mm |
| 8 of 9, 5 times slower than real | Panel 6's road again, with the wheel on an arm that turns about a pivot on the body, 0.4 m in front of it. Below: wheel and body with the arm (thin) and without it (wide and pale) | The wheel moves on an arc, up to 3.7 mm forward; its up and down motion, and the body's, stay within 0.6 mm of those without the arm |
| 9 of 9, 40 times slower than real | A square pothole, 0.5 m long and 5 cm deep, at 20 m/s. The purple line is the same road after a circle as big as the tire has rolled over it once; the car drawn has one contact point on that line. Below left: the tire's push in three models. Below right: the body in the same three, and with panel 2's rigid tire | One point on the road as it is hits the far edge with 27.3 kN, for half a millisecond; the round tire with 6.2 kN. One point on the smoothed road gives 6.2 kN too, and its curve lies on the round tire's. The body differs by at most 2 mm between these three; with a rigid tire it moves three times as far |

![Panel 1: six small quarter-cars, all with the spring stretched. Top row: the damper as a dark green rod in a light green tube, inside the spring, to its right, and with the pair centered. Bottom row: the same with a T-shaped piston in an open box, drawn as lines.](../Images/DemoExplanation_quarterCar_damperLooks.png)

![Panel 3 where the spring is shortest: the black tire sits on the gray road in a dip, the orange box above it has sunk, and the blue spring between them is compressed; below, the curves of road height, body height and spring length up to that moment.](../Images/DemoExplanation_quarterCar_shortest.png)

![Panel 4 at the last lift-off: the contact point is red, with the words "tire lifts off"; below, the road's push over time, with the stretches below zero in red.](../Images/DemoExplanation_quarterCar_liftOff.png)

![Panel 5 at the highest point: the quarter-car hangs in the air with its spring stretched, a red line shows the 80 cm between tire and road; below, the tire's height leaves the road's and is drawn in red.](../Images/DemoExplanation_quarterCar_jump.png)

![Panel 6 at the far edge of the pothole: the edge pushes into the tire, which is squeezed 6.2 cm; the rim inside keeps its shape. Below, the road jumps up while the wheel is still down.](../Images/DemoExplanation_quarterCar_flexibleTire.png)

![Panel 7 as the round tire meets the square bump: a purple arrow from the bump's corner to the wheel's center, pointing up and back, with the words "road pushes back: 3.3 kN". Below, the body's height at 3 and 15 m/s, with one contact point and with the round tire: close together, closer at 15 m/s.](../Images/DemoExplanation_quarterCar_roundTire.png)

![Panel 8: a dark arm joins the wheel's center to an orange pivot in front of it, which hangs from the body. Below, thin curves with the arm lie on the wide pale ones without it.](../Images/DemoExplanation_quarterCar_pivotArm.png)

![Panel 9 after the pothole. Below left, the tire's push: one point on the road as it is has a spike to 27.3 kN at the far edge; the round tire and one point on the smoothed road rise together to 6.2 kN. Below right, the body: close together in three models, lower with a rigid tire.](../Images/DemoExplanation_quarterCar_smoothedRoad.png)

## The idea
Both ends of the spring move: the lower one with the tire, which is rigid and so moves exactly as the road does (`zr`), the upper one with the body (`z`). Both heights are measured from rest, so the weight cancels out:

    body mass x body acceleration = spring rate x (zr - z) + damper rate x (their speeds)

**Lift-off.** To keep the tire on the road, the road must push with

    road's push = push of spring and damper on the tire + tire mass x (gravity + road's vertical acceleration)

A road can push, but it cannot pull. Where this comes out below 0, a real tire leaves the road.

**In the air** (panel 5) the tire has its own height. Nothing but gravity acts on body and tire together, so their center of mass falls as a thrown stone does; the spring and the damper only move the two against each other. When the tire comes down, it takes the road's vertical speed at once.

**Travel limits** (panel 5): when the spring is 11 cm shorter or longer than at rest, the suspension is on its stop, and body and tire move as one until something parts them.

**A tire that is a spring** (panels 6 to 9). The wheel now moves by itself, so there are two masses, each with a height and a speed: the suspension is 4th order.

    body mass  x body acceleration  = - spring and damper (body - wheel)
    wheel mass x wheel acceleration = + the same + tire force - weight of both
    tire force = the larger of 0 and tire stiffness x compression + tire damping x (its rate)

The "larger of 0" is lift-off: nothing more is needed for a tire that flies. The wheel has a fast motion of its own, wheel hop, near 12 Hz here (cars have about 10 to 16 Hz), beside the body's slow one, near 1.4 Hz.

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

% A flexible tire over a pothole at 10 m/s: [station height] of the road's corners
roadPath = [0 0; 2 0; 2.01 -0.05; 2.50 -0.05; 2.51 0; 10 0];
times = (0:0.001:1)';
fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, FigNum=2);
fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, TireShape="circle", FigNum=3);   % a round tire
fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, TireShape="envelope", FigNum=5); % one point on the smoothed road
fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, ArmLength=0.4, FigNum=4);        % on a pivot arm
```

## Design questions and choices
1. **Where do 306 kg come from?** A quarter of the 2013 Prius' sprung mass, about 1225 kg (Sean, D320). The 1225 kg is an estimate: Toyota publishes no split. A front corner of the real car carries more than this average, a rear one less.
2. **What are the spring and the damper?** They follow from the mass, a natural frequency of 1.5 Hz and a damping ratio of 0.45 (Sean, D320): 27.2 kN/m and 2.6 kN s/m. Under its weight alone, the spring is 11 cm shorter than when free.
3. **Where do the 11 cm of travel come from?** From the stroke of a replacement rear shock for the 2010 to 2015 Prius, 0.22 m (0.385 m compressed, 0.606 m extended), split about evenly (Sean, D323). An estimate, again: Toyota publishes no wheel travel, and the front may differ. The match with choice 2 is by chance: at 11 cm longer, this spring is also just slack.
4. **Does the mass change the motion?** On the road, no. With the frequency and the damping ratio given, the spring and damper grow with the mass, and the motion stays the same; a test checks it. The forces do grow.
5. **What does the tire's mass do?** While it is on the road, the road alone sets its motion. Its mass, 39 kg (Sean, Q430: the car's 1380 kg less the body's 1224, over four), changes only the road's push. With 42 kg, the most in the source of the 1225 kg, the tire still lifts off 3 times in panel 4.
6. **Why two models in panels 4 and 5?** Panel 4's holds the tire down and only says where the road would have to pull; it shows the cause. Panel 5's lets it fly. On a gentle road both give the same motion, to 0.02 mm. Panel 3 and 4 have no travel limits, but the spring stays inside them there.
7. **How hard does it land in panel 5?** That model cannot say. Landing and hitting a stop are sudden and without bounce, which would take an endless force. A real landing is softened by the tire's own spring and the stops' rubber, which panel 6's model has.
8. **Why these bumps?** Panel 4 has panel 3's bumps with every wave half as long (2 to 10 m instead of 4 to 20 m) and as high: the same as driving panel 3's road at 20 m/s. Panel 5's road was picked from a scan of 108 combinations of road and speed for a long, high flight that still fits the view. It is not a road anyone should drive at 15 m/s.
9. **Why is the damper drawn as patches, inside the spring?** Sean's choice from panel 1 (Q413, Q414, D322): compact, still clear enough, and how most cars are built.
10. **Why does the road act at one point only, except in panel 7?** Asked for by Sean (D318, D326). Panel 7 shows what this leaves out.
11. **Why is the road a sum of sine waves?** It is smooth, it never repeats in an obvious way, and its slope is known exactly, which the damper needs. The mix of waves is not fitted to a measured road.
12. **Where do the tire's stiffness and damping come from?** 200 kN/m, since passenger tires are about 150 to 300 kN/m and the Prius' are a bit stiff, and a damping ratio of 0.04, from a range of 0.02 to 0.06 for vertical motion (Sean, D326). With a 39 kg wheel that is 223 N s/m, above the 50 to 150 the same source gives as usual. Both are estimates.
13. **May the tire's diameter be ignored at speed?** For the body, yes: on a 5 cm step the difference falls from 22 mm at 2 m/s to 3 mm at 15 m/s, while the body rises 71 mm. For the wheel and the tire's force, only roughly: at 15 m/s the wheel is still up to 12 mm apart, and one contact point makes the hardest hit on that step 25.1 kN instead of 12.3 kN. On a bump shorter than about half a meter the body differs by a few mm too, which is much of its small motion there.
14. **How is the round tire modeled?** It touches the road at the one point nearest to its center, and its force points from there to the center. A real tire touches along a patch and wraps around an edge, which softens the hit further. The road is a chain of straight lines, so that point is found exactly.
15. **Why is the arm's effect so small?** Over 11 cm of travel, a 0.4 m arm moves the wheel only 1.5 cm forward, and up and down it goes as before. The arm matters when the tire is pushed along the road, by braking, driving or an edge: that push then also turns the arm. That is a study of its own, with the half-car (W187).
16. **Where is the whole car?** An earlier panel 6 showed one. That is a half-car model, and gets its own demo (Sean, D326; W187).
17. **Why does one point give such a spike in panel 9?** It must climb 5 cm within the 1 cm long edge, in 0.5 ms, so the road rises at 100 m/s and the tire's damper alone pushes with 22 kN. The spike's height comes from how long the edge is drawn, not from the car.
18. **Why smooth the road instead of using the round tire?** The circle rolls over the road once, before the drive (`fcn_VD_roadSurfaceTireEnvelope`), instead of searching the road at every step, and gives nearly the same force (Sean, D337). It leaves out the push backward and forward that panel 7 shows. Neither has been compared with a measured tire.
19. **Why is the rigid tire's body so different in panel 9?** The rigid tire goes down into the hole and up again with the road, at once, and the damper passes that on. Its results are asked for only every 10 ms, and the edges take 0.5 ms; the model takes shorter steps by itself, so it does not miss them (D338).

**Left out on purpose:** braking and driving forces, and everything that needs more than one wheel.

## Try this
- Set `damperStyle = "line";` and `damperPosition = "split";`: panels 2 to 8 in another look.
- Set `speed = 7;` and `jumpSpeed = 10;`: in panel 4 the tire no longer lifts off, and in panel 5 it flies twice, at most 8 cm high.
- Set `travelLimits = [-0.05 0.05];`: a stiffer-looking jump, on its stops more often.
- Set `dampingRatio = 0.1;`: the body keeps bouncing after each wave. In panels 3 and 4, which have no travel limits, the spring then moves further than a real one could, and the drawn damper comes apart in panel 4.

## Where it is tested
The models: `script_test_fcn_VD_suspensionQuarterCarRigidTire` (against the textbook's free swing and steady sine response, and the wave height at which lift-off starts) and `script_test_fcn_VD_suspensionQuarterCarAirborne` (against the first model on a gentle road, the moment of lift-off, and a free fall at g) and `script_test_fcn_VD_suspensionQuarterCarFlexibleTire` (against the exact solution of the linear equations, the first model with a very stiff tire, a free fall at g, the round tire's geometry, and an endless arm). The road: `script_test_fcn_VD_roadSurfaceRandomHeight`. The spring's and the damper's points: `script_test_fcn_VD_plotSpringPoints`, `script_test_fcn_VD_plotDamperPoints`. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20028. Its panels: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m`.

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The pictures are redrawn; no result has changed.
- 2026-12-30, Claude: the wheel weighs 39 kg, not 20 (Q430 A, D348, W193): new numbers in panels 5 to 9, the same statements.
- 2026-12-29, Claude: new panel 9, the smoothed road (Q421: "Yes, new panel"; W190). T029: "Approve panel 9" (D340).
- 2026-12-28, Claude: panel 8's lower plot has a legend that names the two motions compared. T026: "the animations look very good overall", with this edit asked for as the last one (D327).
- 2026-12-28, Claude: the whole car is out again (it "should not be in this demo": Sean, T024, D326); panels 6 to 8 now show a tire that compresses, a round tire and a pivot arm (W186).
- 2026-12-28, Claude: panel 6 shows the springs and dampers on a whole car, from the side (W184). T023b: "Looks right, go on" (D324).
- 2026-12-28, Claude: panels 3 and 4 are shorter (5 s of driving instead of 12), and panel 5 shows an extreme road with a tire that flies and limited travel (W183, D323). T023: the lift-offs of panel 4 are too short to see, "which is OK". Q413 and Q414 closed: "patch" and "inside" stay the defaults (D322).
- 2026-12-28, Claude: the damper is drawn, with panel 1 to compare its looks (W181), and panel 4 finds lift-off on a rougher road (W182, D321). T022b: "Looks right", for the quarter-car before these additions.
- 2026-12-28, Claude: the mass is a quarter of the body, above a rigid tire (D320); before, it was a 20 kg wheel. The file, the demo and the model were renamed with it. T022 (the 20 kg wheel): "The animation is a good start", with this change asked for.
- 2026-12-27, Claude: first write (W180).
