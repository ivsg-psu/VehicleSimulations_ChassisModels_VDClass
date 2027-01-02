# Mock-up: a washboard road, straight and in a curve (W194), second version

## Review now

Nothing to review here any more: this second version was approved (Q479 A, Q480 A) and is built, as `DemoScripts/script_demo_VD_washboard.m`. Its page is `Documentation_VD_DemoExplanation_washboard.md`, which replaces this one. This mock-up is kept as the record of how it came about.

**A correction, found while building:** the hardest turn on the washboard is **50 to 53%** of the smooth road's, not 61 to 69% as written below and in panels 5 and 7. Claude had taken yaw rate times speed as the sideways acceleration, which is too large while the car slides more and more. The same error is in panel 6's horizontal axis, in the understeer table and in the table of relaxation lengths; the new page has the right ones. The limits in the 100 m curve, 14 and 20 m/s, do not change.

**The answer in short.** With tires that must roll to build up their side force (new option in the model, Q476 A), the car loses about a third of its turning on the washboard. It can no longer hold a 100 m curve above 14 m/s; on a smooth road it holds it up to 20 m/s. Past that the driver steers more and more, and the car still goes straight on.

**What a driver sees.** Sean, 2027-01-01 10:43 PM: "Sean's experience (quite a lot) with driving on washboards is that this is a very common problem and indeed limits the speed. Tires seem to loose steering capability in real life, when on washboards." The model agrees with this in kind. It is experience, not a measurement, and the model was not tuned toward it: the relaxation length is the library's default.

**Sean's guess, tested again:**

| Sean's words | What the model says now |
|---|---|
| Faster "results in less heave" | **Yes.** 1.6 cm up and down at 1 m/s, 0.2 cm at 5 m/s, 0.05 cm at 10 m/s |
| "higher instantaneous forces" | **Yes, up to about 10 m/s:** 8.7 kN on a front tire that carries 4.0 kN at rest. Faster, it stays near 8 kN |
| "yet less maneuverability" | **Yes, clearly.** The hardest turn is 61 to 69% of the smooth road's |
| "more steering would be required ... at very high speeds" | **Yes near the limit, no in gentle turns.** At 13 m/s in the 100 m curve it needs less: 1.6 instead of 1.9 deg. From 15 m/s on, no steering is enough |
| "because of the greatly increased amount of time that the tire is airborne" | **Half right.** The cause is that each tire loses its load on every wave, and must then roll to build up its side force again. But the time in the air does not keep growing with speed: it is largest near 10 m/s |

All numbers are from runs of the library's own 2013 Prius with suspension (dt14dof).

## Panel 1: the problem

![The car from its side on a road with waves of 0.8 m. Below: the height of the road, and the road as a round tire feels it](../Images/DemoReview_Washboard_panel1.png)

> Panel 1 (goal): What's a good strategy to drive on gravel roads with washboards? Let's define the problem here.
> The waves are 0.8 m long, 2 cm up and 2 cm down, and run straight across the road. Gravel: friction 0.5.

**Moves:** the car drives at 5 m/s; the road passes under it, and the wheels and springs work. Once, about 4 s.

## Panel 2: the driver's ride

![Top: road, front wheel and body over three waves, at 5 and at 30 m/s. Bottom: how far body and wheels move up and down, against speed](../Images/DemoReview_Washboard_panel2.png)

> Panel 2: Does driving faster on washboards result in less bounce on the driver's body? Yes.
> At 1 m/s the body (orange) moves 1.6 cm up and down, at 5 m/s 0.2 cm. At 30 m/s it stands almost still:
> 38 waves pass each second, and even the wheel (black) moves only 0.2 cm.

**Moves:** the curves at the top are drawn as the car drives, slowed down by the same factor at both speeds.

## Panel 3: where the bouncing goes

![Left: the largest load on a front and a rear tire against speed, with the loads at rest. Right: the share of time each tire is in the air](../Images/DemoReview_Washboard_panel3.png)

> Panel 3: If the body bounces less, where does the bouncing go? Into the tires.
> Near 10 m/s a front tire is pressed with up to 8.7 kN, twice its load at rest. Between the waves it leaves the road:
> in front for 23% of the time, at the rear for 41%. Faster, neither keeps growing.

**Still.**

## Panel 4: can the car follow a curve?

![From above: two curved roads, smooth and washboard. The car on the smooth road stays in the middle; the one on the washboard drifts off the outside. Below: the steering of both against time](../Images/DemoReview_Washboard_panel4.png)

> Panel 4: Does bouncing due to washboard affect the steering required? The same 100 m curve, both cars at 16 m/s.
> On the smooth road 2.2 deg of steering hold the car in the curve. On the washboard it drifts out and leaves the road after 2.9 s.
> The driver steers up to 30 deg, and the car still does not follow.

**Moves:** both cars drive along their road together, with their front wheels steering, and a dot runs along the curves below. Once, 7 s.

The road is 5 m wide. "Leaves the road" means 1.5 m off its middle: the car's side is then about at the edge. Both cars have the same driver.

## Panel 5: how much turning is left

![Left: steering needed in the 100 m curve against speed, up to the highest speed at which the car holds it. Right: the largest sideways acceleration against speed](../Images/DemoReview_Washboard_panel5.png)

> Panel 5: How fast can the car take the curve, and does going even faster help?
> It holds the 100 m curve up to 14 m/s on the washboard, and up to 20 m/s on the smooth road (left).
> Faster does not help: at every speed from 10 to 35 m/s it can turn only 61 to 69% as hard as on the smooth road (right).

**Moves:** the curves are drawn from low to high speed. Once, about 5 s.

## Panel 6: why, and does the car oversteer?

![Left: slip angles of the front and rear tires against sideways acceleration at 20 m/s. Right: front slip angle less rear slip angle; above zero the car understeers](../Images/DemoReview_Washboard_panel6.png)

> Panel 6: Why does the steering stop working? At 20 m/s, a tire that loses its load on every wave needs 2 to 3 times the slip angle (left).
> Does the car oversteer? No: on both roads the front slips more than the rear. That is understeer (right).
> On the washboard it understeers a little less in gentle turns. Then the front lets go, at 3.0 m/s^2 instead of 4.7.

**Still.**

## Panel 7: a good strategy

![Five main points with their numbers and the panels that show them](../Images/DemoReview_Washboard_panel7.png)

> Panel 7 (main points): So what is a good strategy on a washboard road?
> 1. Going faster does smooth the ride: the body moves by 1.6 cm at 1 m/s, and by less than 0.1 cm from 8 m/s on (panel 2).
> 2. But the tires pay for it: at 10 m/s the front tires are in the air for 23% of the time, the rear ones for 41% (panel 3).
> 3. The car loses a large part of its steering: it holds the 100 m curve up to 14 m/s. On a smooth road that is 20 m/s (panels 4 and 5).
> 4. Going faster still does not bring it back: from 10 to 35 m/s the car can turn only 61 to 69% as hard as on a smooth road (panel 5).
> 5. A good strategy: slow down before each curve. In this curve, to 14 m/s or less, which is 70% of what a smooth road allows (panel 5).

**Still.**

## Understeer or oversteer: Sean's question

Steering = wheelbase/radius + front slip angle - rear slip angle. The car understeers while the front slip angle is the larger. The understeer gradient is how fast that difference grows, here between 0.4 and 1.5 m/s^2:

| Speed | Smooth road | Washboard |
|---|---|---|
| 7.5 m/s | 0.25 deg per m/s^2 | -0.22 |
| 10 m/s | 0.24 | -0.10 |
| 15 m/s | 0.24 | 0.11 |
| 20 m/s | 0.24 | 0.12 |
| 25 m/s | 0.23 | 0.11 |
| 30 m/s | 0.23 | 0.09 |
| 35 m/s | 0.23 | 0.07 |

- **On the smooth road the car understeers at every speed,** as passenger cars do.
- **On the washboard it understeers about half as much from 15 m/s on.** Near 7 to 12 m/s it is close to neutral, and a little on the oversteer side: in the 100 m curve at 10 m/s the rear slips 2.4 deg and the front 2.2.
- **At the limit the front lets go first** from 15 m/s on, so the car goes straight on. At 7.5 and 10 m/s it can also turn around after it has lost grip.

**Is the rear's longer time in the air real?** It follows from the model's assumptions. All four tires have the same stiffness, but a rear tire carries 2.8 kN and a front one 4.0 kN. So the rear tire is squeezed 1.4 cm at rest and the front one 2.0 cm, and waves of 2 cm lift it more easily. A lighter rear is usual for a front-wheel-drive car. Equal stiffness is an estimate.

| Change, straight ahead at 10 m/s | Time in the air, front and rear |
|---|---|
| as in the panels | 24% and 40% |
| rear tires softer, in proportion to their load | 24% and 28% |
| all tires 150 kN/m | 0% and 31% |
| all tires 250 kN/m | 33% and 46% |
| wheels of 30 kg instead of 39 | 19% and 40% |
| center of mass midway between the axles | 33% and 33% |

With the softer rear tires, the washboard **adds** understeer: at 20 m/s and 1 m/s^2, 0.57 deg instead of 0.23 on the smooth road. So "a little less understeer" depends on an estimate. The loss of turning does not: the hardest turn is then 2.6 m/s^2, and 3.0 as in the panels.

## Design questions and choices

1. **The tires' relaxation length** is the library's default, one rolling radius (0.32 m, an estimate). A tire in the air loses its side force, and must roll to build it up again after landing. The reasons are in `Documentation_VDClass_FourWheelSuspension.md`, section 3.7. Half and twice that length, hardest turn on the washboard:

| Speed | No relaxation | 0.16 m | 0.32 m (used) | 0.63 m | Smooth road |
|---|---|---|---|---|---|
| 10 m/s | 4.4 m/s^2 | 3.2 | 2.9 | 2.7 | 4.6 |
| 20 m/s | 4.5 m/s^2 | 3.4 | 3.0 | 2.8 | 4.7 |
| 30 m/s | 4.6 m/s^2 | 3.6 | 3.2 | 3.0 | 4.7 |

   Without relaxation the loss is only about 5%. With it, the loss is large at every length tried.

2. **Why a curve of 100 m?** It is clearly curved in a picture, and both limits fall at speeds people drive on gravel.
3. **The hardest turn** is found in a curve that gets sharper, by 0.25 m/s^2 each second. It is the largest half-second mean before the front slip angle passes 20 deg. Speeds below 7.5 m/s are left out: the curve then gets too tight for the steering before the smooth road's grip ends.
4. **Why waves of 0.8 m, 2 cm up and down?** Q477 A. Both, Hong and Kurtze, "Corrugation of Roads" ([arXiv cond-mat/0011510](https://arxiv.org/abs/cond-mat/0011510)), give 0.5 to 1 m and an amplitude up to 50 mm for dirt roads, and cite Stoddart, Smith and Carson (1982). Claude read the first paper's statement through an automatic summary, and not the 1982 source. Within that range the choice is an estimate. So is the friction of gravel, 0.5 (Sean, D069).
5. **The driver** is the library's `lookAheadPID`, the same on both roads, tuned on the smooth one. A better driver might hold the washboard's curve a little faster; panel 5's right plot hardly depends on the driver.
6. **The demo needs no time loop of its own:** `fcn_VD_dt14dofRK4` now has the driver and the tires. The drives take about 15 minutes, so they would be stored (`Data/demoData_washboard.mat`), and fewer of them kept.

## What was checked, and how

| Check | Result |
|---|---|
| The model without the new options, before and after the change | 7 runs and 200 calls of the derivatives the same, bit for bit |
| Half the time step (0.5 instead of 1 ms), sharper curve at 35 m/s | hardest turn 3.27 m/s^2 both times |
| Half the time step, 100 m curve at 14 m/s | 1.133 m off the middle both times; steering 1.650 and 1.651 deg |
| Half the time step, straight at 35 m/s | largest load changes by 0.1 to 0.2%, time in the air by 0.3 points or less |
| Straight ahead: the first version's drives are used again | the tires then give no side force, so relaxation changes nothing |

**The weakest point:** how a tire gets its side force back after landing. Here one length serves for every load and slip angle, and the sidewalls spring back in no time. At large slip angles force probably returns sooner than here, so the loss may be too large. The size of the loss, 31 to 39%, is a model's answer with estimated tires, not a measured one.

**Not checked:**

- Nothing is compared with a measured car, tire or road.
- The highest speed in the curve is known to 1 m/s: whole speeds were run.
- Braking, and driving out of the curve.
- Waves of another length or height with the new tires, and waves at an angle across the road.

## How it was made

Scratch files in `Project_VDClass\scratch`: `claudeRun_W194_runs2.m` (the drives in curves), `W194_curve.m` (one drive, with the library's solver), `claudeRun_W194_mock2.m` (panels 4 to 7), and from the first version `claudeRun_W194_runs.m` and `claudeRun_W194_mock.m` (panels 1 to 3; it also draws the old panels 4 to 7, so run `claudeRun_W194_mock2` after it).

## Change log

- 2027-01-02, Claude: built, and the hardest turn corrected (top of this page)
- 2027-01-01 11:21 PM, Sean: "Build it". **Q479** (build the demo as shown, seven panels? A, as shown) and **Q480** (keep four equally stiff tires? A, keep) are closed
- 2027-01-01 11:15 PM, Claude: second version. **Q476 A** (tires first), **Q477 A** (0.8 m waves, 2 cm, gravel) and **Q478 A** (panel 6 stays) are closed. What changed:
  - All turns are run again with the new option `TireRelaxationLength`. The turn panels are now about how much turning is left, after Sean's words of 10:43 PM (above).
  - Each panel starts with its question. Sean, 10:41 PM: "suggest leading each panel with a focus question", with the words for panels 1 and 2.
  - Panel 4 has two curved roads from above, and the angle of the nose is gone. Sean: it "should clearly show a curved road underneath both vehicles, to illustrate that the cars must steer to stay on road"; "what does \"nose points inward\" mean in degrees, of road is shown as a straight line?"
  - Panel 5 uses one way for each whole curve: the kink at 30 m/s is gone. The curve is 100 m, not 300.
  - Panel 6 says plainly that both cars understeer. Sean: it "seems to imply the vehicle is oversteer [...] This situation is not typical of passenger vehicles, so please confirm!"
  - Panel 7 answers the question of panel 1.
- 2027-01-01 10:17 PM, Claude: first mock-up, with tires that give their side force at once: less steering up to 32 m/s in a 300 m turn, more above
