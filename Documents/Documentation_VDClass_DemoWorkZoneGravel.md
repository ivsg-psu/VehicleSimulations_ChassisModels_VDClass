# Design: the work-zone gravel demo (`script_demo_VD_workZoneGravel.m`, W061)

*One menu demo that simulates the W061 study and shows its findings, step by step, on one figure, in assertion-evidence style. Layout from `Documentation_VDClass_template.md`. The study itself: `Project_VDClass\scratch\W061\W061_workZoneGravel.md` (Claude's work folder, not in the repo).*

*Words: **paved shoulder** and **gravel shoulder** name the two roads. Both are dry. The word "dry" is not used for either (it made the study's figure read as if every car drove on gravel; Sean, 2026-12-08 09:44).*

**Status:** BUILT, 2026-12-08 4:49 PM: `script_demo_VD_workZoneGravel.m` (in `DemoScripts/` since 2026-12-09), menu key `workZoneGravel`, tested by `script_test_fcn_VD_demoRunExample` (TEST 20017). Designed 2026-12-08 10:07, drafted by Claude from Sean's outline (09:44); storyboard round 5 approved by Sean at 4:34 PM ("This looks great! Let's push this into the demos now as a release").

## Review now

- Round 5 of the storyboard (section 4.1), after Sean's 4:02 PM notes (D100):
  - error is signed, from −1.5 to 1.5 m: up is toward the cones, as on the map; down is toward the shoulder. Two lane-departure lines: +0.96 m (orange, cone side) and −0.96 m (black, shoulder side);
  - charts by taper length and by the patch's place show each run's farthest point each way (two points per run);
  - friction use is always 0 to 1.2.
  - What the sign shows is in section 7.14. Round 4 (unsigned error) is kept to return to: `Project_VDClass\backups\2026_12_08_W061_storyboard_round4_absError\`.
- Round 4 of the storyboard (section 4.1), after Sean's 2:01–2:48 PM notes:
  - every chart compares two lines (D097);
  - every headline is a short claim with a grey subheader (D098);
  - each step has its own layout: road, then error, then friction use, with the charts' x-axis chosen by the step (D099; section 3).
- The storyline changed with it (section 4):
  - step 4 compares paved and gravel shoulders for the tuned driver;
  - step 5 compares the two drivers on gravel;
  - step 9 is the gentle driver with grip-only and with softer tires;
  - step 10 answers the goal.
- Section 7, what Claude changed in Sean's outline, numbered so each can be accepted or changed by its number ("7.3: no").

## 1. What it is for

Sean's question (2026-12-08 04:01): "for a controller that is fairly well tuned on pavement, does it have difficulty due to the gravel transition (without retuning the gains, of course)?"

The demo answers it on one figure, in about 2.5 minutes, by simulating it live:
- a 45 mph work zone whose cones shift the right lane one lane over, onto the shoulder;
- two lookAheadP steering controllers, tuned on the paved shoulder and never retuned: the **tuned** one (the study's best on pavement) and a **gentle** one;
- the same layout with a paved shoulder and with a gravel shoulder, and with the taper squeezed from the MUTCD length down to 20.6 m;
- a 20 m gravel patch moved along the route.

It is the "environment" group's second demo, after `lowFrictionPatch` (menu: `Documentation_VDClass_DemoFlow.md` section 3.3).

## 2. Assertion-evidence, as used here

Assertion-evidence (Alley): each slide's headline is one sentence that states the claim, and the body is the visual evidence for it, not bullet points. In this demo:
1. **Each step's assertion is the figure's headline:** one short, plain sentence, bold, right under the goal line, saying what the viewer should see (D098, Sean 14:01: "Nearly all of this title is technical details, that really should be subheader level"). The technical details and numbers go to a grey subheader under it. Words describe only what the figure shows: "leaves its lane", not "is hurt". Panel titles stay short labels ("How far each car is from its path").
2. **The numbers in each assertion come from the run, never typed in.** The wording that depends on a result is chosen by the code too: "stays in the lane" or "leaves the lane", "gravel changes little" or "gravel doubles the error". Changing an EDIT HERE value can then never leave a false headline on the figure.
3. **The plot under the title is the evidence,** and holds only what supports that claim: **a before-and-after of two lines** (D097, Sean 14:01: "Especially with simple assertions, most of the evidence simply needs to be a before and after comparison"). Each chart shows the two lines its claim compares, bold, in two clearly different colors, one plain legend entry each. Lines from earlier steps that still help stay thin and grey, with no legend entry.
4. **The narration area** (above the figure) holds the goal, small and grey, which stays for the whole demo; under it the step's number and claim, bold; under that the subheader, grey. It carries no bullets.
5. **The Command Window** shows only the run command at the end (demo-design guide, Templates `Documentation_Templates_DemoScripts.md` section 3), plus one line per step for a reader without the figure (as in `lowFrictionPatch`).

## 3. The figure

**Where it starts from:** the study's summary figure (2026-12-08 04:19; friction-only tires). Round 4 replaced its side-by-side charts with a stack (D099).

![The W061 study's summary figure: the road map, peak error and peak friction use against taper length, and the moving patch](../Images/script_demo_VD_workZoneGravel_study.png)

One figure, `Demo <n>: work-zone lane shift onto a gravel shoulder`, with three rows stacked, all full width, with the same left edge and width (D099, Sean 14:07: "the pancake stacking of plots is the road maneuver followed by the peak lateral error followed by the peak friction usage"):

| Row | Axes | Shows |
|---|---|---|
| 1 | road map | pavement grey, gravel tan, off the road green, white lane lines; the path to follow (thin black); cones; the cars, their traces and their look-ahead points. Its title says what it shows: which drivers, which taper, which road, and what the charts' x-axis is (D093) |
| 2 | lateral error, signed: how far each car is from its path, + toward the cones, − toward the shoulder (D100) | the step's two lines; the two lane-departure lines, ±0.96 m; y from −1.5 to 1.5 m |
| 3 | friction use: how much of the grip it uses | the same two lines; the friction limit at 1; y from 0 to 1.2 on every step (D100) |

Error and friction use are always separate rows, never two y-axes on one chart (Sean 14:01: the "(right)" in the old legend was unclear). Stacked, they show where the two agree and where they differ: on the tuned driver's worst run, friction use reaches the limit at the end of the taper, and its error peaks a few meters later.

**The charts' x-axis is chosen by the step** (D099, Sean 14:48: the taper panels "ONLY appear where they are generated [...] after panel 5 'tags' the areas we will look at hereafter"):

| Layout | Steps | x-axis of rows 2 and 3 | Each line is |
|---|---|---|---|
| road only | 1, 2 | (no charts: nothing to show yet) | — |
| along the road | 3, 6, 9 | X along the road, lined up with the map above; taper corners in teal | one run, at every moment |
| by taper length | 4, 5, 10 | shift taper length, MUTCD at the left | one run per point, its peak |
| by the patch's place | 7, 8 | where the gravel patch's center is, X along the road | one run per dot (dots only, no line), its peak |

**The road map:**
- **Cones:** small orange squares with a black edge (they must show against tan gravel), on the left edge of the lane the cars follow: the path to follow plus half a lane width, measured square to the path, so they follow the tapers too. One every 20 ft (6.1 m) along the path, from the start of the first taper to the end of the second (Sean's spacing). They outline the closed lane, the work area.
- **Y range:** from 1 m past the outer edge of the shoulder (green: off the road, so a car leaving the shoulder is seen) up to a third of a lane into the unused left lane (Sean). X: the whole work zone. Y is stretched to fit, and the axis label says so, except while a camera follows the cars (section 4, steps 3 and 6).
- **Only the road the cars are on is drawn.** A step about the paved shoulder draws a grey shoulder; a step about gravel draws it tan. The paved-shoulder results appear only in the charts, as open markers.
- **Which drivers, always** (D093, Sean 12:27: "we need to be very clear on which controller is being used. At each of the steps"): the road panel's title names the drivers, the taper and the road shown ("Showing: tuned driver only | 20.6 m tapers | paved shoulder, one 20 m gravel patch"), and the text box lists only the drivers on screen.
- **Look-ahead points** (D094): each car's look-ahead point (a dot in its color, `LookAheadDistance` ahead along its heading) and that point's offset from the path (a short orange bar: what lookAheadP steers by), in step 2's still and in every animation. The tuned driver looks 5.0 m ahead, the gentle one 15.1 m.

**The charts (rows 2 and 3):**
- Taper axis reversed: the MUTCD length (82.3 m) at the left, shorter to the right. As the sweep goes on, the points fill in from left to right, from easy to hard.
- Error axis linear, not log: the jump from 0.05 m to 1.3 m is the message, and a log axis hides it. The lane-departure lines are at ±0.96 m: (3.66 m lane − 1.745 m Prius width)/2. The study's figure said "1 m".
- **Error is signed** (D100, Sean 16:02: "deviations of the dotted line in the top direction correspond to a vehicle colliding with the cones, whereas deviations [...] in the negative direction [...] correspond to the vehicle departing into the shoulder"). Up (+, left of the path, README C2) is toward the cones, as on the map; down (−) is toward the shoulder's outer edge. The upper line, "a tire crosses toward the cones", is drawn in the cones' orange; the lower one, "a tire leaves toward the shoulder edge", in black. Why the side matters: leaving onto the shoulder is usually forgiving, while a cone that is hit flies into the work zone, where people work. Charts against taper length or patch place plot each run's farthest point each way (its largest + and its largest −), in the same color, with one legend entry.
- Colors, one per compared case: tuned on gravel red, gentle on gravel blue (D091), tuned on a paved shoulder dark grey (open circles), gentle with softer tires purple (triangles). Thin light grey: a line from an earlier step.
- Legends sit to the right of each row, outside the plot, so they hide no data and every row keeps the same width.

## 4. The steps

**Goal, shown for the whole demo:** "Does a steering controller tuned on pavement struggle when a work zone moves traffic onto a gravel shoulder? 45 mph, gains never retuned."

Each claim below is the round 4 storyboard's (friction-only tires unless it says softer tires); the demo chooses the wording and fills the subheader's numbers from its own runs. The subheaders are in section 4.1's images.

| Step | Claim (the headline) | Layout | The two lines compared (bold) | Evidence (what changes in the figure) |
|---|---|---|---|---|
| 1. The work zone | "Cones shift the right lane onto the shoulder." | road only | — | The road map with a paved (grey) shoulder; the cones appear, then the path the cars follow (thin black). |
| 2. Two drivers | "Now the shoulder is gravel, and two drivers will drive it." | road only | — | The shoulder turns from grey to tan. Both drivers appear just before the first corner, each with its look-ahead point and that point's offset from the path (D094). A text box names them. |
| 3. The standard taper, driven | "On the standard taper, both drivers stay close to their path on gravel." | along the road | tuned vs gentle, gravel | Camera animation of the two cars (true scale), then the still: both traces, and under them their error and friction use along the road, far below the lane line and the limit. It shows the viewer how to read the stack before it matters. |
| 4. Shorter tapers | "On shorter tapers, gravel pushes the tuned driver out of its lane." | by taper length | tuned: paved vs gravel shoulder | For each taper from 82.3 m down to 20.6 m: the road is redrawn with the tuned car's gravel trace (earlier ones fade), and one point joins each line. On gravel the tuned driver reaches the friction limit near 30 m and leaves the lane at 20.6 m; on a paved shoulder it does neither. |
| 5. The worst case | "On the same gravel, the gentle driver stays in its lane." | by taper length | tuned vs gentle, gravel | The paved line turns grey; the gentle driver's gravel line joins. Both 20.6 m points are circled: the taper the next steps use. |
| 6. The worst case, driven (D095) | "Driven: the tuned car runs off the edge of the shoulder; the gentle car stays on it." | along the road | tuned vs gentle, gravel, 20.6 m | Camera animation as in step 3, then the still: the tuned car's worst moment circled on the map, its error peak and its friction peak circled under it, a few meters apart. |
| 7. Where the gravel is | "One short gravel patch at the end of a taper pushes the tuned driver over the lane line on both sides." (Q108 A) | by the patch's place | tuned: no patch (line) vs with the patch (dots) | Same taper and driver as step 6; only the gravel changes: the shoulder is paved and one 20 m patch lies across the road. The patch steps along every 5 m, each place a new run, one dot per run. |
| 8. The gentle driver, same patch (D096) | "The gentle driver crosses the same patch and stays in its lane." | by the patch's place | tuned vs gentle, with the patch | The gentle driver's dots join the tuned driver's: its error stays flat below the lane line while its friction use climbs; the tuned driver's friction use is pinned at the limit and its error jumps. |
| 9. Softer tires | "If gravel also softens the tires, even the gentle driver leaves its lane toward the shoulder on the shortest taper." (Q108 A) | along the road | gentle on gravel: grip-only vs softer tires | The gentle driver on the 20.6 m gravel taper twice: grip-only tires (blue) and softer tires (purple, cornering stiffness scaled with μ, `StiffnessReferenceFriction`, D090). The purple error crosses the shoulder-side line (−0.96 m) at the second taper's end, although it uses less grip than the blue one. The tuned driver's line from step 6 stays in grey. |
| 10. What it means | "On standard tapers both drivers handle gravel; very short tapers push them out toward the shoulder edge, never toward the cones." (Q108 A) | by taper length | tuned on gravel vs gentle on gravel with softer tires | The two cases that leave the lane, against taper length; tapers shorter than the shortest where every case stays in its lane (30 m since D209's tires; 25 m before) are shaded. A note: which tire model is closer to real gravel needs tire data. It stays until a key press, a click or the figure is closed (5 s under `matlab -batch`). |

Pace: at least 2 s per step (`demoPauseSeconds`, EDIT HERE, as in the other demos); the animations play at 4 times real time (EDIT HERE).

### 4.1 Storyboard, step by step

*A mock-up of the figure at the end of each step, drawn from the study's saved runs (no new simulation) by Claude's scratch script `claudeRun_W061_storyboard.m`, 2026-12-08; round 2 (12:39) after Sean's 12:24–12:28 notes; round 3 (13:36) adds step 8 (Sean 13:24); round 4 (2:56 PM) after Sean's 2:01–2:48 PM notes (D097–D099). The demo itself will simulate; its own screenshots replace these after the build. Five steps also have an animated GIF.*

**Step 1. The work zone.** Road only. The paved road, the cones (orange squares, every 20 ft, on the left edge of the coned lane) and the path to follow (thin black). The unused left lane is cut to a third; green below the shoulder is off the road.

![Step 1: the road with a paved shoulder, cones and the path to follow](../Images/script_demo_VD_workZoneGravel_step1.png)

**Step 2. Two drivers.** Road only. The shoulder turns to gravel. Both drivers sit just before the first corner, each with its look-ahead point: the tuned one 5 m ahead, still on the straight; the gentle one 15 m ahead, already past the corner, so it starts turning sooner.

![Step 2: the shoulder is now gravel; the two drivers and their look-ahead points](../Images/script_demo_VD_workZoneGravel_step2.png)

**Step 3. The standard taper, driven.** The animation: a camera follows both cars at true scale, 4 times real time, each with its look-ahead point and that point's offset from the path. The two cars overlap almost the whole way (section 7.4).

![Step 3 animation: the tuned (red) and gentle (blue) cars drive the gravel-shoulder work zone, camera following](../Images/script_demo_VD_workZoneGravel_step3.gif)

The end of step 3: both traces, and under them, lined up with the map, how far each car is from its path and how much grip it uses. Both stay far below the lane line and the limit. The tuned driver uses more grip at each taper corner (0.55 against 0.2) but stays closer to its path.

![Step 3: both traces on the standard taper; error and friction use along the road](../Images/script_demo_VD_workZoneGravel_step3.png)

**Step 4. Shorter tapers.** The tuned driver only, paved shoulder against gravel shoulder. The animation: one frame per taper, from 82.3 m down to 20.6 m; the road is redrawn each time and the charts fill in from left to right.

![Step 4 animation: the taper shortens frame by frame while the charts fill in](../Images/script_demo_VD_workZoneGravel_step4.gif)

![Step 4: the tuned driver at 20.6 m, earlier tapers faded; paved vs gravel by taper length](../Images/script_demo_VD_workZoneGravel_step4.png)

**Step 5. The worst case.** The paved line goes grey; tuned against gentle on gravel; the 20.6 m points circled, the taper every later step uses.

![Step 5: tuned vs gentle on gravel by taper length; the 20.6 m points circled](../Images/script_demo_VD_workZoneGravel_step5.png)

**Step 6. The worst case, driven** (D095). The same camera as step 3, now on the 20.6 m taper: the tuned car (red) steers by a point only 5 m ahead and swings past the end of the first taper, off the shoulder's edge; the gentle car (blue), steering by a point 15 m ahead, turns earlier and stays in.

![Step 6 animation: both cars on the 20.6 m taper, gravel shoulder, camera following with look-ahead points](../Images/script_demo_VD_workZoneGravel_step6.gif)

The end of step 6, the stack along the road: the tuned car's friction use passes the limit just after the end of the first taper (circled), and its error peaks a few meters later (1.30 m, circled), where the map circles its worst moment. The gentle car stays below the limit and inside the lane.

![Step 6: the tuned car's worst moment circled on the map, in its error and in its friction use](../Images/script_demo_VD_workZoneGravel_step6.png)

**Step 7. Where the gravel is.** Same 20.6 m taper, tuned driver only (the text box and the road title say so); the shoulder is paved and one 20 m patch lies across the road. The animation: the patch steps along, every 10 m shown (every 5 m simulated), each place a new run, one dot per run in each chart; the red trace is the run with that patch, the grey one the run with no patch (red lines in the charts). The car leaves its lane only when the patch covers the end of a taper; there its friction use is above the limit.

![Step 7 animation: one gravel patch moves along the 20.6 m-taper road; one dot per run fills the charts](../Images/script_demo_VD_workZoneGravel_step7.gif)

![Step 7: the patch at its worst place, over the end of the first taper; the charts complete](../Images/script_demo_VD_workZoneGravel_step7.png)

**Step 8. The gentle driver, same patch** (D096). Step 7 repeated with the gentle driver only (blue): the same patch stepping along, each place a new run. Its blue dots join the red ones. In the error row they stay flat, between 0.73 and 0.80 m, below the lane line. In the friction row they climb from 0.41 to 0.73 where the patch covers a taper: the gravel took grip the gentle driver had to spare. The tuned driver, already near the limit with no patch, had none to give, so its error jumped instead.

![Step 8 animation: the same patch moves along, now with the gentle driver; its blue dots join the red ones](../Images/script_demo_VD_workZoneGravel_step8.gif)

![Step 8: tuned vs gentle with the patch, error and friction use by where the patch is](../Images/script_demo_VD_workZoneGravel_step8.png)

**Step 9. Softer tires.** Back to the 20.6 m gravel taper, gentle driver only, run twice: grip-only tires (blue) and tires whose cornering stiffness drops with the grip (purple). Along the road, the purple error is larger after both taper ends and crosses the lane line at the end of the second, although the purple friction use is lower than the blue. Softer tires need a larger slip angle for the same force, so the car falls behind its path before the grip runs out. The tuned driver's line from step 6 stays in grey.

![Step 9: the gentle driver with grip-only and with softer tires, along the road](../Images/script_demo_VD_workZoneGravel_step9.png)

**Step 10. What it means.** Back to taper length: the two cases that leave the lane (tuned on gravel; gentle on gravel with softer tires). Every case simulated stays in its lane at 30 m and longer (25 m before D209's softer tires); shorter is shaded. The figure that stays on screen.

![Step 10: the two lane-leaving cases by taper length, short tapers shaded](../Images/script_demo_VD_workZoneGravel_step10.png)

What the storyboard taught (for the build):
1. With the headline at the top, the panel titles can say what is shown (drivers, taper, road, x-axis) and the claim is read first.
2. Two lines per chart (D097) and a short claim (D098) make each step readable at a glance; round 3's six-line legends and its two-axis bottom row were not (Sean 14:01).
3. Step 3's cars at true scale nearly hide each other; that is honest (7.4), and the stack under the map now carries the numbers. Step 6 then shows the same view where they differ.
4. Claims fit one line (at 105 characters); the subheader takes up to two.
5. Round 1's patch step (41 m taper) changed taper, gravel and drivers at once, and the 5 cm changes it made could not be seen (Sean 12:27). Changing one thing per step fixed it (D093).
6. Legends outside the plots, each row the same width: the charts' X lines up with the map's, and no legend hides data (round 4).
7. Stacking error over friction use on the road's X shows cause, then effect: friction use reaches the limit at the end of the taper, and the error peaks a few meters later (step 6). Side-by-side charts against taper length could not show where (D099).

## 5. What it simulates, and how long it takes

Everything is simulated live, with nothing saved: the points appearing in the charts are the evidence being gathered, so the waiting is part of the story. Each run is `fcn_VD_dt7dofRK4` with brush tires, `RoadSurface`, the lookAheadP steering controller, and `fcn_VD_controllerDriverSpeedProportional`, 0.01 s steps, about 25 s of driving.

| Step | Runs |
|---|---|
| 3 | 4: two controllers on each shoulder, MUTCD taper |
| 4 | 32: eight more tapers (70, 60, 50, 41, 35, 30, 25, 20.6 m), two controllers, two shoulders |
| 5, 6 | none: step 4's 20.6 m runs, circled, then replayed |
| 7 | 57: the patch every 5 m along the 20.6 m-taper route, tuned controller (the all-paved run is step 4's). Every 10 m missed the worst place (1.29 m instead of 1.41 m) |
| 8 | 57: the same, gentle controller (D096; 37 s, scratch `claudeRun_W061_patchShortGentle.m`) |
| 9 | 18: nine tapers, two controllers, gravel shoulder with the stiffness scaled |

About 168 runs at 0.71 s each (median of 58 runs; slowest 1.26 s; measured 2026-12-08 by `claudeRun_W061_demoCheck.m`; the 57 tuned patch runs took 44 s, the 57 gentle ones 37 s): about 2 minutes of computing, as estimated at design. **As built** (hidden run under `matlab -batch`, 2026-12-08 approx. 4:30 PM): 253 s in all, about 4 minutes of it simulating and drawing, because the demo draws the charts as the runs come in; with the 2 s pauses and the two camera animations, about 5 minutes. The menu line says "about 5 min". EDIT HERE: the taper list, the patch step, the playback speed, the pause.

## 6. What it needs from the library

1. **A standard work-zone path** (new, in `fcn_VD_fillStandardReferencePath`, with tests): `'workZoneShift'`, built from the speed, the shift and the work-area length. The taper length defaults to the MUTCD shifting taper, L/2, where L = W·S for S ≥ 45 mph and W·S²/60 below (W in ft, S in mph). The info output returns the taper corners and the cone positions (spacing default 20 ft, offset half a lane width). Tests: 45 mph and 12 ft give 82.3 m; the cones lie half a lane from the path, 6.1 m apart. The study built this path inside its scratch script, and the demo-design guide puts helpers in `Functions/`, with tests, not in demos.
2. Already in the library: `fcn_VD_dt7dofRK4` (`RoadSurface`, `StiffnessReferenceFriction`), `fcn_VD_fillStandardRoadSurface` (`gravelShoulder`, `icePatch`), `fcn_VD_pathTrackingError`, the lookAheadP controller, `fcn_VD_controllerDriverSpeedProportional`.
3. **The menu:** one row in the EDIT HERE list of `Functions/Demos/fcn_VD_demoRunExample.m`; its test 20001 then covers it.

## 7. What Claude changed in Sean's outline (2026-12-08 09:44)

1. **7.1 Names.** "Paved shoulder" and "gravel shoulder", never "dry". Each step draws only the road its cars are on; the paved-shoulder results live in the charts. This answers Sean's note that the study's top plot looked as if every car drove on gravel.
2. **7.2 The setup is two beats** (steps 1 and 2): first the layout, then the shoulder turns to gravel, so the viewer sees the comparison being set up.
3. **7.3 The animation fills the first chart points** (step 3), so the charts are not a new idea in step 4.
4. **7.4 An honest note on step 3:** at the standard taper the two cars differ by about 5 cm, so they nearly overlap. That overlap is the evidence for "gravel changes little". The camera at true scale shows it honestly; a stretched view would exaggerate it.
5. **7.5 Sean's step 4 is split in four:** the worst case circled (step 5), the worst case driven (step 6, D095), the moving patch on the same taper with the tuned driver (step 7, D093), and the same with the gentle driver (step 8, D096).
6. **7.6 Charts:** taper axis reversed, error axis linear, the lane line at 0.96 m.
7. **7.7 Assertions computed from the runs** (section 2, item 2).
8. **7.8 Controller colors:** red and blue, not red and green (D091).
9. **7.9 Live simulation, about 2.5 minutes:** "simulates and presents" (Sean). The menu line says so, as the controller-search option already does ("about 4 min").
10. **7.10 The patch step's taper and the claim "error follows friction use":** checked before writing (scratch `claudeRun_W061_demoCheck.m`, tuned controller, a 20 m patch of μ 0.40 moved along the route). "Almost perfectly correlated" (Sean) is too strong; the assertion gives the measured r instead.

    | Taper | Tires | Peak error, patch anywhere | Worst patch place | r (error, friction use) |
    |---|---|---|---|---|
    | 41 m | friction only | 0.078 to 0.134 m | a taper corner | 0.93 (57 places) |
    | 41 m | stiffness scaled | 0.078 to 0.233 m | the first corner (X 90–110) | 0.87 |
    | 20.6 m | friction only | 0.48 to 1.29 m | X 110–130, the first taper's end | 0.81 (29 places) |
    | 20.6 m | stiffness scaled | 0.48 to 1.30 m (the 0.48 not rerun since D209) | X 110–130 | 0.85 |

    At 20.6 m the tuned car already uses 95% of the grip on an all-paved road, so its friction use is pinned near the limit (0.95 to 1.10) while the error swings from 0.48 to 1.29 m. There the patch still decides whether the car leaves its lane (it does, with the patch on either end of the first taper), but "error follows friction use" is weaker. At 41 m, where gravel just starts to matter, the two curves move together. Round 1 used 41 m (D092); round 2 moved it to 20.6 m (D093, replacing D092), so the patch step follows the worst case with only the gravel changed. Its headline therefore claims where the gravel matters, not "error follows friction use". Rerun every 5 m (scratch `claudeRun_W061_patchShort.m`): 0.48 to 1.41 m, past the lane at 6 of 57 places, every one covering the end of a taper; r = 0.82. The gentle driver on the same 20.6 m taper (step 8, D096; scratch `claudeRun_W061_patchShortGentle.m`): 0.73 to 0.80 m, never past the lane; friction use 0.41 to 0.73; r = 0.74. (The r = 0.93 agreement at 41 m above was the tuned driver's, not the gentle driver's.)
11. **7.11 Tire model:** friction only for the story, then a twist step with softer tires (step 9; D090).
12. **7.12 Which driver, at every step** (D093) and **look-ahead points** (D094): section 3.
13. **7.13 The storyline after round 4** (D097–D099). Each step now compares one pair, so the story reads as a chain of before-and-afters:
    - paved vs gravel shoulder, for the tuned driver (step 4): gravel hurts tight tuning;
    - tuned vs gentle driver on gravel (step 5): gentle tuning copes;
    - softer tires, gentle driver (step 9): softer tires break even the gentle driver;
    - the conclusion (step 10) answers the goal question directly.

    Round 3's step 9 claim ("every driver is hurt, even on the standard taper: 0.045 → 0.083 m") was true but invisible: 4 cm on a chart scaled to 1.5 m. Its point, that softer tires make things worse, shows plainly only at the short taper, where it decides whether the gentle driver stays in its lane.
14. **7.14 What the sign shows** (round 5, D100). Numbers rerun 2026-12-19 from the demo's own stored runs (`Data/demoData_workZoneGravel.mat`, rebuilt that night and identical to the runs made with D209's tires; Claude's scripts `claudeRun_card1_numbers.m`, `claudeRun_card1_cones.m`):
    - **Gravel shoulder, 20.6 m taper (steps 5, 6, 9, 10): every lane departure is toward the shoulder.** Tuned −1.30 m, gentle −0.91 m, gentle with softer tires −1.34 m. Toward the cones: tuned +0.70 m, gentle +0.83 m, gentle with softer tires +0.85 m, all inside the 0.96 m line.
    - **The gentle driver cuts toward the cones.** Looking 15 m ahead, it turns early and comes within +0.83 m of its path on the cone side (0.12 m from the cone line); the tuned driver +0.70 m.
    - **The patch (step 7) sends the tuned driver over both lines:** 4 patch places toward the shoulder (to −1.40 m), 4 toward the cones (to +1.38 m). Three of the cone-side peaks are at car X 304.4–307.1 m, past the last cone (X 288.1 m), with the patch at X 280–290 m (the end of the second taper): there the car crosses into the open left lane after the work zone. **The fourth is beside the cones:** with the patch at X 95 m (the start of the first taper) the car peaks +0.97 m at X 114 m, 0.02 m over the line, about 0.20 m from the nearest cone (rough clearance: the CG's distance to the nearest cone, less half the track; yaw and cone size ignored). Before the D209 tires all cone-side peaks were past the last cone; the demo's step 7 narration, computed, drops its "past the last cone" note by itself. With no patch the clearance is 0.73 m; the gentle driver's smallest, over every patch place, 0.32 m.
    - **The gentle driver on the patch (step 8)** stays inside both lines: +0.91 / −0.91 m (no patch +0.83 / −0.83 m).
    - Peak friction use never passes 1.12 (largest of all runs 1.119), so the 0 to 1.2 axis clips nothing.
    - Step 10's claim "never toward the cones" is about the taper cases (steps 4, 5, 9), which it checks; the patch runs of step 7 are not among them.

## 8. Plan

1. Sean reviews storyboard round 4 (section 4.1). Q097 to Q107 answered (D090, D091, D093, D094, D096–D099; D092 replaced); Sean 12:28: "The rest of the storyboard looks fine. Overall, this is a really well done demonstration."
2. DONE (4:49 PM): `'workZoneShift'` in `fcn_VD_fillStandardReferencePath`, with its tests (TESTs 20008–20010, PASS).
3. DONE (4:49 PM): `script_demo_VD_workZoneGravel.m`, following section 4 (round 5); its menu row (key 14); the demo-flow table (`Documentation_VDClass_DemoFlow.md`) updated.
4. DONE: a hidden run under `matlab -batch`; its peak errors match the storyboard's runs within 0.0002 m. Kept as TEST 20017 in `script_test_fcn_VD_demoRunExample.m` (pause 0; checks the key numbers, the safe taper, the side of each departure, the final claim and that one figure is left).
5. T-step for Sean: pacing, clarity of each assertion, the colors and the cones.

## Tests for the user

(none yet: a T-step comes with the build, Plan step 5)

## Open questions

Key: options lettered, the recommended one first. Answers in parentheses.

### Question list

(none: Q097 to Q099 answered 2026-12-08 11:21, see the Change log)

## Change log

- 2026-12-08 10:07, Claude: first draft, from Sean's outline of 09:44 (five panels: setup, one animation with two controllers, effect of taper, worst case with a moving patch, conclusions; cones every 20 ft; a third of the unused lane shown; "dry" vs "gravel shoulder" unclear).
- 2026-12-08 approx. 10:08, Claude: checked the claim "peak friction use and peak lateral error are almost perfectly correlated" before writing it (section 7.10): r = 0.93 on the 41 m taper, 0.81 on the 20.6 m taper, so the assertion gives the measured r.
- 2026-12-08 11:21, Sean Brennan, in the chat (clicked choices), asked during design:
  - Q097 (which gravel tire model?): "A: Friction, then twist (Recommended)". Friction only for the story; step 7 adds the stiffness-scaled runs (D090).
  - Q098 (controller colors?): "A: Red and blue (Recommended)". Tuned red, gentle blue (D091).
  - Q099 (which taper for the moving patch?): "A: 41 m taper (Recommended)" (D092). Other options were 20.6 m (r = 0.81) and both.
- 2026-12-08 11:56, Claude (Sean 11:56: "Yes, add it"): the study's summary figure is embedded in section 3, as a test of whether embedded images show in Markdown previews. The copy was first put in `Images/`; at 11:58 Sean saw no image in VS Code's preview ("the relative path is not yet defined") and asked for it beside this file, so it was moved to `Documents/script_demo_VD_workZoneGravel_study.png` (193 KB), linked by its bare name. Result (12:07, Sean): it shows in VS Code's preview and in the Claude app's file pane. At 12:07 Sean asked for the GitHub-style test: the image is back in `Images/`, linked as `../Images/script_demo_VD_workZoneGravel_study.png`. Result (12:09, Sean): the app's pane shows it through the relative path too; docs are now written as GitHub-ready previews with embedded figures (L013).
- 2026-12-08 12:19, Claude (Sean 12:12: "feel free to add any additional images into the MD file [...] stage panel by panel [...] the Markdown previewer could even support animated GIFs"): section 4.1, a storyboard of eight stills and three GIFs (steps 3, 4, 6), drawn from the study's saved runs; `Images/script_demo_VD_workZoneGravel_step*.png/.gif`, 75 KB to 1 MB each, about 3.3 MB in all. Drawing it moved the assertion from the panel titles to the figure's headline (section 2, items 1 and 4), and put step 7 back on the standard taper (the first draw still showed step 6's patch).
- 2026-12-08 12:20, Sean Brennan: the preview, left open, updated by itself with the new images after Claude's edits.
- 2026-12-08 12:22, Sean Brennan: the animated GIFs play in the preview.
- 2026-12-08 12:24–12:28, Sean Brennan, reviewing storyboard round 1:
  - 12:24: "After step 5, where the worst case is shown, it would be good to repeat an animation similar to step 3, where the differences between the two vehicles can now be seen." → new step 6, the worst case driven; steps 6–8 became 7–9 (D095).
  - 12:27: "Step 6 is still a little bit confusing. Is the vehicle simulation being repeated as the gravel is slid sideways? [...] Is this the same controller? I think we need to be very clear on which controller is being used. At each of the steps. I'm even wondering if we should be plotting the look-ahead point like we did in the earlier demo." Claude's answer: yes, each patch place was a new run, with the tuned driver, but on a 41 m taper and with a patch instead of the shoulder, so three things changed at once, and the changes (5 cm) could not be seen. Q100 (where should the patch step run?): "A: 20.6 m, after the worst case (Recommended)" (D093, replacing D092). Q101 (draw look-ahead points?): "A: Yes, in every animation (Recommended)" (D094).
  - 12:28: "The rest of the storyboard looks fine. Overall, this is a really well done demonstration." and "Go ahead and get the round 2 edits integrated, and we can review again when ready".
- 2026-12-08 12:39, Claude: storyboard round 2 (section 4.1). New: step 6 and its GIF; step 7's patch on the 20.6 m taper, rerun every 5 m with traces (scratch `claudeRun_W061_patchShort.m`, 44 s); look-ahead points; "Showing:" road titles; a text box listing only the drivers on screen; green "off the road" below the shoulder; headlines wrapped. Step 2's headline now names the look-ahead distances as well as the shoulders.
- 2026-12-08 1:24 PM, Sean Brennan: "For the slide through case, currently panel 7, wondering if we should include the gentle case here also [...] Thinking we should have another panel between 7 and 8, that's basically saying, now let's repeat the gravel test with the gentle controller [...] What does Claude think?" Claude agreed, and noted that the r = 0.93 agreement Sean recalled came from the tuned driver on the 41 m taper, not the gentle driver. Q102 (repeat the patch test with the gentle driver?): "A: Yes, as a new step 8 (Recommended)" (D096).
- 2026-12-08 1:36 PM, Claude: storyboard round 3. New step 8 (gentle driver, same patch; 57 runs, 37 s) with its GIF; the bottom row holds both drivers (solid error, dotted friction use, a pale no-patch line each) with its legend moved clear of the points; old steps 8 and 9 renumbered 9 and 10; step 10's headline names the grip margin. Sections 3, 4, 4.1, 5, 7.5, 7.9 to 7.11 and 8 updated.
- 2026-12-08 2:01–2:48 PM, Sean Brennan, reviewing round 3:
  - 2:01 PM, on step 9: "it isn't clear what the term [right] means in the bottom plots legend. And there's so much data on the bottom 3 plots that it's very hard to understand what the point of the plot should be. [...] Was expecting this panel to really just show two different traces. One the vehicle with soft tires, 2 the vehicle with regular tires. [...] the inference here is to use the gentle driver. [...] Nearly all of this title is technical details, that really should be subheader level. And the main point of the plot that, allowing friction to reduce both the peak force and the cornering stiffness causes worse behavior. That point is very much lost. Some of these simplification issues overlap into other plots. [...] Especially with simple assertions, most of the evidence simply needs to be a before and after comparison."
  - Q103 (two lines per chart?): "A: Two lines, rest faint (Recommended)" (D097). Q104 (short claim plus subheader?): "A: All steps (Recommended)" (D098).
  - 2:07 PM (answering Q105, the bottom row): stack the road, then lateral error, then friction use, and replace the middle charts; "Claude's inputs and thoughts here could be very useful!"
  - Q106 (layout): A, amended: "these panels ONLY appear where they are generated (Step 4) [...] The middle error vs taper and peak friction vs taper plots would then disappear thereafter, after panel 5 'tags' the areas we will look at hereafter. All plots afterwards, except conclusions, use the short taper anyway. What does Claude think?" Claude's reasoning was given in the chat at 2:14 PM (the stack on the road's X shows cause and effect; the taper charts only in steps 4, 5 and 10; the road X for the driven steps; one dot per run for the patch steps).
  - 2:14 PM: "Sean wants Claude's thoughts here. Not redraws." 2:48 PM, Q107: "Q107 go. Good reasoning overall." (D099)
- 2026-12-08 2:56 PM, Claude: storyboard round 4 (section 4.1), from a rewritten `claudeRun_W061_storyboard.m`: per-step layouts (section 3), two bold lines per chart, short claims with a subheader, legends outside the plots. Steps 4, 5, 9 and 10 compare new pairs (section 7.13). Sections 2, 3, 4, 4.1, 7 and 8 updated.
- 2026-12-08 4:02 PM, Sean Brennan, reviewing round 4: "Overall, the plots look good." Friction use y-axis 0 to 1.2 on every panel; error plotted signed from −1.5 to 1.5, with the upper line for the cones and the lower one (about −0.9) for the shoulder: "departure into the shoulder is much more forgiving, usually [...] But departure into the cones represents colliding with a known object and that object flying into the work zone, potentially injuring or killing someone." "Please keep this panel set available as a concept in case we need to rewind to this after we see the error plot results." (D100)
- 2026-12-08 4:12 PM, Claude: storyboard round 5 (section 3; findings in section 7.14). Round 4's script and 16 images copied to `Project_VDClass\backups\2026_12_08_W061_storyboard_round4_absError\`. Sean (4:10 PM): some figure windows showed on the desktop during the run; the script now makes its figures with `'Visible','off'` by name and checks after every export and GIF frame (L014).
- 2026-12-08 4:12 PM, Sean Brennan, Q108 (should the claims name which side a car leaves on?): "A: Name the side (Recommended)". Claude reworded steps 6, 7, 9 and 10 (section 4), each wording still chosen by the code from the run values, and redrew (approx. 4:16 PM; the check found no figure turned visible).
- 2026-12-08 4:34 PM, Sean Brennan: "This looks great! Let's push this into the demos now as a release. [...] we can look at the visibility bug later. It's a known issue with the kit agent."
- 2026-12-08 4:49 PM, Claude: built (Plan steps 2–4). The demo simulates live and picks each claim's wording from the run values, as the storyboard did; the storyboard images in `Images/` stay as this file's pictures.
- 2026-12-19 2:53 AM, Claude (W132, card #1, unattended batch): section 7.14 rerun from the demo's stored runs with D209's tires. New: a fourth cone-side crossing on the patch, beside the cones (patch at X 95 m, peak at X 114 m, 0.02 m over the line, about 0.20 m from a cone); the other numbers moved a little (gentle +0.83 m toward the cones, was +0.73). Step 10's shading reads 30 m (section 4 table). The demo's own panel check PASS.
- 2026-12-23, Claude (W147, W148): solid lines only. The storyboard's 10 pictures and 5 animations (section 4.1) redrawn from the same saved runs of 2026-12-08, so their numbers did not change; the study's summary figure (section 3) is left as it was.

## Sources

- W061 study: `Project_VDClass\scratch\W061\W061_workZoneGravel.md` and its figures `W061_summary.png`, `W061_stiffness.png`.
- Demo-design guide: Templates repo, `Documents/Documentation_Templates_DemoScripts.md` section 3 (read 2026-12-08).
- MUTCD 2009 Part 6, Figure 6C-2 and Table 6C-4: taper L = WS for S ≥ 45 mph, WS²/60 below; shifting taper L/2 (cited in the study).
- Assertion-evidence: Michael Alley, *The Craft of Scientific Presentations* (Claude's knowledge, not re-checked here).
- `script_demo_VD_trackOneSetting.m`: the camera that follows the car (reused for steps 3 and 5).
