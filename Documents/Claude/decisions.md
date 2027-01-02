# Decisions: VDClass
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-03 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-03 03:46 ET · Sean Brennan
"Q003 (A)": approve `C:\Users\snb10\Desktop\Claude\Project_VDCore\scratch\VDClass_baseline\` (read only), so Claude can copy VDCore's W038 inventory and runners into `Project_VDClass` for W001. Sean adds the folder to CLAUDE.local.md "Approved folders" (only the user adds to that list).  ← Q003
Why: reuse VDCore's work instead of rebuilding the inventory.
Affects: W001, CLAUDE.local.md.

## D003 · 2026-12-03 03:50 ET · Sean Brennan
"Q004: A": the PID's memory is a discrete controller state, updated once per sample (zero-order hold), passed in and out by the closed loop: `[steeringAngle, controllerState] = f(vehicleState, controllerState, referencePath, controllerParameters, deltaT)`. Controllers with no memory keep working with an empty state.  ← Q004
Why: matches the closed loop's per-sample steering hold, and the Simulink block can do the same at its sample time, so MATLAB and Simulink stay comparable at 1E-6.
Affects: W019; fcn_VD_st2dofClosedLoopRK4, fcn_VD_st2dofClosedLoopSimulink, mdl_VD_st2dofClosedLoop, the controller interface in fcn_VD_steeringLookAheadController's header.

## D004 · 2026-12-03 03:52 ET · Sean Brennan
"Q005: Neither - only MATLAB closed loop variants needed hereafter for rest of semester as priority. st2dof is highest importance and MVP (minimum viable product), others can be added as become avilable."  ← Q005
Meaning, as Claude reads it: for the rest of the semester, closed-loop work is MATLAB only; no Simulink twins are required. st2dof is the first priority and the MVP; closed loops for other models come when they are ready.
Why: (Sean's words above.)
Affects: W019 (MATLAB only; the existing st2dof Simulink closed loop is not extended to the PID), W001 (the st2dof Simulink placeholder tests are no longer needed for W019), W021 and the Simulink half of W022 (moved to Parked), W013 (lower).

## D005 · 2026-12-03 04:10 ET · Sean Brennan
"let's start PID without any of the memory elements. Or more specifically, with only the proportional term. Even tuning this may give the students a lot of insight. About the controller behavior and, as well, this term dominates the steering reaction anyway."
Claude's note: the existing fcn_VD_steeringLookAheadController is already P-only (look-ahead 0 = P on lateral position at the CG). D003's controller-state design is kept for when I/D terms are added; not built now.
Affects: W019.

## D006 · 2026-12-03 04:10 ET · Sean Brennan
2.2: "I like the idea of the sister function but would rename it to be fill standard reference path. As the root words just to emphasize that the path is not something the vehicle is forced upon, but is steered toward." → `fcn_VD_fillStandardReferencePath`, its own one list of reference paths (README D1 spirit), separate from fcn_VD_fillStandardTestCase.
Affects: W019.

## D007 · 2026-12-03 04:10 ET · Sean Brennan
2.3 path shapes. Lane change: "by definition, is exactly a 12-foot amplitude. Sideways shift. The travel speed is assumed to be 20 meters per second. And a standard lane change occurs over three seconds" (60 m); "Either could work. And 50 is slightly more aggressive and therefore a bit more interesting." 30 m is "very aggressive", to consider "if the 60-meter case has near perfect tracking". Corner: radius is the curb radius; "assuming roughly 15 feet as the curb radius, and 6 feet as the vehicle offset. That gives 21 feet, or approximately 7 meters radius." "The straight approach and exit distances look good" (50 m).
Claude's checks: 12 ft = 3.658 m; 21 ft = 6.40 m. Iowa DOT and TxDOT give 15–25 ft curb radii for passenger-vehicle intersections, so the path radius is about 6.4–9.4 m.
Affects: W019 (fcn_VD_fillStandardReferencePath), Q006 (corner speed).

## D008 · 2026-12-03 04:10 ET · Sean Brennan
2.4: confirmed (error at the CG's projection onto the path; look-ahead variant uses the look-ahead point); "Be sure to read the path library. on how to do these projections quickly." 2.5: "we're expecting to see students show that their vehicle can track a given reference path"; "a challenge to minimize the tracking error while moving around these intersections and curves"; "The goal is to get an example working in the VD class as step 2.5 that fully solves the homework." Later (not now): gain studies, obstacles. 2.6: does not apply; students use MATLAB only.
Affects: W019 (a worked example that fully solves HW1, with a tracking-error measure), fcn_VD_pathLateralOffset (read PathClass_v2026_06_01 projections first).

## D009 · 2026-12-03 04:20–04:22 ET · Sean Brennan
Lane change made by driving the kinematic bicycle with one period of sine steering, its amplitude adjusted for exactly 12 ft: "feed in a sine wave s an open loop steering input into the kinematic bicycle model and clip the sine wave at exactly the period ... The amplitude of the sine wave can be iteratively varied to find the one that gives exactly the 12-foot lane shift." (04:20; supersedes D007's half-cosine shape; default length now 60 m = "three seconds" at 20 m/s, 50 m still an option.) Corner speed: "Question 006. I agree with A. It's pretty aggressive, but does happen in the real world." → 6 m/s (04:22).  ← Q006
Affects: fcn_VD_fillStandardReferencePath (W019).

## D010 · 2026-12-03 04:45 ET · Sean Brennan
"lateral error should never get higher than about 1 ... if the tracking error is this large, then the vehicle is entering into another nearby lane. Good tracking controllers will usually get the error less than 30 centimeters, and sometimes as small as 10 centimeters or less ... if you see a situation where the amplitude exceeds 1 meter in tracking error, then the simulation should be stopped. It may be that proportional control just won't work, and we probably will need proportional derivative with at least a 2-second look-ahead distance."
Done: fcn_VD_st2dofClosedLoopRK4 option MaxLateralError (default Inf); sweeps use 1 m. Targets for HW1: RMS/max < 0.3 m good, <= 0.1 m very good.
Affects: W019; fcn_VD_st2dofClosedLoopRK4 and its test.

## D011 · 2026-12-03 04:53 ET · Sean Brennan
"Question 007. Let's keep it in the scratch area. Once it's developed here and working, we will move it over to the faculty repo that hosts the solutions to student assignments. The idea was to keep it next to the repo itself in case we had to do debugging of the functions alongside development of the homework solution. So this is just a temporary location for now."  ← Q007
Meaning: the HW1 worked example (full solution) stays in `Project_VDClass\scratch\` while developed; never committed to VDClass (public); later moved to the faculty solutions repo (via a change request, KIT-D049). VDClass gets only the tools.
Affects: W019, W025.

## D012 · 2026-12-03 04:54 ET · Sean Brennan
"Question 008. Typically, the performance is evaluated by the worst case error. Not by RMS error. RMS error is typically used when there's random noise or large amounts of small disturbances acting on the vehicle. And by worst case error, I mean the magnitude of the worst case error. The plots you are making are very useful, however. And note that one challenge in using the absolute value of the error is that the plots can become harder to interpret."  ← Q008 (in part: the smoothness half is Q009)
Meaning: gains are ranked by max |lateral error| (errorSummary.MaxAbs); RMS is reported but secondary; plots keep the SIGNED error.
Affects: W019 worked example (scratch), fcn_VD_pathTrackingError's plot title (lead with the worst case).

## D013 · 2026-12-03 05:03–05:06 ET · Sean Brennan
One controller for everything: "the value for look ahead for lane change has to be the same as the one for cornering. Either in distance or time ... This allows you to get a worst case behavior by taking the maximum of both of the situations ... we're not allowed to change the controller setting on the fly. It has to be the same type of controller at low speed, high speed, cornering, lane changes, etc." Higher speed: "take your best case settings ... around 0.5 seconds look ahead, or equivalently 10 meters ... And then double the speed of the vehicle"; expected "much larger oscillations ... it's likely you may not be able to find any proportional controller that would work." Tables: look-aheads ordered consistently, "put parentheses around the dependent value". Add "the simulation wall time ... what's the ratio of wall time to simulated time".
Q009 (oscillating gains) read as B from "something that we might want the students to notice": rank by worst case, show oscillation as a teaching point. (Claude's reading; Sean may correct.)  ← Q009
Affects: W019 worked example (scratch): score = max over scenarios {lane change 20 m/s, corner 6 m/s, lane change 40 m/s} of max |error|; corner not doubled (12 m/s on R 7 m is ~2 g).

## D014 · 2026-12-03 05:11–05:14 ET · Sean Brennan
Q010 correction: "option A is not technically proportional derivative control. Proportional derivative would be Kp times look ahead offset. Minus Kd times the derivative of the look ahead offset. Option A, however, represents another type of controller ... a variant of state feedback ... a set of constants times the set of states, which is the definition of a state feedback controller. I think if you try option A, you'll find that it works very well. But it would also be good to actually try the true definition of a proportional derivative controller on look-ahead offset."  ← Q010
Split of work: "This comparison of controller types. Gain settings. And look ahead distances is exactly what the homework would involve. The main goal of the repository of code would be to expose the different types of controller options as well as a clear and easy to use script that demonstrates the implementation of a few of these ... what is a good functional formulation for the controllers such that they could be switched out easily into the problem with minimal modification? ... The solution and analysis portion would reside in VD Core whereas the functionalization of the different controller strategies would live here."
Meaning: try (1) state feedback on look-ahead offset + heading error, (2) true PD on look-ahead offset (needs memory: D003's controller state). Then settle one swappable controller interface; VDClass gets the controller functions + a demo script; the comparison/tuning (solution) goes to VDCore (with D011: scratch until then).
Affects: W019; controller interface (fcn_VD_steeringLookAheadController, fcn_VD_st2dofClosedLoopRK4, and the Simulink closed loop that calls controllers by name).

## D015 · 2026-12-03 05:23 ET · Sean Brennan
"have one function acting as the steering controller where the type of controller is passed in by name as a variable ... there really is no need to have what might become dozens of different controllers sitting across dozens of different functions ... the controller state output of the steering function may need to contain the derivative term when the controller state has dynamics ... There needs to be a way of calculating the derivative portion of the differential equation so that it can be passed into the Runge-Kutta solver alongside the vehicle dynamic derivatives ... A good argument could be made that those derivatives should exist in the controller But another argument would be to keep them outside of the controller because they are very simple: a pure integrator or pure derivative."
Meaning: one controller function, type chosen by name; controller states with dynamics are integrated by RK4 together with the vehicle states (this is Q004's option B, so it would supersede D003's per-sample discrete state; confirm in Q011). Where the controller-state derivatives are computed: Q012.
Affects: W019 controller design.

## D016 · 2026-12-03 05:29–05:30 ET · Sean Brennan
05:29: "Don't forget that you're implementing a numerical solver. And not continuous time. That gives you the advantage of being able to approximate the derivative very easily; for example, with a single backward difference calculation ... it is a much cleaner implementation in terms of students looking at the code: the derivative is obvious. They would very quickly realize that for real-world data, the derivative term becomes very problematic due to its magnification of noise." And: "whenever you calculate the derivative term you don't want to include the derivative of the reference. Otherwise, step jumps in the referencing will give derivative calculations that go to infinity. You want the derivative term to instead be the derivative of only the negative of lateral position."
05:30: "Questions Q011 and Q012. A for both. We may have to revisit as you start to implement, and so don't feel constrained by this answer. It's just a first suggestion."  ← Q011, Q012
Done (Claude, 05:30–05:40), as Claude reads the two together: the backward difference makes the controller SAMPLED, so in practice Q011 went to B (D003's per-sample state, steering held over the step; the RK4-integrated version was written and replaced before it was tested). Q012 A holds: the one controller function updates its own states (it returns the next step's states; the closed loop only passes them along). PID: integral = running sum of e*deltaT; derivative = backward difference of the look-ahead point's sideways motion across the path (the path's own sideways position is not differenced, so a path jump gives no spike; a test checks this); first sample derivative 0; conditional-integration anti-windup.
Affects: fcn_VD_steeringController, fcn_VD_st2dofClosedLoopControllerRK4 (W019). Supersedes the RK4 half of D015.

## D017 · 2026-12-03 09:41 ET · Sean Brennan  ← Q014
"My suggestion is to build and externalize a driverAssessment function so that students can define scoring explicitly. My suggestion: let's define the test-passing behavior in that function using flags that get turned on/off, with flags carried in by structure." Example: each element of `structFlagsDriverAssessment` holds a start time, end time and threshold distance (test 1: settled within 5 cm between 7.2 and 9 s; test 2: within 20 cm for the whole run, times -inf to inf). "Call function to evaluate each of N tests. Output is a vector of pass/fail logical values (Nx1) and times of failure (Nx1 - returning nan if pass)". Inside, a loop calls a helper that does one test: `[flagPassFail, timeOfFirstFail] = errorAssessment(referenceTrajectory,actualTrajectory,startTime,endTime,thresholdToEvaluate)`.
Meaning: Q014 is answered by a new public scoring function (W026), not by a fixed score in the sweep. Allowed steering rates and amplitudes: Q016.
Affects: W019 sweep scoring; new W026.

## D018 · 2026-12-03 10:02 ET · Sean Brennan
"paths - these are series of XY(Z) points whose ordering implies direction and whose values imply positions in space. These are nearly always used to show locations that can be traveled or were traveled. trajectories - these are **time-space** specifications, e.g. not just where to go, but when. Trajectories MUST have a time component, and convention is tXY(Z) so that time is first column." "Please push these conventions into readmes (repo README.md and CLAUDE.md)."
Done 10:04: README guideline C8 (the one home), CLAUDE.md conventions and glossary point to it.
Affects: all naming; W027 (Claude's own new code uses "trajectory" for time-free series).

## D019 · 2026-12-03 10:02 ET · Sean Brennan  ← Q017
"Q017 Yes, with suggested mods as noted above." The mods: input 1 is `referencePath` by default; with an optional flag it is a reference trajectory, whose first column must be time, strictly increasing. Then a timing assessment is possible: "convert the measured trajectory XY into referencePath station coordinates (stations must have a reference). The each station in the measured trajectory will then have an associated measured arrival time. The arrival-to-station error is the difference between reference (or expected) arrival time versus measured arrival time." Example to go in the README: a vehicle that tracks the road perfectly but is "hesitant" and is hit by a closing garage gate: "This is NOT a good controller, yet assessment in path-only evaluation would not catch this."
Done 10:04: README section "Assessing Path and Trajectory Tracking" (marked as being built).
Affects: W026.

## D020 · 2026-12-03 10:09 ET · Sean Brennan  ← Q016
"Q016 suggests an input assessment system, just like previous discussion was on output assessment. This is a good idea. Defaults suggested look great. Answer is (A) but suggest, again, exposing the function. That said, nearly all tests will fail with error-type controllers because a sudden reference change = sudden spike in error = instantaneous rate violation. The way this is handled in practice is to tune the controllers with "controller" models (e.g. simple representations) but evaluate them with more real-world models, e.g. "evaluation" models (that include, in their models of allowable steering outputs: rate limits, amplitude saturation, sometimes even steering torque limits). I welcome ideas on how to do this. Personally, I think this moves to a "Someday" item for now, given the HW deadline."
Meaning: W026 adds a public `fcn_VD_inputAssessment` (one test on the steering input: angle or rate), called by driverAssessment like errorAssessment; defaults 30 deg and 30 deg/s road wheel. Controller-model vs evaluation-model: W028, Someday.
Affects: W026, W028, W010.

## D021 · 2026-12-03 10:19 ET · Sean Brennan  ← Q018
"Q018: A". The gain-tuning function goes public in VDClass `Functions/Controllers/`, as asked at 10:17; the homework grades the student's tuned result (and maybe the process) and accepts that students can run the tool.
Affects: W029.

## D022 · 2026-12-03 10:23 ET · Sean Brennan
"this repo is used mainly for research. It's rare that it is exposed to the class for classwork - indeed, this is the first time. So our mindset should be: what can we do to make this repo easier to use for people who need tools to simulate (and to a small extent in this repo, automate) a vehicle?" "several other repos exist that go very deeply into advanced steering control systems (MPC, speed- and friction-aware path planning, etc.), so we don't want or need to go too deep into controller design/development/tuning. We're just framing it out enough that the simulation toolset is exercised appropriately." "Please add these notes to the repo README".
Done 10:23: README intro and "About The Project" (Claude's earlier draft had called it a teaching library: corrected); CLAUDE.md Purpose points to it.
Affects: scope of W019, W028, W029; the HW1 assignment script itself belongs in VDCore (request §4), VDClass keeps general tools and a demo.

## D023 · 2026-12-03 10:32 ET · Sean Brennan  ← Q019
"Q019: let's keep the maneuvers less than 0.7 g for realism. That might require we turn down the speeds"
Done 10:35 (Claude): measured top speeds for 0.7 g: lane change (60 m, sharpest radius 156 m) 32.8 m/s; intersection corner (7 m radius) 6.9 m/s. So HW1: lane change 20 m/s (0.26 g) and 30 m/s (0.59 g), corner 6 m/s (0.52 g); the request's corner at 10 m/s (1.46 g) and the sweeps' lane change at 40 m/s (1.04 g) are out. Guard: fcn_VD_evaluateSteeringController warns above MaxLateralAccelerationG (default 0.7), with a test.
Affects: W029, HW1 maneuvers (VDCore change request).

## D024 · 2026-12-03 11:10 ET · Sean Brennan  ← Q020
"Q020 is hard. Let's start with (A) but let's add a W item to revisit that once the assignment is done, using several test vehicles." Students pick a production vehicle, "which has the nice effect of keeping students from being able to copy answers from each other and focusing the learning on process, not number-generation." "I'd actually suggest, more specifically, 2 x best worst-case error OR 10 cm, whichever is larger. The reason? 10 cm is the width of a lane marking and is also resolution error in position measurement of the vehicle, typically. So the HW goals are aligned with actually doing in-vehicle tests, not some arbitrary precision-guess from numerical sims."
Meaning: target X = max(2 x best worst-case error from fcn_VD_tuneSteeringController for the student's vehicle, controller type and look-ahead; 0.10 m). Revisit: W031.
Affects: W029, HW1 self-grading (VDCore change request).
11:12 (Sean): "Also, the HW scoring is pass/fail anyway, so having this as a gate works well."

## D025 · 2026-12-03 11:14 ET · Sean Brennan  ← Q002
"Q002: (A) for now. That method has been useful for me to catch some items before they are version-controlled"
Meaning: VDClass is in **owner commits** mode: Claude never commits or pushes; it prepares the commit message file (`Project_VDClass\commits\VDClass\`) and Sean commits in GitHub Desktop. Done 11:15: CLAUDE.md git-mode line changed. Left for Sean: copy `.claude/settings.owner-commits.json` over `.claude/settings.json` (Claude does not change its own permissions).

## D026 · 2026-12-03 12:08 ET · Sean Brennan  ← Q022
"Q022: A"
Meaning: Claude writes two design notes before any code, the tire-model note first (HW2 needs it), then the road-surface note: 1. read the existing tire functions and request `from_VDCore_2026-12-03_b.md` §1–2; 2. `Documents/Documentation_VDClass_TireModels.md`; 3. `Documents/Documentation_VDClass_RoadSurface.md`; 4. Sean reviews, then build.
Affects: W032, W030, W016.

## D027 · 2026-12-03 23:57 ET · Sean Brennan  ← Q026 (asked in the chat 23:41; Q027 dropped with it)
"To be clear, the HW skeleton should not be named this way. It's actually intended to be a demo of steering controller tuning and selection. The VDClass library is the source for the vehicle simulation codes, not recipient. ... it's likely that the HW assignments in VDCore will change; major changes are planned for as soon as 2 weeks from now. Leaving this marked as "homework" or anything of the sort in VDClass becomes very confusing as there's an implied source, but the source could soon be missing. ... it is usually the bottom-most level that many other VD repos build from. Seems to me the question we need to ask is: what makes a good demo of the VDClass workflow? My suggestion is to actually build a flow chart that represents how the signals actually flow in a simulation, and set up the demonstration "flow" accordingly."
Meaning: nothing in VDClass names or points to a homework (no "HW", no assignment numbers); demos are named for what they show (e.g. steering-controller tuning and selection). VDClass is the bottom layer: it depends on no course repo. The demo menu follows the signal flow: input maneuvers → driver-like controllers → chassis models → plotting; a second diagram opens up the chassis model (RK solver). Supersedes the "HW1 skeleton" framing of the 23:41 proposal.
Affects: W033 (new), script_demo_VD.m, README, W029/W025 wording.

## D028 · 2026-12-04 00:16 ET · Sean Brennan  ← Q028
"Q028: (A) great question and exactly right suggestion"
Meaning: the signal flow has a fifth stage, Assessment (pathTrackingError, driverAssessment and its parts, evaluate/tune), after the chassis model and beside plotting; tuning loops back through the driver.
Affects: W033 diagrams and menu; README.

## D029 · 2026-12-04 00:16 ET · Sean Brennan  ← Q029
"Q029: (A) but with some mods based on target of this repo: to show off modeling tools
* Student options
   * a1 vs a2 vs a3 to demo effects of increasing model complexity, given exactly the same inputs
   * a-b-c to demo whole workflow path on one model (st2dof is fine)
   * at least one a-A comparison, where a is RungaKutta and A is Simulink implementation of same
* Dev options:
   * variants of a1, a2, a3 such as: many different tire models compared e.g. t1 vs t2 vs t3, many different driver controllers e.g c1 vs c2 vs c3, Etc. The goal is to show depth of the subcategories
   * environment and externalities - showing ability to include pavement
   * real-time implementation toolsets - showing ability of transform methods to easily handle maneuver tree calculations
(NOTE: the nice thing about this menu system, unlike a GUI, is that it's very easy to modify.)"
Diagram notes (same message): save the diagrams for the README when done. Top: add Assessment next to plotting; functions as italic text under each block, not blocks. Bottom: "Driver output" is confusing (it is an input there): e.g. "from Driver block"; keep signals out of blocks, as text, so "state at step k" is not mistaken for a function; show k+1 → k with a connector from bottom back to top labelled e.g. "save data and advance by one time step", or put the "becomes step k" mark on it.
Affects: W033.

## D030 · 2026-12-04 00:22 ET · Sean Brennan  ← Q030
"Q030 (A) agree. We can add more later, as we test/refine them"
Meaning: the a1/a2/a3 model ladder is point mass, kinematic bicycle, st2dof, all with the same steering and speed; st5dof, dt7dof and others join later.
Affects: W033, `Documents/Documentation_VDClass_DemoFlow.md` section 3.1.

## D031 · 2026-12-04 00:22 ET · Sean Brennan  ← Q031
"Q031 (A) completely agree."
Meaning: build order: steering-controller tuning and selection (`c`) first, then the a1–a3 ladder, then `A` (RK4 vs Simulink), then the menu around them, then the programmer demos.
Same message: "can Claude update the README for the repo with the flow chart assets? These are very useful for the human users (students esp.) to understand the inner workings and function dependencies". Done 00:22: README section "How a simulation works".
Affects: W033, README.

## D032 · 2026-12-04 00:24 ET · Sean Brennan  ← Q032
"Q032: A"
Meaning: README "About The Project" no longer mentions a course or its homework (reworded 00:24: VDClass is the bottom layer other vehicle-dynamics repos build on, depending on none of them). Guideline C2's "In this repo and its homework" stays for now: the guidelines are shared word for word with VDCore and 2026Fall, so Sean changes all three together later.
Affects: README.

## D033 · 2026-12-04 00:26 ET · Sean Brennan  ← Q033
"Q033: I'd separate out the types of sources explicitly. Maneuvers produces two arrows: 1) paths and trajectories - these feed into steering/throttle controllers, and 2) open-loop steering/throttle commands - these feed directly into the vehicle plant models."
Done 00:27 (Claude): top-level diagram redrawn with the two outputs; README table and open-loop sentence match.
Affects: `Images/VDClass_signalFlow_topLevel.svg`, README, W033.

## D034 · 2026-12-04 00:56 ET · Sean Brennan  ← Q034
"Q034: A"
Meaning: a helper `fcn_VD_setSimulinkFileFolders` (with its test) points Simulink's CacheFolder and CodeGenFolder (`Simulink.fileGenControl`) to `VDClass_SimulinkCache` in the Windows temp folder, made on first use, doing nothing if already set. Called from `script_demo_VD.m` settings (EDIT HERE), the Simulink wrappers, `fcn_VD_st2dofClosedLoopSimulink`, and the Simulink test scripts that call `sim` directly. `ToAddFromOld\` left alone.
Affects: W035.

## D035 · 2026-12-04 01:48 ET · Sean Brennan  ← Q035
"Q035 (A)"
Meaning: the old Simulink working files in the repo root (5 `.slxc` and `slprj\`, dated 2026-12-02, git-ignored) go to the Recycle Bin. Done 01:51 (Claude); a check found none left.
Affects: W035.

## D036 · 2026-12-04 01:50 ET · Sean Brennan  ← Q036, Q037
"Q036 (A)" / "Q037 (C)"
Meaning: the steering-controller tuning and selection demo follows Claude's 01:47 outline as written (maneuvers, driver, chassis, assessment with steering angle and rate limits, tuning, selection table and plot, make it yours), as a rewrite of `script_demo_VD_steeringControllers.m`. Its tuning step loads saved tuning results from a file, with an option to recompute them.
Affects: W033.

## D037 · 2026-12-04 02:27 ET · Sean Brennan  ← Q038
"Q038 (A)"
Meaning: a new standard path `'intersectionCornerEased'` in `fcn_VD_fillStandardReferencePath`: the same corner, but its curvature ramps up and down over 7 m clothoid easements (as on real roads), so a controller does not have to step the steering. The demo's scenarios use it; `'intersectionCorner'` is unchanged (HW1 and VDCore see no change). The 30 deg/s steering-rate test stays. (This entry was written at 02:27 but the edit failed unnoticed; added 02:44, after commit `06fa7ef`, whose message already lists D037.)
Affects: W033, `fcn_VD_fillStandardReferencePath` and its test, `script_demo_VD_steeringControllers.m`.

## D038 · 2026-12-04 02:42 ET · Sean Brennan  ← Q039
"Q039 (A)"
Meaning: the demo keeps the result that, under the 30 deg/s steering-rate limit, every controller's best setting is plain P, and teaches it: step 6 says why, and a new step 6b shows the same search without the steering tests, whose "winners" would need impossible steering. Lesson: the limits decide which controller is best. Both searches are saved in the demo's data file.
Affects: W033, `script_demo_VD_steeringControllers.m`, `Data/steeringControllerTuning_st2dof.mat`.

## D039 · 2026-12-04 03:37 ET · Sean Brennan  ← Q040 (answered with a reframing)
"The goal of this repository is not to tune controllers or justify that one is better than the other. It's to show where and how they would interact within the simulation and how they would ingest factors affecting their decision making. My concern is not whether or not one controller does better than the other, but whether we are at a high level missing key variables interactions, and signal flows."
"... if we know the proportional controller needs a certain level of smoothness, then that constraint must be passed upward in signal flow to the callers and originators of the signals. Otherwise, the system will break. these two-way signals are ones that we completely ignore in the current architecture. Other factors that we ignore include the computational speed metrics for each block, power demands related to the physical implementation of each system, which processes can be parallelized and which are forced to be serialized."
"... the algorithms that are making those decisions need to have a common and agreed upon physical representation of the vehicle behavior that is simple to implement, consistent across subsystems and interfaces, explainable, and tied to physical properties of the vehicle. It is these physical factors that we are trying to capture now."
"To summarize, the goal of this library is to set up just the lowest level of vehicle simulation, a level that allows rapid prediction of vehicle motion, and a clarity and ease of access into this model that it facilitates other analysis later."
Meaning: demos show where blocks connect and what each consumes and produces, not which controller wins. Ranking parts of D036 (selection table) and D038 (step 6b) are superseded; Q040 closed. Claude does a meta-analysis of missing signals, two-way constraints and block metadata (reply 2026-12-04, after 03:37).
Affects: W033, the signal-flow diagrams, `Documents/Documentation_VDClass_DemoFlow.md`, `script_demo_VD_steeringControllers.m`.

## D040 · 2026-12-04 04:01 ET · Sean Brennan  ← Q041, Q042
"For question 041, yes. The reframing is significantly better and clearly starts to understand the challenges that we're trying to solve."
"... there needs to be mappings that are exceptionally fast and parallelizable, and sometimes by necessity invertible - for example, mapping an obstacle or a sharp corner to a possible maneuver set - then one realizes that there is a need for a framework that can seamlessly go between differential equation solvers projection mapping, signal flows and variable representations, time/tasking allocations with hard deadlines. etc. It's okay that we're starting this repo simple, and focusing on one-directional flows. Because that's how the simplified physics works: forces map to motions. But the power of this tool set is not going to be an ability to simulate a vehicle more accurately than, say, a hyper-realistic 3D simulation. It's that the framework facilitates new ideas in how systems interact: passing of time signals? ... maneuver envelopes? ... probabalistic outcomes? ... Mapping feasible maneuver envelops onto safe and unsafe driving areas?"
"This is why the maneuver envelope in transform calculations are very important parts of this repo, but also why the solvers are intentionally exposed so plainly. The goal is to teach students that the RK solver is vectorizable to a level where it is completely agnostic to inputs of millions of states or 4 states. This can't be done easily in Simulink, for example."
"For now, we want to pick something that we can do well, and the maneuver envelopes are a great goal." "... as you've realized!" (finished in a second message, 04:01)
Meaning: Q041 A. Q042 taken as: the first demo of the new framing is maneuver envelopes (vectorized RK prediction of many motions from one state, mapped by transforms onto safe/unsafe areas), designed first in the demo-flow note.
Affects: W033, demo `c` (reframed), `Documents/Documentation_VDClass_DemoFlow.md`.

## D041 · 2026-12-04 11:49 ET · Sean Brennan  ← the reversed-flow thinking note (no Q)
"Please create a section in the readme for this repo that explains the general idea of the inverse arrows and has subsections that describe each of the cases you list. ... The context offered by that discussion gives a very good and high-level appreciation for the use cases of the repo. As well it provides very good guidance going forward."
"... the safety [envelope around] a small object in front of the vehicle wherein entrance into that envelope is a point of no return. We can add a simple bounding box representation of the vehicle and use the width, dimension and assume travel is primarily in the forward direction. A common strategy to calculate the point of no return boundary by simply dilating a single point of intersection by the vehicle width. This converts the difficult problem of tracking a vehicle outline and the collision of that outline with external objects to simply checking whether or not a single point representing the entire vehicle intersects dilated representations of the surrounding obstacles. Before I continue the discussion further, does this make sense?" (dictated; bracketed words are Claude's reading)
Meaning: the reversed-arrows idea goes into `README.md` as guidance for the repo's uses. The point-of-no-return demo (vehicle as a point, obstacles dilated by the vehicle's size) is under discussion, not yet agreed.
Affects: `README.md` (new section "Running the arrows backward"), `Documents/Documentation_VDClass_ManeuverEnvelopes.md` (later).

## D042 · 2026-12-04 12:09 ET · Sean Brennan  ← Claude's 11:50 reading of D041
"Yes, the total dilation from both sides is the vehicle width for the actual dilation on the obstacle would be one half of that. Your understanding there is correct. Your understanding is also correct in 2 of the need to consider vehicle length. this results in dilating in the longitudinal direction of the vehicle by a different amount than the lateral direction. Your comment about turning is also correct. Especially for the high speeds that matter, the change in orientation has only a very small effect on the apparent size of the obstacle."
Meaning: point-of-no-return check treats the vehicle as one point; each obstacle is grown by half the vehicle width sideways and by a different (length-based) amount along the vehicle's direction of travel. The change of heading during a primitive is neglected, justified at the high speeds that matter.
Affects: `Documents/Documentation_VDClass_ManeuverEnvelopes.md` (a point-of-no-return step to be added).

## D043 · 2026-12-04 12:21 ET · Sean Brennan  ← the point-of-no-return discussion (no Q)
"There is what is considered a standard obstacle that is specified by highway design and that is a 10-in square cube. That is also a good starting obstacle to use because the dilation in each direction is very obviously quite different and noticeable. For this analysis, we'll ignore the z height, of course."
Meaning: the first obstacle is a 10 in (0.254 m) square in plan view, height ignored.
Affects: `Documents/Documentation_VDClass_ManeuverEnvelopes.md` (point-of-no-return step).

## D044 · 2026-12-04 13:03 ET · Sean Brennan  ← Q043, Q044, Q048
"For question Q 043, option A of using the kinematic bicycle model is a good start. That said, option B is a good one, and a typical assumption when doing that on the highway is that the lateral velocity and yaw rate are 0. So it would be good to do that particular case as well."
"For question 044, I agree. And this extension should be documented as well in the README. So let's go with option A."
"For question 048, there should be length and width in the specification of the parameters structure. In particular, you should find a track distance which is the distance from the front ax or the rear axle, plus a front and rear overhang distance which are the distances from the front axle to the tip of the front bumper and rear axle to the rear bumper. There's an overall width field as well that specifies the width of the vehicle. If you can't find the parameters, they're very easy to find online and as well you can pass in these to the function itself and just guess some defaults."
Meaning: Q043 A, plus an st2dof envelope for the highway case starting at lateral velocity 0 and yaw rate 0. Q044 A (`fcn_VD_simulateRungeKutta` takes n x K), documented in `README.md`. Q048: use the existing parameter fields (`DistancesWheelbase`, `DistancesFrontOverhang`, `DistancesRearOverhang`, `DistancesWidth`, `DistancesCGFromRearAxle`; found in `fcn_VD_getStudentVehicle`, values in `Data/vehicleParameters_2013ToyotaPriusFour.mat`); the new functions also take them as inputs, with defaults.
Affects: W033, `Documents/Documentation_VDClass_ManeuverEnvelopes.md`, `fcn_VD_simulateRungeKutta` and its callers, `README.md`.

## D045 · 2026-12-04 14:11 ET · Sean Brennan  ← Q049
"Question 049. Set forward speed. equal to the equivalent of 55 miles per hour. But converted to meters per second. Before starting, please estimate duration needed to get this built. We may try other tasks if the runtime is long."
Meaning: the envelope and point-of-no-return demos use U = 55 mph = 55 x 0.44704 = 24.5872 m/s. Build order of Claude's 13:05 message taken as given (no letter chosen; Claude asked again at 14:12 with the time estimate).
Affects: W033, `Documents/Documentation_VDClass_ManeuverEnvelopes.md`.

## D046 · 2026-12-04 14:24 ET · Sean Brennan  ← Q050, Q051
"Question 050. A. Q051 A."
Meaning: for the recorded live demo with students (until 4 pm, between "Start demo" and "End demo", Sean's 14:23 instructions): plots are PNG images in the chat; messages are short (time stamp, answer, commands block, plot), no Purpose/Summary sections or Status footer. Full format returns after "End demo".
Affects: this session's messages only.

## D047 · 2026-12-04 17:03 ET · Sean Brennan  ← Q052
"Q052 (A)"
Meaning: build the st5dof RK4 wrapper first, then dt7dof, then Q049 (envelopes). Design in Claude's 16:50 message (pure derivative, no globals; inputs vs time [t steer torques]; StopSpeed; mapping from the standard vehicle structure; old functions kept).
Affects: W036, `Functions/st5dof_MATLAB`, `Functions/dt7dof_MATLAB`.

## D048 · 2026-12-04 17:07 ET · Sean Brennan  ← Q053 (MP1)
"for MP1, I would simply use an inertia calculated for a rotating disk of the same mass as the tire. online sources say that the weight is between 31 and 48 pounds, including the wheel and tire together. And the range is probably because there's several variants of the tire across the different models. For the one in this parameter set, the weight is 36 to 37 pounds, which is a very tight range."
Meaning: wheel spin inertia Iw = 1/2 m R^2 (solid disk), m = 36.5 lb = 16.56 kg (wheel plus tire), R = the tire radius (MP2). Source: Sean, from online sources.
Affects: W036, the st5dof/dt7dof parameter mapping.

## D049 · 2026-12-04 17:11 ET · Sean Brennan  ← Q053 (MP2)
"For MP2, I would use the stock tire size and create a helper function that calculates based on the tire numbers what the contact patch would need to be with the width of the contact patch given by the tire spec and the length of the contact patch being an unknown variable. The contact patch as a first approximation, and one that is going to be larger than it is in reality, will simply be the tire inflation pressure times the surface area as the force pushing down on the ground. We know the force that it needs to support from the weight on each tire, which is given by the A and B terms that define the location of the center of gravity. [...] And those tire numbers are given in the parameter set, and somewhere there's a helper function that converts those into meaningful physical parameters."
Meaning: a helper reads `TireSidewallMarkings` (Prius: 'P195/65R15 89S'), gives unloaded radius and section width; static load per wheel from a, b; contact-patch length = load / (pressure x width); loaded and rolling radius from the patch length. Sean's existing sidewall-converter helper is to be reused if found (not in VDClass `Functions\`).
Affects: W036, new tire-geometry helper, the st5dof/dt7dof parameter mapping.

## D050 · 2026-12-04 17:14 ET · Sean Brennan  ← Q053 (MP3)
"For MP3, which is the CG height, I would look this up. A quick online search shows that it's somewhere between 21 and 21.5 inches, which is a very tight range. I just use the average of these two numbers myself. We don't have it to have it exactly because it's going to change even with the drivers/pasengers, how much fuel is in the tank, how much load is in the trunk, and so on."
Meaning: Prius CG height = 21.25 in = 0.5398 m (source: Sean, online). New parameter field (proposed name `DistancesCGHeight`, m), following the `Distances...` naming. Correction (Claude, 17:28): the field already exists as `DistancesCGAboveGround` (Prius file: 0.5 m); no new field; the value 0.540 replaces 0.5 there.
Affects: W036, the st5dof/dt7dof parameter mapping (load transfer).

## D051 · 2026-12-04 17:15 ET · Sean Brennan  ← Q053 (MP4)
"for the longitudinal stiffness, it's going to be a multiplier of the cornering stiffness, with that multiplier essentially being the ratio of the longitudinal length of the contact patch to the width of the contact patch. The lateral cornering stiffness acts by deforming the tire in the width direction, and the longitudinal force is higher because deformation is in the longitudinal direction. This is just a first approximation, but it works surprisingly well."
Meaning: Cx = Ca x (patch ratio). Open point (Q054, Claude 17:15): with the D049 patch (87 x 195 mm front, 61 x 195 mm rear) length/width is below 1, which makes Cx smaller than Ca, the opposite of "the longitudinal force is higher"; the direction of the ratio is waiting on Sean.
Affects: W036, the st5dof/dt7dof parameter mapping.

## D052 · 2026-12-04 17:19 ET · Sean Brennan  ← Q053 (MP5–MP9)
"For the cornering stiffness, there's many ways to calculate it, but the method that is listed already is probably the best one. [...] For MP6, those are good defaults. For MP7, a typical friction of a dry pavement is around 0.75. Wet pavement is around 0.45. Snow pavement will be between 0.2 and 0.3. And icy pavement will be .05 to 0.1. We may as well define a helper function that guides users on this. [...] typically the road surface is treated as a non-vehicle input. For MP8, the front to rear weight split is typically 50-50 until the deceleration trips the brake proportioning valve to generate roughly a 70-30 front-rear split [...] do a quick internet search on brake proportioning valves to figure out where that trip point is. [...] Same answer for aerodynamic drag and rolling resistance, these are pretty well known in the literature [...] They start to matter when we get into very high-speed vehicle behavior. Typically for speeds above 70 miles an hour."
Meaning: MP5 Ca = cornering coefficient x static wheel load. MP6 grade = bank = 0 (options). MP7 mu is a road input (default 0.75 dry), with a helper that lists typical values by surface (dry 0.75, wet 0.45, snow 0.2-0.3, ice 0.05-0.1). MP8 brake split from a search (Claude 17:19: Prius uses electronic brake-force distribution, no fixed valve trip point found). MP9 drag and rolling resistance from literature (Cd 0.25 Toyota; frontal area and rolling coefficient third-party estimates, E).
Affects: W036, W037, new friction helper, the st5dof/dt7dof wrapper.

## D053 · 2026-12-04 17:27 ET · Sean Brennan  ← Q055
"Q055, a. is a good answer. Let's create a parameter section in the readme for the whole repo where we document parameter by parameter these types of design choices and the references we use to justify them"
Meaning: brake split = the ideal, load-proportional split (front share = (b + h ax/g)/L), as a stand-in for the Prius's electronic brake-force distribution. New README section "Vehicle and road parameters": one row per parameter with its value, how it was chosen, the source, and its status (published, Sean's choice, estimated E, or open). Every new parameter value gets a row there.
Affects: W036, W037, `README.md`.

## D054 · 2026-12-04 17:33 ET · Sean Brennan  ← Q054, MP2a, MP2b
Q054: "Width/length (Recommended)". MP2b: "35/33 psi, E (Recommended)". MP2a: "We can write a new one but make a note that a separate one already exists. It's in the PlotTire library"
Meaning: Cx = Ca x (patch width / patch length) per wheel. Tire pressure 35 psi front, 33 psi rear, marked E until checked. Claude writes a new VDClass sidewall-markings helper in `Functions/Parameters/`; its header and the README note that a separate one exists in the PlotTire library (to reconcile under W038).
Affects: W036, W038, `README.md`.

## D055 · 2026-12-04 17:34 ET · Sean Brennan  ← Q056, Q013
Q056: "Keep 1.63 m for now (Recommended)". Q013: "Fix it in W036 (Recommended)".
Meaning: `DistancesCGFromRearAxle` stays 1.63 m; the axle masses are marked suspect in the README; B005 is settled under W037. B001 (brush aligning moment about 3x too large at negative slip) is fixed in W036: sign(alpha) x the formula at |alpha|, in `fcn_VD_dtAligningMomentBrush` and both friction estimators, with odd-symmetry tests.
Affects: W036, W037, B001, B005, `README.md`.

## D056 · 2026-12-04 17:36 ET · Sean Brennan  ← Q045, Q046, Q015
Q045: "Yes, add it (Recommended)". Q046: "Yes, record for review (Recommended)". Q015: "Pull it into a scratch folder and raise a high priority item to create a maneuver repo"
Meaning: CLAUDE.md "Purpose" gets the D039/D040 framing (done 17:36). THINK: tag recorded as L006 for the weekly kit review. `Functions/Parking/script_solve_HW4_AutomatedParking.m` moved (not opened) to `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\`; the only other mention is a revision-history comment in `script_demo_VD.m` line 583; git will show the file as deleted for Sean's commit. New high-priority W039: create a maneuver repo.
Affects: CLAUDE.md, the kit, `Functions/Parking/`, W039.

## D057 · 2026-12-04 18:31 ET · Sean Brennan  ← MP2a (revises D054)
"We might add this to the Utilities for this repo, if it's useful."
Meaning: Claude found PlotTire is already a VDClass dependency (`script_demo_VD.m` lines 661-665) and installed as `Utilities/PlotTire_2026_02_20`, which contains `fcn_PlotTire_parseTireSidewallCode`. So VDClass calls that function instead of writing its own sidewall parser (D054's "write a new one" is replaced). The new VDClass tire helper does only what PlotTire lacks: pressure, static wheel loads, contact patch, loaded radius, Iw, Ca, Cx.
Affects: W036, W038, D054.

## D058 · 2026-12-04 19:36 ET · Sean Brennan  ← Q059 (A)
"Q059 (A) But pass this parameter as an optional input, since it changes depending on comfort settings, vehicle build, and many other factors."
Meaning: the steering-rate limit stays 30 deg/s by default (D020) and is always an optional input (`MaxSteeringRate=...` in `fcn_VD_maneuverCapability`; the primitives and envelope take it from the capability structure), never a fixed number in the code. No default that varies with speed.
Affects: W040, D020.

## D059 · 2026-12-04 20:27 ET · Sean Brennan  ← W040 report (20:24)
"This is a great example case to add to one of the demo options. It illustrates how the the toolset gives very practical answers." (About the table: the last chance to avoid the 10 in cube, driving straight at it on a dry road, at 6 / 15 / 24.6 / 30 m/s.)
Meaning: the point-of-no-return example becomes a featured demo case: in `script_demo_VD_maneuverEnvelopes.m` as its own step (last chance vs speed, dry and wet, braking vs steering), and an entry in the demo menu when it is built (W042, `Documents/Documentation_VDClass_DemoFlow.md`).
Affects: W040, W042, W033, D029.

## D060 · 2026-12-04 20:35 ET · Sean Brennan  ← Q060 (A)
"Yes, 2 separate commits - to clarify"
Meaning: today's work goes in as two commits, split by whole files: (1) brush-tire models, parameters, B001, brake-and-swerve demo, CG height, HW4 removal, steering-controller demo, CLAUDE.md; (2) maneuver envelopes (W040) plus README, decisions and work queue. Two commit notes, numbered 1of2 and 2of2 (an exception to "one pending note per repo", for this pair only).
Affects: W036, W040.

## D061 · 2026-12-04 21:11 ET · Sean Brennan  ← Q061 (B)
"B: maneuverEnvelopes" (asked first, 21:11: "If we use maneuverEnvelopes, will we hit file length error issues for the script_test_(names)?"; answer: no, longest 51 of MATLAB's 63 characters).
Meaning: the folder stays `Functions/ManeuverEnvelopes/`; its files are renamed to start with `fcn_VD_maneuverEnvelopes`. Proposed names (Claude, 21:12; Sean may change any before the rename): Capability, Primitives, Transform, Place (was EnvelopePlace), GrowObstacle, Blocked, PointOfNoReturn, and Simulate for the old `fcn_VD_maneuverEnvelope` (a verb, so it is not one "s" away from the stem). Same for each test script. Done in W043, after Sean confirms commit 2 (`476d58a`) works; callers listed first.
Affects: W043, W040, W042.

## D062 · 2026-12-04 21:15 ET · Sean Brennan  ← Q062 (B)
"Yes, ran the bootstrap loader to test. So expecting change 2. Change 1 came from running demo_script_ that apparently had this load/save (yet another reason the menu system for showing demos needs to be built now, and now has highest priority). I'll remove these changes via GitHub."
Meaning: the installer change came from Sean's bootstrap test, and the .mat change from a demo run (found by Claude 21:16: `script_demo_VD.m` calls `fcn_VD_getStudentVehicle` with a figure number, whose menu saves over the data file, line 275). Sean discards both in GitHub Desktop. The demo menu system (W033, with W042) is now the highest priority; demos must not write to committed data.
Affects: W033, W042, W043.

## D063 · 2026-12-04 21:47 ET · Sean Brennan  ← Q063 (A)
"Q063 (A) - it's a good illustration of why open-loop commands are not a good idea. Having this result - well explained as you did above, in README documentation or as other MD files (per demo script) within the Documents folder - this really helps motivate the Step 4. Can you copy your reasoning (and mine) someplace archival, where we will explain each of the demos? As well, please proceed with build."
Meaning: in `script_demo_VD_brakeAndSwerve.m`, step 3 stays open loop (the same input to every model is how models are compared) but is labeled "one sine of steering", not a lane change; step 4 becomes closed loop: a steering controller follows a one-lane change (3.6576 m) while braking. Built as an opt-in `SteeringController` option of `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4` (W045). Each demo script gets its own explanation file, `Documents/Documentation_VDClass_Demo<Name>.md`; the first is `Documentation_VDClass_DemoBrakeAndSwerve.md`, with Sean's and Claude's reasoning.
Affects: W045, W033.

## D064 · 2026-12-05 11:05 ET · Sean Brennan  ← Q064 (A)
"A: plural (Recommended)" (clicked choice; asked after Sean 10:51: "can you make sure the suffix stubs are consistent across the models (2dof, 5dof, 7dof) in terms of usage").
Meaning: stubs for quantities given per wheel are plural in every model: SlipAngles, WheelVelocities, TireForces<TireModel>, NormalForces, WheelSlips, CombinedSlips, AligningMoments<TireModel>. The st2dof names already follow this and do not change. Table: `C:\Users\snb10\Desktop\Claude\Project_VDClass\scratch\W043_renameTable_2026_12_05.md` section 1.
Affects: W043.

## D065 · 2026-12-05 11:05 ET · Sean Brennan  ← Q065 (A)
"A: no stem; move st2dof files (Recommended)" (clicked choice; Sean 10:51: "My thoughts are to do all the renaming at once, so please scan the other folders also!").
Meaning: topic folders (Controllers, Parameters, SpeedPlannerCodes, VD_Utilities) keep their file names. Model folders get the model's stem. The st2dof closed-loop files move from Controllers to st2dof_MATLAB / st2dof_Simulink with their names unchanged. All renames in one pass (W043).
Affects: W043.

## D066 · 2026-12-05 11:20 ET · Sean Brennan
"The update table looks great. Let's formally document this by creating a markdown file in the documentation folder. As well because there are some callers that live outside of this folder. Officially create a deprecated folder that lives inside the functions folder. Throws a warning and points the user to the renamed value. In other words, we would keep the old functions only as bare bone rappers to point to the new functions and within the wrapper throw a warning at the user."
Meaning: the rename table (version 2; MR1–MR3 at Claude's suggestions) is approved and becomes `Documents/Documentation_VDClass_Renames.md`. Every renamed function keeps its old name as a bare wrapper in `Functions/DEPRECATED/` (that folder already exists and is on the path through ProjectFolders 'Functions'): it warns, names the new function, and passes all inputs and outputs through, so callers outside VDClass (VDCore, student code, theses) keep working until they move. Moved files (same name) and renamed Simulink models get no wrapper.
Affects: W043.

## D067 · 2026-12-05 13:26 ET · Sean Brennan  ← Q066 (A)
"A: dt7dof + st5dof (Recommended)" (clicked choice on the card, kept when Sean's 13:26 message closed it).
Meaning: road friction that changes with position (an opt-in option, checked at each wheel's ground point every step) goes into both `fcn_VD_dt7dofRK4` and `fcn_VD_st5dofRK4`; calls without it give the same answers as before. Simulink not now.
Affects: W048.

## D068 · 2026-12-05 13:26 ET · Sean Brennan  ← Q067
"FYI: Test C is called a "Split-mu" test. Suggest A,B,C be named flag options so that the setup can be reused over/over. As well, please think about whether the setup of the friction patch itself should be a setup function (which moves the named flag options there). I vaguely recall we may have had that function to build a friction patch for testing, but not sure how built out that was, if at all."
Meaning: the W048 scenes are A brake across a patch, B lane change over a patch, C split-mu (D, the friction-estimator scene, not chosen now). Each is a named option so it can be set up again and again; Claude looks at whether the patch setup belongs in its own setup function that holds those names. Found 13:27: the planned `fcn_VD_fillStandardRoadSurface` (design `Documents/Documentation_VDClass_RoadSurface.md`, W030, not built) and the station-based `fcn_VD_buildSampleRoad` (SpeedPlannerCodes, built).
Sean 13:27: "C "Split-mu" could also be "split mu", "split-mu", etc. (variants show up all over the literature)". So the setup function takes a road name in any of these spellings: case, spaces, hyphens and underscores are ignored, and "μ" reads as "mu"; the one name in code is `splitMu`.
Affects: W048, W030.

## D069 · 2026-12-05 13:34 ET · Sean Brennan  ← Q068 (A), Q025 (A)
"Q068 (A). I like the regions idea. To clarify, does this allow the user to specify the bounding box of the region (or even pass a cell array so multiple bounding boxes and associated friction levels could be used)? Also, to clarify - it doesn't change the code now but would have significant issues soon: instead of XY lookup, let's use station-transverse (st) coordinates. The path library has helper functions to transform directly from XY to st, and st to XY. The context: roads curve and bend, and don't travel in straight lines. However, the friction values usually follow "constant transverse" patches. As an example: consider the shoulder of a road (which may have a transverse coordinate location that goes from (-24 ft to -36 ft, e.g. one "lane" width next to 2 lanes that go from 0 to -12 and -12 to -24ft). The shoulders usually have gravel, and their friction coefficients are around 0.5, much lower than the pavement. This shoulder "bends" directly along the road. So simulating a bending shoulder for stations 0 to 100 meters is trivial: [0 100 -36 -24], even if the road has a bending "S" shape. It's extremely difficult to make the same specification in XY coordinates."
Meaning: W048 builds the friction part of the W030 road-surface design (friction is a layer of the road structure, Q025 A). Friction regions are boxes in station-transverse coordinates along a reference path stored in the road structure, one row per box `[sStart sEnd tLow tHigh mu]`, any number of rows; tire positions still come in as XY and are converted with `fcn_Path_convertXY2St` (PathClass). The design file `Documentation_VDClass_RoadSurface.md` section 4 (friction `regions` as XY polygons) is replaced by this when Sean gives DONE EDITING.
Affects: W048, W030.

## D070 · 2026-12-05 13:41 ET · Sean Brennan
"> Where boxes overlap, the later row wins — Suggest that lowest mu wins. We don't want to predict a "good" road accidentally, and this nuance is very easy to miss." And: "st coordinates follow right-hand rule where t is measured from a reference centerline: positive is to left, negative to right, with left-right meaning from the road nominal travel direction, and one side of the road chosen as the source definition if there is 2-way travel (e.g. coordinates don't "flip" if traveling opposite way). Note: reference centerline is usually left-most center of double yellow or single-yellow line, as this is a very consistent marking that rarely "breaks" due to off/on ramps, and it works well even with divided roads. Might document this note somewhere (README probably, since convention passes over many other fuctions). Due to ref centerline convention, vehicles are usually traveling in "negative" t-values. Station is 0 at start by convention (though negative allowed), increase positive when driving forward along side chosen by source definition choice."
Meaning: where friction boxes overlap, the lowest μ applies (row order does not matter), so a mistake can only make the road look worse, never better. The st convention is README guideline C9 (written 13:42). Tests of `fcn_VD_roadSurface` check both.
Sean 13:43: "The complex number returned gives a way to calculate how much the "bend" in the transformation moves the result "out" of the intended box or query. That said, for most operations in real life, dropping that minor out-of-box query issue by simply using the real part is fine." So the lookup uses the real part of `fcn_Path_convertXY2St`'s result (default rounding), and its header says so.
Affects: W048, W030.

## D071 · 2026-12-05 19:18 ET · Sean Brennan  ← Q070 (A)
"Q070 (A)"
Meaning: W033 round 1 builds the menu in `script_demo_VD.m`, the demo-list function `fcn_VD_demoRunExample`, the fix so no demo writes over `Data/vehicleParameters_2013ToyotaPriusFour.mat`, and W042's entry; the four demo scripts that exist get entries; demos not built yet (a1/a2/a3 ladder, a/b workflow, RK4 vs Simulink, tires, assessment, plotting) get entries that only say "coming". Each new demo is then built one at a time, agreed with Sean first.
Affects: W033, W042.

## D072 · 2026-12-05 19:18 ET · Sean Brennan  ← Q071 (A)
"Q071(A)"
Meaning: a menu entry for an existing demo script runs that whole script by name; the scripts stay as they are. W042's "last chance" becomes its own short example in `fcn_VD_demoRunExample`, with the same calls as step 8 of `script_demo_VD_maneuverEnvelopes.m`, so it runs alone.
Affects: W033, W042.

## D073 · 2026-12-06 16:06–16:15 ET · Sean Brennan  ← the menu-4 discussion (Claude's 15:53 and 16:06 notes; no Q)
16:06: "we might separate this into two demos. The first, going into the details that demonstrate for a particular maneuver the ability to simulate a vehicle, the ability to generate error metrics from the trajectory, and plotting all of this more or less as an animation. The second demo then builds upon that tool and shows its true value in tuning controllers." On the metric: "keeping with a very simple and easy to visualize metric, for example, peak error, is my personal preference" (or two: "steering effort and maximum error"). On the trade-off plane: "color code the constraint boundaries in different colors, and each time one of them is violated, the violation shows up by the respective color", with the final trajectory "up side by side next to the trade-off plane".
16:15: on one controller with its own knobs (Claude's 2.2): "I really like your idea [...] a homework problem could be to ask the students to switch over to a different controller which exposes different knobs". On the maneuver: "at this point in the class we are really talking primarily about high-speed behavior [...] collision avoidance, and aggressive lane changes are par for the course [...] but not so much cornering. So I think 2.1 might be something that we need to play with a little bit to identify a good demo case." On what the controller acts on versus what is graded (Claude's 2.3): "a definite feature we should try to keep." Homework ideas (2.4, 2.5): "document these and pass them on to the VD Core library." "I do think the menu should be 2 entries, and to kick it off, we should probably do the simple one first, which is namely the animation. But that said, I don't want to spend too much time on it [...] This may be a try and see type of approach."
Meaning: menu 4 becomes two demos: A (one setting, one run, animated, peak error and steering effort marked) and B (the trade-off plane for one controller's two knobs, limits color-coded, matching trajectories beside it). Both use one high-speed maneuver (lane change or collision avoidance, not a corner), to be found by trying. Both show the controller's look-ahead error against the graded error. Demo A comes first, without polish until B's maneuver is known to work. Homework variations go to VDCore as a change request.
Affects: W053, W054, W055, W056; replaces the menu-4 part of W050.

## D074 · 2026-12-06 16:25 ET · Sean Brennan  ← Q076 (A)
"Q076 (A) I like your plan!"
Meaning: scout first (W053: hidden scratch runs, trade-off planes for three high-speed cases on one comparison sheet; Sean picks the case), then a rough Demo A (W054), then a rough Demo B (W055), then polish both.
Affects: W053, W054, W055.

## D075 · 2026-12-06 19:46 ET · Sean Brennan  ← Q077 (A)
"Q077: Yes, C2b wins out for many reasons, but for me it is because it respects the friction limits of the road."
Meaning: Demos A and B (menu 4) use case C2b: the sharp lane change (45 m long, 25 m/s) on dt7dof with brush tires, friction 0.75. The speed must be held in the real demos (the scout had no throttle).
Same message, a request to try: "can you set up the trade-off plane plotting to where, each time a point is added, it updates the pareto-optimal front? Students could then watch the "front" squeeze in and then stall, hopefully. I'd have to see it in action to check if it's worthwhile". A prototype only; Sean judges it after seeing it.
Affects: W054, W055.

## D076 · 2026-12-06 22:15 ET · Sean Brennan  ← Q078 (B)
"Q078 (B) The issue with the stall is not the intent of the demo - we're not trying to show a random sampling method, or that stall occurs. The purpose of the Pareto front is to show, roughly, the limits of what can be achieved across all the controller tests done thus far. The ordering shows the effect of look-ahead. I'm actually wondering if there's a way that we can still label the constant look-ahead curves in the animation, for example with a light trace and a legend? The tricky part is the plot ordering: we want the Pareto plot to be in front. But the legend might still since we're deleting the fails angle and fails settle anyway."
Meaning: Demo B's plane grows the Pareto front live, in grid order (look-ahead time by time, gain rising); its message is "the limits of what can be achieved across all the tests so far", not the stall. No random order and no claimed-area curve. Each constant look-ahead time gets a light trace with a legend entry, drawn behind the front. The legend drops "fails: angle" and "fails: settle". A static plot of this style comes first, for Sean to look at.
Affects: W055.

## D077 · 2026-12-06 22:32 ET · Sean Brennan  ← his look at `W055_paretoStyle.png` (no Q)
"Overall, it looks good and is a great teaching tool."
- Axes: "I'd stop lateral error axes at around 3 (this is a deviation that has the car completely out of lane). I'd also stop the rate limit at 100 since no production units I know of go larger than 65 deg/sec. The steering robots used for testing get no better than 100 deg/sec, so that's an obvious limit."
- Limits as zones: "I'd use patch objects (only fill, no line edge colors) with transparency set pretty high (like 70 to 80 percent) to show both areas. Plus, the overlap will automatically look purple. This also avoid us having to put circles with fails on them, so we don't have to include fails: error or fails: rate anymore, which cleans up the legend."
- Legend: "keep the digits consistent before and after the decimal, e.g. 0.10, 0.25, 0.50".
- Title (about 24 pt): "Tuning a look-ahead controller: varying look ahead and gain to find Pareto optimal settings". Subtitle (about 12 pt): "Lane change at 25 m/s, XX second period, dt7dof with no ABS, mu 0.75 (dry road). Instabilities and off-plot results not shown." "Font size choices depend on screen size used to grab image, so use judgement."
Meaning: Demo B's plane: error axis to 3 m, rate axis to 100 deg/s; the two failing regions are see-through patches (no edges), red and blue, purple where they overlap; all dots one kind; legend = front, dots, zones, look-ahead times as 0.10 to 1.50 s. XX = 1.8 s (45 m / 25 m/s, one period of the steering sine). Watch whether the legend gets in the way.
Affects: W055.

## D078 · 2026-12-06 23:06 ET · Sean Brennan  ← his look at `W055_paretoStyle2.png` (no Q)
"This looks great! General suggestion is to not plot 0.10s case - none of these pass. The narrative now can be built on this, with a minor reordering of the legend to land each plot there in narrative order:"
- Plot 1 (Introduction): empty; title "Tuning a look-ahead controller: the previous demo simulations are used here to tune look-ahead distance and gain to use."; subtitle "We assess each setting by peak lateral error and peak steering usage".
- Plot 2 (What are our constraints?): the limit patches; title "Tuning a look-ahead controller: limits seek to avoid lane departure (1m of error) and steering actuator damage (30 deg/sec)"; subtitle the D077 setup line, "Subtitle stays same hereafter."
- Plot 3 (What does each trace mean?): one trace (0.25 s); title "Tuning a look-ahead controller: each look-ahead distance is simulated at different gains, each sim result produces a point".
- Plot 4 (What is the trend?): all traces; title "Tuning a look-ahead controller: after plotting all traces, one can see that look-ahead distance sets achievable minimum error".
- Plot 5 (What is a best setting?): one point on the front, near the middle, highlighted (green circle) with its "enclosure box" (green patch) from the point to the lower axis limits; title "Tuning a look-ahead controller: any point that has no better results within their point-origin box are the Pareto optimal, e.g. the best". "this one-point highlight (green circle) and enclosure box (green patch) appear in legend ONLY for this plot." ASIDE: "wondering if this should be animated as Pareto front is built? Not sure - let's finish this first and revisit later, maybe?"
- Plot 6 (What is the Pareto front?): "animate it quickly by just redrawing trace data fast, with Pareto visibility on"; title "Tuning a look-ahead controller: the Pareto optimal points draw the Pareto front, the set of all best points".
- Plot 7 (Conclusions): static final result; title "Tuning a look-ahead controller: the results show that certain settings give the best trade-offs but exact setting to use depends on preference" ("suggesting a 2-line title followed by 1-line subtitle").
- "This method of presenting is called "assertion-evidence" style." Reference: https://cpb-us-e1.wpmucdn.com/sites.psu.edu/dist/7/13153/files/2008/10/Assertion-Evidence-Slides-Instruction_Set.pdf
Meaning: Demo B is these seven steps on one plane, titles as assertions in Sean's words, the legend growing in narrative order. The 0.10 s look-ahead is left out. Animating the enclosure box along the front is parked (Sean's ASIDE), to revisit after the seven steps work.
Affects: W055.

## D079 · 2026-12-06 23:13 ET · Sean Brennan  ← Q079 (B)
"Q079 (B), and here's why - the constant location makes the eye notice change - the update to the plot - not a complete "jump" of the legend."
Meaning: in Demo B the legend stays in the bottom-left corner in every step, even where it covers part of step 5's point-origin box. General lesson for demos: keep fixed elements (legend, axes) in one place so the eye goes to what changed.
Same message: "please save an animated GIF of this demo, so we can include it into the README". Saved as `Images/tuneLookAheadController.gif` (the folder already holds `parkingXIntercepts.gif`).
Affects: W055.

## D081 · 2026-12-06 23:33 ET · Sean Brennan  ← Q079 revisited (replaces the legend part of D079)
"Q079 revisited - looking at the final animation, yes, you were right. The legend is distracting. Can you redo keeping the legend in the top right throughout? Sorry for changing my mind on this"
Meaning: Demo B's legend sits in the top-right corner in every step (the fails-both region), never moving. D079's reason still holds (one fixed place, so the eye goes to what changed); only the place changes. The README GIF is rebuilt to match.
Affects: W055.

## D080 · 2026-12-06 23:13 ET · Sean Brennan  ← Q080 (A)
"Q080 (A) - good catch!"
Meaning: Demo B's legend gives each look-ahead as time and distance, e.g. "look-ahead 0.25 s (6.3 m)" (distance = speed x time).
Affects: W055.

## D082 · 2026-12-07 23:10–23:57 ET · Sean Brennan  ← Q081 (set aside), Q083, Q084 (in his words, no letters)
23:10: "Controllers do depend on models, but something like a cruise controller that is this simple, basically just two different options, that are open loop or proportional control, these should live in the subfolder outside of the models. The intent of the models is to explain the dynamics being simulated. And this particular controller could work on the 5DOF model, just as easily as the 7DOF model."
23:57: "I like the idea of separating controllers into driver controllers or subsystem controllers. [...] the word subsystem is more clear. Because the entire vehicle is technically a system as well." On ABS and steering actuation: they need much finer time steps; "this is exactly the idea behind the approximation, namely to perform subsystem level simulations at very fine scale without even inclusion of vehicle chassis dynamics in order to form accurate approximations of these subsystems that can be used at a coarse time scale [...] both the fine scale and coarse scale simulations should exist side by side. And in the same folder." On Claude's 3.2 (one input per channel): "this very much replicates the block diagram idea where the input variables are agnostic to the upstream sources." On assessment: "I also agree that assessment needs its own folder". On the old velocity controller's 200/400 N-m limits: low on purpose for an earlier icy-highway project; "we should use the vehicle parameters themselves to calculate what the limits should be. And indeed, these should not be hard-coded." Scope: "tonight, let's only work on the cruise control, and of course basic organization of functions we already have (Assessment)."
Meaning: controllers live outside the model folders, in two families: driver controllers (speed keeping, path following; sampled once per time step) and subsystem controllers (ABS, steering actuator; a fine-scale simulation and its coarse approximations side by side in one folder). Each model's RK4 wrapper takes one option per input channel (`SteeringController`, `TorqueController`), whatever fills it. Torque and brake limits come from the vehicle parameters, not hard-coded. Assessment functions get their own folder. Q081's three options (all inside or beside the models) are set aside.
Affects: W058, W016, W010, W028.

## D083 · 2026-12-08 00:05 ET · Sean Brennan  ← Q085 (A)
"I like the idea of using speed instead of cruise. This is a good point. Good catch and fix in 3.2 on plural versus singular. Let's go with your suggestion. Good catch on 3.3 also. We would have hit that very quickly. But I like the suggested change. I very much agree with the sections 4 and 5. Q085 (A)"
Meaning: folders `Functions/ControllersDriver/` and `Functions/ControllersSubsystem/` (one level under Functions, side by side in a listing). Names: `fcn_VD_controller<Role><Topic><Variant>`, e.g. `fcn_VD_controllerDriverSpeedProportional`, `fcn_VD_controllerDriverSpeedPlannedTorque`, `fcn_VD_controllerDriverPath...`, `fcn_VD_controllerSubsystemABS...`, `fcn_VD_controllerSubsystemSteering` (fine scale) with `...SteeringLag`, `...SteeringFirstOrder`, `...SteeringSecondOrder` (approximations). "Speed" not "Cruise" (a human driver keeps speed; cruise control is a vehicle feature). Every name, test scripts included, stays within MATLAB's 63 characters. Prose (README, design notes) uses ordinary words, mapped once to the stems in a README table. The path-following files stay in `Functions/Controllers/` until their own rename (callers listed first, VDCore's HW1 included; DEPRECATED wrappers, D066).
Affects: W058, W016.

## D084 · 2026-12-08 00:05 ET · Sean Brennan  ← Q086 (A)
"Q086 (A)"
Meaning: `fcn_VD_assessSignal`, `fcn_VD_driverAssessment`, `fcn_VD_errorAssessment`, `fcn_VD_inputAssessment`, `fcn_VD_pathTrackingError` and their test scripts move (git mv, names unchanged, no wrappers) from `Functions/Controllers/` to `Functions/Assessment/`. Renaming them to an `assessment...` stem is decided later, with the caller list (VDCore included). `fcn_VD_evaluateSteeringController`, `fcn_VD_tuneSteeringController` and `fcn_VD_pathLateralOffset` stay with path following.
Affects: W058, W016.

## D085 · 2026-12-08 00:05 ET · Sean Brennan
"I agree with the suggestion to the templates owner to update the template file according to different options. That's a good suggestion overall. Because the previous format is, in this case, quite restricting. Please hold on that template submission because we're building a mailbox system now to allow change requests to be passed from agent to agent. That's nearly done."
Meaning: a change request to the Templates owner (allow `fcn_<Repo>_<familyStem><Topic>` names, noun first, besides `<verbNoun>`; examples: `dt7dof...`, `maneuverEnvelopes...`, `controllerDriver...`) is written only when Sean says the mailbox system is ready (W060).
Affects: W060.

## D086 · 2026-12-08 04:02 ET · Sean Brennan  ← Q090, Q091, Q092, Q093 (all items ticked)
Sean ticked every item of the four offline tick-lists (1.1–1.4, 2.1–2.4, 3.1–3.4, 4.1–4.4) and added, in Q090: "Would love to see a simulation of a vehicle maneuvering through a work zone type situation (search online for example layouts) where the friction is suddenly changing from high (0.75) to low (0.40) due to hitting gravel somewhere in the maneuver. Thinking this should be about 45 mph. The question to investigate: for a controller that is fairly well tuned on pavement, does it have difficulty due to the gravel transition (without retuning the gains, of course)?"
Meaning: Claude's offline batch on branch `claude/2026-12-08-demos` is all sixteen items plus the work-zone gravel study (W061), which goes first after the queue tidy. Q087 (redraw the GIF) is answered A by 1.1. Items that end in a choice for Sean (W052 fix or move; W056 placing the request; renames in 2.1 if the caller list holds surprises) stop at that choice.
Affects: W061, W051, W052, W056, W057, W041, W049, W005, W006, W008, W010, W031, W045, D082 (path-following move).

## D087 · 2026-12-08 04:58 ET · Sean Brennan  ← Q094 (A)
"A: Move with wrappers (Recommended)" (clicked choice).
Meaning: W064 goes ahead although VDCore's callers cannot be listed from here: the path-following files move to `Functions/ControllersDriver/` with the names RN1–RN5 of `W064_callers_and_renames.md` (Claude's work folder), every VDClass caller is updated, and each old name stays as a bare DEPRECATED wrapper (D066) that warns and passes through, so VDCore's HW1 and the st2dof Simulink closed loop's name text keep working.
Affects: W064, D083.

## D088 · 2026-12-08 04:58 ET · Sean Brennan  ← Q095 (B)
"B: Claude fixes it" (clicked choice).
Meaning: `Functions/dt7dof_Simulink/script_simulateFrictionUtilization.m` stays and is fixed: it calls the current plot functions and runs hidden, with a test.
Affects: W052.

## D089 · 2026-12-08 04:58 ET · Sean Brennan  ← Q096 (A)
"A: Yes, after Sean reads it" (clicked choice).
Meaning: the work-zone gravel study (W061) becomes a menu demo, built after Sean has read the write-up in Claude's work folder (`scratch\W061\W061_workZoneGravel.md`).
Affects: W061.

## D090 · 2026-12-08 11:21 ET · Sean Brennan  ← Q097 (A)
"A: Friction, then twist (Recommended)" (clicked choice).
Meaning: the W061 demo tells its story with friction-only gravel tires; one extra step at the end adds the stiffness-scaled runs (cornering stiffness × mu/0.75) to the charts.
Affects: W061 demo, `Documents/Documentation_VDClass_DemoWorkZoneGravel.md` section 4.

## D091 · 2026-12-08 11:21 ET · Sean Brennan  ← Q098 (A)
"A: Red and blue (Recommended)" (clicked choice).
Meaning: in the W061 demo the tuned controller is red and the gentle one blue (readable with red-green color blindness); orange stays for the cones, tan for gravel.
Affects: W061 demo.

## D092 · 2026-12-08 11:21 ET · Sean Brennan  ← Q099 (A)
"A: 41 m taper (Recommended)" (clicked choice).
Meaning: the W061 demo's moving gravel patch runs on the 41 m taper (error and friction use r = 0.93); the 41 m points get a thin ring in the charts.
Affects: W061 demo. Replaced by D093 (12:28).

## D093 · 2026-12-08 12:28 ET · Sean Brennan  ← Q100 (A); replaces D092
"A: 20.6 m, after the worst case (Recommended)" (clicked choice). Context, Sean 12:27: "Step 6 is still a little bit confusing. Is the vehicle simulation being repeated as the gravel is slid sideways? [...] those changes don't seem to match the worst case behavior as seen in step 5. Is this the same controller? I think we need to be very clear on which controller is being used. At each of the steps."
Meaning: the moving-patch step runs on the 20.6 m taper with the tuned driver, right after the worst case, so only one thing changes (the whole shoulder becomes one patch). Its headline no longer claims "error follows friction use" (r = 0.81 there). Every step says which driver(s), which taper and which road it shows.
Affects: W061 demo.

## D094 · 2026-12-08 12:28 ET · Sean Brennan  ← Q101 (A)
"A: Yes, in every animation (Recommended)" (clicked choice). Sean 12:27: "I'm even wondering if we should be plotting the look-ahead point like we did in the earlier demo. That can make it clear to the user exactly what type of controller is being used."
Meaning: each animation draws each car's look-ahead point and its offset from the path, as `script_demo_VD_trackOneSetting` does; step 2 introduces the controller with one still showing the points.
Affects: W061 demo.

## D095 · 2026-12-08 12:24 ET · Sean Brennan
"After step 5, where the worst case is shown, it would be good to repeat an animation similar to step 3, where the differences between the two vehicles can now be seen. This is a panel that would appear between step 5 and step 6 in the current design."
Meaning: a new step 6, the worst case driven (both cars, 20.6 m taper, gravel shoulder, camera following); the later steps move up by one (nine steps).
Affects: W061 demo.

## D096 · 2026-12-08 13:25 ET · Sean Brennan  ← Q102 (A)
"A: Yes, as a new step 8 (Recommended)" (clicked choice). Context, Sean 13:24: "For the slide through case, currently panel 7, wondering if we should include the gentle case here also. [...] Thinking we should have another panel between 7 and 8, that's basically saying, now let's repeat the gravel test with the gentle controller". Claude's check before asking (57 runs): with the gentle driver on the 20.6 m taper, the patch raises peak friction use 0.41 → 0.73 but the error only 0.735 → 0.798 m (r = 0.74); the round-1 agreement Sean recalled (r = 0.93) was the tuned driver on the 41 m taper.
Meaning: a new step 8 repeats the moving patch with the gentle driver (same taper, same patch); its line joins the bottom row beside the tuned one. The demo has ten steps.
Affects: W061 demo.

## D097 · 2026-12-08 14:03 ET · Sean Brennan  ← Q103 (A)
"A: Two lines, rest faint (Recommended)" (clicked choice). Context, Sean 14:01, on storyboard round 3, step 9: "there's so much data on the bottom 3 plots that it's very hard to understand what the point of the plot should be. [...] Was expecting this panel to really just show two different traces. One the vehicle with soft tires, 2 the vehicle with regular tires. [...] Some of these simplification issues overlap into other plots. Wherein some of the legends have four or even six very similarly colored traces when a simple comparison of two traces would probably make the main point more clear. Especially with simple assertions, most of the evidence simply needs to be a before and after comparison."
Meaning: each step's charts show only the two lines its headline compares (before and after), bold, with plain legend entries; lines from earlier steps stay as thin grey with no legend entry. Applies to every step.
Affects: W061 demo; a candidate rule for every demo (assertion-evidence: one comparison per step).

## D098 · 2026-12-08 14:03 ET · Sean Brennan  ← Q104 (A)
"A: All steps (Recommended)" (clicked choice). Sean 14:01: "Nearly all of this title is technical details, that really should be subheader level. And the main point of the plot that, allowing friction to reduce both the peak force and the cornering stiffness causes worse behavior. That point is very much lost."
Meaning: every headline is a short, plain claim in bold; the technical details and numbers go to a smaller grey subheader line under it. Words such as "hurt" are used only for what the figure shows (leaving the lane), and "driver" never stands for "error".
Affects: W061 demo; a candidate rule for every demo.

## D099 · 2026-12-08 2:48 PM ET · Sean Brennan  ← Q105, Q106 (A, amended), Q107 (go)
Q105 (2:07 PM): "it is useful to show both the peak friction and peak lateral error on the same plot. But the same effect could be done by simply replacing the middle plots with essentially the same plot as the bottom one, so that the pancake stacking of plots is the road maneuver followed by the peak lateral error followed by the peak friction usage. [...] After panel 5, there doesn't seem to be much benefit to carrying these middle row plots around, but there could be great benefit to showing the differences in and similarities between lateral error and peak friction usage." Q106: "I like option A, but we lose the trend lines of the current middle plots. [...] these panels ONLY appear where they are generated (Step 4) and be the only focus at this point (remove the empty bottom plot in this panel - no information there anyway). The middle error vs taper and peak friction vs taper plots would then disappear thereafter, after panel 5 "tags" the areas we will look at hereafter. All plots afterwards, except conclusions, use the short taper anyway." Q107 (2:48 PM): "Q107 go. Good reasoning overall."
Meaning: three rows stacked, full width: road map, then lateral error, then friction use (never two y-axes). The charts' x-axis is chosen per step: road X, lined up with the map, for the driven steps (3, 6, 9); taper length for the trend (4), the worst case tagged (5) and the conclusion (10); the patch's place, one dot per run, for the patch steps (7, 8). Steps 1-2 show the road only (no empty charts).
Affects: W061 demo.

## D100 · 2026-12-08 4:02 PM ET · Sean Brennan
"the peak friction use y-axis limits change from plot to plot. Let's keep them all at a range of 0 to 1.2 for consistency across the panels. [...] it may be easier to plot this simply as an error plot that goes from negative 1.5 to 1.5 in range. The sign of the error indicates the type of failure [...] deviations of the dotted line in the top direction correspond to a vehicle colliding with the cones, whereas deviations of the dotted line in the negative direction at approximately negative 0.9 correspond to the vehicle departing into the shoulder. The purpose of this distinction is that departure into the shoulder is much more forgiving, usually, in terms of potential injury or collision with work zone artifacts. But departure into the cones represents colliding with a known object and that object flying into the work zone, potentially injuring or killing someone. [...] Please keep this panel set available as a concept in case we need to rewind to this after we see the error plot results."
Meaning: friction use 0 to 1.2 on every chart; lateral error signed, −1.5 to 1.5 m, + (left of the path) toward the cones, as on the map; lane-departure lines at ±0.96 m. Round 4 (unsigned error) kept in `Project_VDClass\backups\2026_12_08_W061_storyboard_round4_absError\`.
Why: the side of a departure is the kind of failure: the shoulder is usually forgiving; a cone that is hit flies into the work zone.
Affects: W061 demo (design file sections 3 and 7.14).

## D101 · 2026-12-08 4:34 PM ET · Sean Brennan
"This looks great! Let's push this into the demos now as a release. When done, I want to push changes into GitHub to share with the students immediately, so please don't jump into next tasking after you have the script_demo updated. Also, we can look at the visibility bug later. It's a known issue with the kit agent."
Meaning: storyboard round 5 is approved; the work-zone gravel demo goes into the menu and out in a release now. Claude stops after the release text; the figure-visibility issue (L014) waits.
Affects: W061, L014.

## D102 · 2026-12-08 6:02 PM ET · Sean Brennan  (changes D087)
"Go W064. Homework is not posted, but we'll post very soon. So no need to worry about the wrappers. After that, go W005. And W006. The goal is to have renaming items appear in the same release."
Meaning: the path-following controllers move to `Functions/ControllersDriver/` under the D087 names with no DEPRECATED wrappers; the old names stop working. The VDCore homework, not yet posted, uses the new names. W064, W005 and W006 go out together in one release.
Affects: W064, W005, W006, W056, D087.

## D103 · 2026-12-08 6:28 PM ET · Sean Brennan  ← Q110
"See the implementation of the 2DOF models wherein the simulink version is compared to the Runga-Kutta implementation *after* the Runga-Kutta method is wrapped in a for-loop to implement time stepping."
Meaning (Claude's reading, applied): the three old dt7dof/st5dof test scripts keep their for loop over time, as `fcn_VD_st2dofClosedLoopRK4` does, and each step calls `fcn_VD_simulateRungeKutta` over one step (t to t+deltaT, `FigNum=-1`) instead of `fcn_VD_RungeKutta`. The controller and the old models' global memory are still updated before every step. Same results to rounding (largest difference 7E-12 m); kept as TEST 20006 of `script_test_fcn_VD_simulateRungeKutta`.
Affects: W005.

## D104 · 2026-12-08 6:28 PM ET · Sean Brennan  ← Q111
"Not in this release, but mark it as an offline task that can be done when Sean is away."
Meaning: W006 (state names instead of numbered indexing, about 300 places in about 60 files) is not in the rename release; Claude does it while Sean is away, model by model, each with its tests.
Affects: W006.

## D105 · 2026-12-08 8:34 PM ET · Sean Brennan  ← Q113 (C), Claude's 8:25 PM stiffness check (replaces Sean's 8:12 PM description)
"Okay then all of it is consistent with ISO standard. Negative slip angles are caused for a positive steering input and negative slip angles result in positive Force. That also implies that negative slip angles should yield negative aligning moments and positive slip angles should yield positive aligning moments at least around the origin. The overall shape of the aligning moment is like a stretched end amplitude distorted sine wave that is cut off at approximately positive and negative 110°. Previously, Sean said that it was the negative of this ... Of relevance to this discussion, the main use of the aligning moment in the models is for estimating road friction. And the equation to estimate road friction may have been derived in SAE which would fully explain a highly localized sign convention change within the model. This change is this area may be necessary to use the friction estimator."
Meaning: VDClass follows ISO for tires. Slip angle = atan(vy/vx) - steer; cornering stiffness positive; Fy = -Calpha*slip near the origin; Mz has the sign of the slip angle near the origin (positive slip, positive Mz), shaped like a stretched, distorted sine cut off near +/-110 degrees. The fixed MATLAB brush Mz (B001, D055) already follows this. A local sign change may be kept where a friction estimator derived in SAE needs it, if it is documented there.
Affects: W067, B007.

## D106 · 2026-12-08 9:30 PM ET · Sean Brennan  ← Q114 (A)
"Q114 (A)": Claude, by script, edits both sets of blocks in the four Simulink models (st5dof, dt7dof aligning moment, both friction models), saves each in its own release, and reruns the comparisons and the friction tests.
Meaning: the Mz blocks take |slip| and multiply the result by sign(slip) (ISO, D105); the friction estimator's Xi blocks take |slip| and the estimator gets sign(slip)*Mz, as the MATLAB estimators do.
Affects: W067, B007.
Applied 9:41 PM to 8 models, not 4: the scan found the same aligning-moment block in the dt7dof path-following, full-control and steering-control models, and Claude fixed them the same way, so the library has one sign rule (reported to Sean 9:46 PM).

## D107 · 2026-12-08 9:45 PM ET · Sean Brennan  ← Q115 (A)
Q115 (A) "New branch after merge": Claude waits until Sean merges `claude/2026-12-08-renames`, then commits the W066/W067 work (8 fixed Simulink models, 2 wrappers with tests, 2 comparison scripts, the review doc, 2 images) on a new `claude/` branch from `main`. The rename release stays on its own.
Affects: W066, W067.

## D108 · 2026-12-08 11:57 PM ET · Sean Brennan  ← Q116 (C)
Q116 (C) "All in Medium": the seven items of the two demo threads (W069 MATLAB = Simulink demo for every model; W074 THINK on the ladder's course and look; W071 runner, W072 drawings, W073 animation engine; W070 animated ladder demo; W075 side-by-side model doc) go to Medium, after W066, W010, W056, W045, W031; the current order is kept.
Affects: W069–W075.

## D109 · 2026-12-08 11:57 PM ET · Sean Brennan  ← Q117 (other)
Q117 (when to hold the W074 THINK on the ladder's course and how each model is drawn): "After developing a comparison of tire models (another script_demo item we need to discuss tonight)".
Meaning: the W074 THINK waits for a new menu demo comparing tire models; that demo is discussed with Sean tonight and gets its W-ID then.
Affects: W074, W070.

## D110 · 2026-12-09 12:57 AM ET · Sean Brennan  ← Q121 A
Q121 (the DebugTools input checks made the old ode-style st5dof/dt7dof model functions 2–2.5× slower): "A Env flag (Recommended)": the 26 functions read MATLABFLAG_VD_FLAG_CHECK_INPUTS and MATLABFLAG_VD_FLAG_DO_DEBUG, as the IVSG template does; checks stay on by default, and a long run can switch them off.
Measured after: dt7dof open-loop comparison 15.9 s with checks, 3.0 s with both flags '0' (5.9 s before W007); st5dof 8.2 s and 1.8 s (3.9 s before).
Affects: W007 (done), the files in `Functions/st5dof_MATLAB` and `Functions/dt7dof_MATLAB`.

## D111 · 2026-12-09 1:32 AM ET · Sean Brennan  ← Q122 C
Q122 (which Magic Formula version the load stage follows): "C Both (Recommended)": two load stages, first the Pacejka '94 form (racer.nl), then the MF-Tyre 5.2/6.x form (TNO presentation).
Affects: W077.
Correction (Claude, 1:37 AM, after reading Sean's saved copy): the racer.nl page calls its coefficient set (a0–a17, b0–b13, c0–c17) the 1989 version, "Pacejka89", not '94. The question had labelled option A '94 from memory. The page also gives MF 5.2 source code. The decision stands as meant: first the racer.nl coefficient form, then MF 5.2/6.x.

## D112 · 2026-12-09 1:32 AM ET · Sean Brennan  ← Q123 B
Q123 (how the aligning-moment panel is scaled): "B Mz/(Fz x patch)": the panel shows Mz/(Fz × contact-patch length), unit-free like the force panels.
Affects: W076 (`fcn_VD_plotTireCurves` and its test).

## D113 · 2026-12-09 1:32 AM ET · Sean Brennan  ← Q124 A
Q124 (how Claude reads Sean's two Magic Formula references): "A Sean saves them": Sean saves the TNO PDF and the racer.nl page into `Project_VDClass\scratch\W077_refs\`, and Claude reads them there.
Affects: W077 (its load stages wait for the files).

## D114 · 2026-12-09 10:06 AM ET · Sean Brennan
Demo documentation in two kinds: "to separate and organize the documentation let's keep deep details and specifics within a technical document just like you did here with tire curves. We'll have a separate set of documents that are clearly labeled as demonstration explanations. For example, with this tire work, the file would be called: Documentation_VDClass_DemoExplanation_TireCurves.md." The explanation "is just a paragraph summary of what the user is expected to notice panel by panel", points to the technical doc for details, and "goes through the questions and design thoughts that guide the creation of a menu item within the script_demo_VD main menu", including "choice of parameters, intentional omission of certain results, etc." It is also for students "who want to understand more deeply what the demonstrations are trying to show."
Affects: W076 (its explanation doc first, used as the template to finish the demo), W082 (one per existing demo).

## D115 · 2026-12-09 10:07 AM ET · Sean Brennan  ← Q125 (A)   REPLACED by D119
"Q125 (A) - the writeup on this, as just requested by Sean, is to clarify this question further and document the results. For now, let's use (A)." The parameter builder puts half the contact patch length (brush theory's a) into `contact_patch_length`, as the brush moment code reads it.
Affects: B008 (fixed), W085 (the write-up and diagram).

## D116 · 2026-12-09 10:06–10:08 AM ET · Sean Brennan
Order: the saturated linear tire now (W083), then W076 with the models already built ("I'd like to get W076 out of the way with the models we already have"), then W078 and W079. Dugoff, LuGre and the load-dependent Magic Formula are added later as panels of the demo.
Saturated linear tire, as Sean defined it: "It's simply the linear tire up to the force value that is equivalent to full skid. The moment diagram would come simply from the multiplication of the lateral force times the pneumatic trail value. This method is a very poor approximation, but is commonly used for control systems design because the model is very easy to represent in an optimization framework."
Affects: W083, W076, W078, W079.

## D117 · 2026-12-09 10:15 AM ET · Sean Brennan  ← Q126 (A)
Q126 (where the tire-model comparison demo goes in the menu): "A: new item (Recommended)": a new menu item, "Tire models compared", right after "Tires"; "Tires" stays as it is.
Affects: W076.

## D118 · 2026-12-09 10:20 AM ET · Sean Brennan  ← Q127 (A)
Q127 (when W086 runs: the load-stage figures fixed to one tire, B010, B011, and the load stages given an aligning moment): "A: W076 first (Recommended)": finish the W076 menu demo with linear, brush, saturated linear and the stage-3 Magic Formula, then W086, then W078 and W079. TireCurves section 5.1 carries a warning until W086 is done.
Affects: W076, W086.

## D119 · 2026-12-09 10:26 AM ET · Sean Brennan  (replaces D115)
The B008 fix, as Sean meant it: "In normal English, the word length means total length, not half length. It's fine to change the parameter file to ask for a patch length that is half the total length. But that needs to be very clear in the request to the user. [...] The intended correction was to allow the user to actually enter the patch length as the total length of the contact patch. As the name implies. And have the brush moment code divided by 2. Not change the definition of length throughout the entire code set to meet the expectations of one minor function. It's the functions expectations and wording that are weird and seemingly wrong. not the rest of the code in the VD library, or the query to the user."
So: `contact_patch_length` is the full length everywhere; the brush moment and friction-estimator functions and the Simulink `tp0` blocks use half of it (this was Q125's option B as written; D115 had applied option A).
And (10:28 AM): "codes are often shared and developed without clear documentation or diagrams. And unless we add diagrams and explanation to our own work, we're just continuing the same problem forward." (L017)
Affects: B008, W085.

## D120 · 2026-12-09 4:06 PM ET · Sean Brennan
"Sean added a DemoScripts folder on root to put all demo scripts that are not the main script. Claude will have to update script_demo_VD folders included in the path accordingly, and please move the scripts into that location."
Done: the 17 menu demos are in `DemoScripts/`, which is in `ProjectFolders`; `script_demo_VD.m` stays at the root.

## D121 · 2026-12-09 4:17 PM ET · Sean Brennan  ← Q129 (A)
Copyrighted references copied from VDCore live only in `LargeData/` (git-ignored, never committed). The docs cite them (authors, year, title, DOI or publisher link). Sean (4:09 PM): "Preference is simply not to put them into commits if not necessary." Not chosen: a password-protected zip committed to git.

## D122 · 2026-12-09 4:17 PM ET · Sean Brennan  ← Q130
"Sean has gone through the folders to delete solution sets and student submissions. Of note, in the LuGre folder, there's notes about Alex, Bobby, and Sean versions. These are names of engineers on my team. Technically they are students but their codes are legally required to be public domain as they were paid by public supported funding."
So the LuGre reference code and its version notes by team members are not student personal information and may be used and cited like other public research code.

## D123 · 2026-12-09 4:26 PM ET · Sean Brennan  ← Q131, Q132
What stays in VDClass's `LargeData/` (git-ignored, never committed):
- Homework, solutions, homework zips and per-problem scripts stay, and Claude may open them: "item 1.1 was saved for Claude. These are the solutions that Sean wrote. for the class. Same is true for the zip files. [...] All the solutions and models found in here were written by Brennan or Brennan with a student with the intent for distribution. Students sometimes want to submit their names so that they have credit, and that's perfectly acceptable use."
- Removed: the Bridgestone/Firestone slides ("need to be deleted. And Sean will do that right now"), the ADAMS manuals ("were public release when given to Sean. But let's delete those as well, just to be safe, if we don't need them"), and the ToAdd / torque-vectoring items (Sean deletes them).
- Names in research-group files: "There's roughly 250 students that have helped out in my research group. So it's nearly impossible to list all of them, and even listing them is not helpful because there's so much name overlap." Claude points Sean to the specific file; Sean opens it and checks.
Replaces the earlier caution not to open the lecture folder's `Homework Questions.zip` (2026-12-09 12:26 AM, folder-access log), for the copy in this repo's LargeData.

## D124 · 2026-12-09 4:30 PM ET · Sean Brennan  ← Q132
The two 1-D pure-sideslip LuGre Simulink models in LargeData (Lesson 29 `References\1-D Pure Sideslip LuGre\`): "the student, Hang Yang, was a member of my research team and this is his past contribution to efforts in tire modeling. It's public domain." Kept; W079 (LuGre) may use them and credits the author.

## D125 · 2026-12-09 4:37 PM ET · Sean Brennan
LargeData is kept storage, not a sorting ground; no backup until it is sorted: "For the backup request, I'd rather not do that until we clean out all the items we don't need. And that means assessing the items there against the tire models that we have to see if there's really anything new to add, whether the material backs up and supports some of the assumptions of the models we have,, whether the material provides parameters that are useful for the models,, etc. In other words, the purpose of large data in terms of archival cold storage is not meant to be a sorting ground, but rather a long-term, intentionally kept and organized data storage location. We're using that right now as a holding spot until we organize the data here. And that's okay, because it is backed up in cold storage through VD Core."
So: no LargeData backup reminders until W089 has sorted it; the copies are safe meanwhile because VDCore's originals are backed up.

## D126 · 2026-12-09 4:41 PM ET · Sean Brennan
Why the tire models are being built: "For reference, the next big task requires a [tire] model that is suited for use in variations with normal force. And the purpose of populating the [tire] models portion of the code set was to make sure that this was available and at least somewhat validated." (Voice to text wrote "tighter" and "higher"; Sean corrected both to "tire".)
So the tire work's goal is a load-sensitive tire model (force and aligning moment that change correctly with Fz), checked against published data. Affects the order of W086 (Magic Formula load stage, B010, B011, Mz), W076, W078, W079, W089.

## D127 · 2026-12-11 ~1:20 AM ET · Sean Brennan  ← Q137 (B), Q138 (A)
AnimateCar3D's body pitch/roll-from-acceleration helper (REQ_AnimateCar3D_W013) comes into VDClass now, before the tire discussion resumes (Q137 B: "Yes, now"). Claude may read the offered copy in AnimateCar3D's scratch folder, read only (Q138 A); that folder was added to `CLAUDE.local.md`'s approved list. Work item W091.

## D128 · 2026-12-11 1:25 PM ET · Sean Brennan  ← his look at `Images/W073_modelLadderLanes.gif` (no Q)
The animated model ladder keeps W073's style ("This is exactly the right style that Sean was thinking"). Changes, in Sean's order ("get the maneuvers set up with the timing and then next overlay the vehicle simplified representations according to each model"):
1. A maneuver that is not just a lane change: "more of right and left motion but with a general steady climb upwards so that the model's that are of low order slowly disappear"; "the point mass model is only seen and tested against the others for straight line driving, which is a bit trivial". Keep "some more focus on the kinematic model before it disappears" (W095).
2. Then a stick figure on each point, "illustrative of the model being used" (W072).

Priority: "a medium to low priority item. And there's some high priority items ahead right now." The design file was renamed to a demo doc, `Documents/Documentation_VDClass_DemoModelLadderAnimated.md` (section 4 holds his full words).

## D129 · 2026-12-11 1:37–1:39 PM ET · Sean Brennan  ← Q142 (in his words), Q143 (A)
OpenStreetMap routing (W096) is built in VDClass and exported later: "The other repo literally ONLY downloads OSM files - it can do nothing with them yet. ... development of the routing tool is needed here, so it may make sense to work on that here and then export it when done. Also, the other repo isn't set up with an agent yet, and getting that working is quite a bit of delay." Claude downloads the campus OSM extract itself, into the repo's `Data` folder (Q143 A): "Please do (A) and save to the Data folder. Students in the class will want to reuse exactly this same data."

## D130 · 2026-12-11 1:44 PM ET · Sean Brennan  ← Q144 (A)
OpenStreetMap data under the ODbL may be downloaded and kept in the repo, although the kit's download rule allows only CC0 and "Free Standard": "Yes, ODbL OK for OSM". Conditions: a LICENSE note beside the file (source, ODbL, date), "© OpenStreetMap contributors" on every figure and GIF made from it, and L022 so the kit's license list adds ODbL for map data.

## D131 · 2026-12-12 about 2:25 AM ET · Sean Brennan  ← Q145 (A)
The general map drawing of `fcn_VD_plotDriveOnMap` moves to the PlotRoad library, after MRG004 is merged. Sean, 2:22 AM: "Seems like fcn_VD_plotDriveOnMap should live in PlotRoad." Q145 A: "Merge now, then move". VDClass keeps a short function of the same name that looks up the vehicle's numbers and calls PlotRoad's.
Affects: W097.

## D132 · 2026-12-12 about 2:25 AM ET · Sean Brennan  ← Q146 (B)
The map-to-drive demo (`script_demo_VD_osmRouteDrive`) is a main-menu demo, listed for new users, and its document is a demo explanation under D114. Sean, 2:22 AM: "this is for a demo item in the main menu, right? If so, shouldn't it have a _DemoExplanation_ in the name?" Q146 B: the menu and the rename before the merge, under "For new users". Claude put it last in that group (item 7), so items 1 to 6 keep their numbers.
Affects: W096, `Documentation_VDClass_DemoExplanation_OSMRouteDrive.md`.

## D133 · 2026-12-12 about 2:53 AM ET · Sean Brennan  ← Q147 (A)
The main demo script takes every folder that belongs to another git repository off the MATLAB path, for that session only, even when no function name matches VDClass's; personal folders and MATLAB add-ons stay. Sean, 2:52 AM: "Specifically, the VD core path items are still there." Q147 A: in VDClass now, and DebugTools is asked to build it into `fcn_DebugTools_cleanPath`; VDClass's own version goes after that release.
Affects: B013, W099, `script_demo_VD.m`.

## D134 · 2026-12-12 2:57 AM ET · Sean Brennan
The path clean-up's messages are the same in every repo and come from the DebugTools call itself. Sean: "I'm trying to make all the repos give similar behavior, and so would prefer if the path cleanup messages were consistent across all the repos. And the best way to do this is to have those messages delivered from the debug tool call itself with some type of verbose flag turned on." VDClass's own menu lines are a stopgap until that release.
Affects: W100, B013, `script_demo_VD.m`.

## D135 · 2026-12-12 3:32 AM ET · Sean Brennan  ← Q148 (A)
The main demo's history is written in full only for the release in progress. Sean, 3:28 AM: "verbose comments until release, one line summaries after, with verbose comments moved into the release notes." The full notes live in their own file, `Documents/Documentation_VDClass_ReleaseNotes.md`, newest first; the README's "Release notes" section links to it (Q148 A). Templates keeps them in the README today, so it is asked to allow this.
Why: "one fact, one place", and the demo page is easier to read and edit.
Affects: W101, `script_demo_VD.m`, `README.md`.

## D136 · 2026-12-12 3:32 AM ET · Sean Brennan  ← Q149 (A)
The same rule is asked of every repo, in three places: DebugTools (the release check warns), Templates (a release checklist and a step for older repos), and the kit (Claude's release steps, as a must).
Affects: W102, W103, W104.

## D137 · 2026-12-12 3:38 AM ET · Sean Brennan
Running a demo again never moves, resizes or undocks a window that is already open, and every window has a name that says what it shows. Sean: "the user can decide this and do this. But we don't want to rearrange the windows each time it's called"; plain figure names "1, 2, 3, 4" are "confusing because they are too plain". For the map-to-drive demo: the whole-route map, the camera view and the speed panel live in one window and are played live together, in red to green and in blue to white, with very light distance labels on the route.
Chosen by Claude, open to change: one window plays both color schemes, one after the other (blue stays at the end); 3 times real time; a new window follows MATLAB's docking default.
Affects: W105, B014, W106, `script_demo_VD_osmRouteDrive.m`, `fcn_VD_plotDriveOnMap.m`.

## D138 · 2026-12-12, answered between 4:14 and 4:29 AM ET · Sean Brennan  ← Q150 (A), Q151 (A)
The release after MRG004 also carries W106 (demo windows stay put) and W099 (the temporary path clean-up comes out). The 11 W096 pictures that no document shows (about 27 MB) are removed before the merge, which is then a "Squash and merge", so they never enter main's history. The history clean-up (W101) comes after this release.
Affects: MRG004, W106, W099, W101, `Images/`.

## D139 · 2026-12-12 5:09 AM ET · Sean Brennan  (the priorities list, item by item; changes the order set by D086, D116, D126 and D128)
1. The map export (W096): "medium to low priority. The OSM repo has not been stood up yet, but it's probably going to come soon. Maybe in 2 weeks."
2. The tire discussion (W092) "really concerns coming up with more of a truth model. That all the other models are held up against. The tire models we have now are adequate for teaching, but for good research work, we want to follow up and do this well." "For now, 1.2 should be a low-medium priority also because it's something that Sean plans to do over the Next several weeks."
3. W076, W086, W085, W089, W078, W079 and W084 depend on W092 and move with it. Claude moved W077 and W088 too, since they belong to the same tire work.
4. The demo polish (W093) is "more of a high medium than really high priority". The animated ladder and its stick figures (W095, W072, W070) are "higher priority than item 1.10 [W093], just because it feeds into item 1.10 very well."
5. W066, W069 and W010 stay medium: "not urgent, but not unimportant either."
6. W056 is closed, "because that's now done in VD Core."
7. W031, W074 and W075 "require more context for Sean to assess".

Not discussed, placed by Claude: W052 and the short follow-ups that wait on other repos (W100, W102, W103, W104, W097) went from High to Medium.
Affects: the Priorities list in `work_queue.md`.

## D140 · 2026-12-12, answered between 5:11 and 5:14 AM ET · Sean Brennan  ← Q152 (A), Q153 (A), Q154 (A)
1. Q152 A: W031 is closed; any check of the homework's error limit (D024) belongs in VDCore.
2. Q153 A: W074's THINK is folded into W095 and W072: Sean reviews the maneuver, then the stick figures, as each is made. W070 no longer waits for W076 (replaces D109).
3. Q154 A: the document comparing the models side by side (W075) is written right after the animated demo (W070), with its pictures.

Affects: W031, W070, W072, W074, W075, W095.

## D141 · 2026-12-14 9:46 AM ET · Sean Brennan  (changes the order of D128)
"Let's jump back in, starting with item 1.2 and then item 1.1. For context, this is W072 first, then W095. The idea is that W095 may be improved by the results of W072."
Affects: W072, W095.

## D142 · 2026-12-14, answered between 9:48 and 9:52 AM ET · Sean Brennan  ← Q155 (A), Q156 (other), Q157 (A)
1. Q155 A: the stick figures exaggerate small wheel angles by a stated factor, written on the figure.
2. Q156: "Let's refine the function call now that ONLY does the stick-figure plotting, before modifying ANY demos. The reason: this function is likely going to be exported to another repo that will soon become a utility here, a repo focused only on drawing a vehicle in 2D." So W072 first settles the call of one stand-alone drawing function, which calls nothing else of VDClass's; no demo (and not the animation engine) changes until then.
3. Q157 A: wheel colors blend smoothly from red (full brake) through blue (no torque) to green (full drive).
4. Sean, 9:56 AM, on Q156: "we want to functionalize the plotting call very explicitly here so that we set up the input and output arguments very clearly. For the other repo to use as a template." So the call itself (its inputs, outputs and their documentation) is the main product of W072, to be copied as the pattern by the 2D vehicle-drawing repo.
5. Q158 (how slip shows): "Let's try out a flag option that has (A) as one option, and shows the force vector (as a quiver arrow out the middle of the wheel) as another option, and perhaps even a 3rd option for both. The difference between kinematic and dynamic models then becomes explicit: kinematic models do not have forces, dynamic models do." So a flag chooses: a travel-direction line at each wheel, a tire-force arrow from each wheel's center, or both; the arrows need the tire forces as an input.
6. Q159 (the draft call of 9:52 AM): Sean will add comments in the chat; no code until then.
Affects: W072, W070, W093.

## D143 · 2026-12-14 10:04 AM ET · Sean Brennan  ← Q159 (comments)
How the drawing function's arguments are grouped: "we want to keep the arguments clean enough that they can be templated clearly across different usages. This suggests that we may need a general structure to follow, where each item is likely to become a structure type". The structures need not match across repos ("we can have functions that reshape data as needed"), but the argument list must be clear. Three inputs, in order:
1. A descriptor of the vehicle, the constants: "For now, this is the parameters. Later, it may include the vehicle name, e.g. "2009 Honda Fit", and other details."
2. The states, the time-varying items: "the vehicle pose, slip angles, wheel angles, and any other variables that relate to the outputs of this repo including inputs to the system (steering angles, torque inputs, etc) that may be required for drawing or representing vehicle motion."
3. The plotting details: "coloring, handles, etc. This is where one would store all the details that would be needed or could be entered by the user to specify specifics about the plot."
Why: "to avoid input argument lists that become very difficult to specify, particularly in a position-based argument style." And: "we want the function to absorb either position style arguments or name value style arguments. [...] in this repo, especially with new functions, we should try to support both." (The both-form pattern, KIT-D031.)
Affects: W072, and the pattern for later drawing functions and the 2D drawing repo.

## D144 · 2026-12-14, answered between 10:04 and 10:20 AM ET · Sean Brennan  ← Q160 (A), Q161 (A), Q162 (A)
1. Q160 A: the drawing function's states use README C5's wheel order, FL RL RR FR; `fcn_VD_simulateModel` is changed to C5 as its own small item (W107).
2. Q161 A: the plot details come only as one structure (`PlotDetails=` or positional), not field by field.
3. Q162 A: draft 2 of the call (posted 10:04 AM) is approved: build `fcn_VD_plotVehicleStickFigure(vehicleDescriptor, vehicleStates, PlotDetails=..., FigNum=...)`, positional form also accepted, returning `[plotHandles, drawnPoints]`; then its test and a comparison sheet of the five models. No demo changes.
Affects: W072, W107.

## D145 · 2026-12-14, answered between 10:31 AM and 12:04 PM ET · Sean Brennan  ← Q163 (A)
At the animated ladder's 50 m view the stick figures' details cannot be seen. Q163 A: W095 narrows the ladder's view to about 15 m wide, so the vehicles are drawn true to size and their details show; each lane shows less of the maneuver at a time. No larger-than-life drawing option.
Affects: W095, W070.

## D146 · 2026-12-14, answered between 12:04 and 2:16 PM ET · Sean Brennan  ← Q164 (B), Q165 (other)
1. Q164 B: the stick-figure look needs changes before W072 closes; Sean's changes to come in the chat.
2. Q165 (what "a steady climb" means for the ladder's maneuver): "Let's review patterns in discussion, none of the above seem correct." So none of Claude's three readings (drift, harder weaving, both); the maneuver is settled in a discussion before W095 builds anything.
Affects: W072, W095.

## D147 · 2026-12-14 2:24 PM ET · Sean Brennan  (the ladder's maneuver; settles "steady climb", D128)
Claude's pattern 2.1 of 2:18 PM is right: "It is the camera that is climbing over vehicles that are more or less maneuvering in synchronization as they are following a winding, twisting road. It is an interesting idea to make the road more and more twisty as the vehicles move along, but not necessarily essential. It is not a good idea to have any of the road situations be a straight traversal, because any vehicle model will predict the same behavior, and so there's really nothing for the user to notice. The goal is to put the models side by side so that the differences in vehicle behavior are visually obvious when comparing the models side by side. It is not expected that any more than 3 models will be visible at one time due to the camera panning up."
Affects: W095, W070.

## D148 · 2026-12-14 2:24 PM ET · Sean Brennan  ← Q164 (B), his changes to the stick figures
"the st2dof image is incorrect. The 5dof and 7dof show arrows that give tire forces, yet the 2dof does not. Which is confusing because the 2dof model relies on tire forces. In the same way as does the 5dof model. The 5dof model is expected to show forces in the lateral and longitudinal direction, and so perhaps a clarifying way to show this is to have arrows come off in two directions in the 5dof model. And 7dof model as well. The 7dof model diagram shows directional tire forces in the stick figure diagram and yet the 5DOF model does not, and even this difference is confusing. It's also unclear why the kinematic model does not show a path line passing through the tires. Especially because the tires themselves in this particular model have to exactly follow the path line. That's the distinguishing difference between the kinematic model and the st2dof model". The redrawn sheet goes in the chat, not in `Images/`.
So: tire forces are drawn as two arrows per wheel, along the wheel and across it (st2dof: across only, it has no longitudinal force); every dynamic model shows its forces; the kinematic bicycle shows its travel lines, which lie exactly along its wheels (no slip).
Affects: W072.

## D149 · 2026-12-14, answered between 2:28 and 5:48 PM ET · Sean Brennan  ← Q166 (A), Q167 (B), Q168 (A)
1. Q166 A: every W-numbered image in `Images/` is renamed after the document that uses it, `<DocTopic>_<what>.<ext>` (the document's name without `Documentation_VDClass_`), with git mv; every link is updated and checked; the rule goes to Templates as a change request (L024).
2. Q167 B: `Images/parkingXIntercepts.gif`, used by no document, is removed (git rm, in a commit Sean reviews); `fcn_VD_parkingSolveUTFromStandardTurn` can make it again.
3. Q168 A: in the animated ladder, every model is driven by the same path-following controller (same look-ahead and gain), so all stay near the road and the differences show in steering, slip, forces and how tightly each holds the line.
Affects: `Images/`, the documents that link to it, W095.

## D150 · 2026-12-14 9:44 PM ET · Sean Brennan  (stick figures, round 2 review)
"For stick figures with X-axis arrows, can we make the x-axis arrows a different color than y-axis, for clarity? The small/dark arrows get lost in the tire. Perhaps a light green (but a shade that won't match the tire color)? [...] the current dark color is hard to see". And: "it's not clear why st5dof rear tire have no forces, but 7dof does - guess is because it is FWD and not braking, which is OK, but hard to eval visualization if 5dof and 7dof situations are different. Perhaps do 2 rows: top in moderate braking, bottom in moderate acceleration, same turns though?"
So: longitudinal arrows get their own light green (`LongitudinalForceColor`), lateral stay purple (`LateralForceColor`); the review sheet has two rows, braking and accelerating, with the same turn, and dt7dof's wheels carry exactly st5dof's axle values split in two.
Affects: W072.

## D151 · 2026-12-14, answered between 9:46 and 9:59 PM ET · Sean Brennan  ← Q170 (B), Q171 (B)
1. Q170 B: one scale for every force arrow, made larger: 1 m = 1000 N (was 2000 N), so lengths stay comparable; the lateral arrows reach past the body.
2. Q171 B: round 3 is not yet approved; more changes to come from Sean. W072 stays open.
Affects: W072.

## D152 · 2026-12-14 10:02 PM ET · Sean Brennan  (stick figures, round 4 review)
"The green doesn't work for deceleration - conceptually, it is too confusing. The challenge seems to be to define colors for the longitudinal direction that are logical (green = acceleration, e.g. "go" , red = deceleration, e.g. "stop"). Can Claude try perhaps 4 different panels (each with 2x5 plotting) with different hues or depths of green and red, so Sean can ID colors that seem to stand out well from both the front and rear tires?"
So: arrows along the wheels are colored by direction, forward = drive ("go", a green), backward = brake ("stop", a red): `DriveForceColor`, `BrakeForceColor` replace `LongitudinalForceColor`. Four color options drawn for Sean to choose from (Q172).
Affects: W072.

## D153 · 2026-12-14, answered between 10:05 and 11:27 PM ET · Sean Brennan  ← Q172 (D)
Q172 D: pure green drive arrows and pure red brake arrows, and plain gray wheels; these are now the function's defaults (`WheelColors="plain"`; the torque colors stay as the option `"torque"`). Sean, 11:27 PM: "That was really helpful to show all the options together, made it clear that the issue was combining tire colors with force colors, which made understanding worse, not better." W072 closed with this sheet.
Affects: W072, and every demo that will use the stick figures (W070, W093).

## D154 · 2026-12-15 3:31 AM ET · Sean Brennan  ← Q173 (C, discuss first), Q174 (A)
The work queue's goals, after Claude's drafts G1 to G4 (made in the cards conversion, 2026-12-15 01:58). Sean rewrote three, in his words:
- G3: "Each tire models is cross-model consistent, physically justified, compared on one plot, and documented with their sources."
- G4: "The repo installs well as a core utility for use within other IVSG repos: clear layout and names, code organized clearly within the repo, non-related codes moved of this repo to other repos where it belongs. Done when: the Template v1.4 rules are met, the old-code moves are applied, and all functions and scripts reside in clearly designated folders with supporting demonstration scripts, comparison scripts, and documentation."
- G5: "The repo has processes to stay tidy and responsive: shared release rules, internal mechanisms to rapidly respond to requests received, and an internal list of other repos that have or are likely to require coordination activities, documented in the README."
Q174 A (on the question card, 3:20 to 3:31 AM): add a goal for the repo's core, the backward direction (maneuver envelopes, transforms, the Runge-Kutta solver; `CLAUDE.md` "Purpose"). Sean's G5 took the number, so it is G6, in Claude's draft wording. Q175 (G4's done-when) went unanswered; Sean's G4 text replaces it. G1 and G2 were not changed and keep "(draft)"; G5 and G6 have no done-when yet.
Affects: the work queue's Goals; card #11 (W049) now under G6. Cards' Goal fields are otherwise still as set at 01:58: those about release rules and requests (W108, W102, W104, W060 and others) may move from G4 to G5 at the next session.

## D155 · 2026-12-16 4:20 AM ET · Sean Brennan
Demo work waits for Templates. Sean, 4:20 AM: "HOLD. Templates is updating the demo example to bring significantly new functionality. That functionality will greatly help us debug the demos here. So we are waiting for that to finish." Before the hold (2026-12-15 11:55 PM), Sean had set the session goal: "quickly finish up cards 1-5, and maybe 6". No work had started.
Affects: W107, W095, W070, W075, W093 (cards #2 to #6). Resume when Templates' demo example update is released and Sean says go.

## D156 · 2026-12-16 5:35 AM ET · Sean Brennan
Claude's work on VDClass moves to Sean's organizational account. Sean, 5:35 AM: "my organizational account was just set up. And it has significantly more compute hours for tasking here, and the work in VDClass is related to my research, not my personal work. It would be good to migrate into that account space in terms of the agent's operation." This session (personal account) shut down with a handoff.
Affects: every session after 2026-12-16 5:35 AM; the handoff's checks for the first session in the new account.

## D157 · 2026-12-17, answered between 1:11 and 1:20 AM ET · Sean Brennan  ← Q178 (in his words); ends the hold of D155
Tonight's unattended run, in Sean's order: "Quickly decide a maneuver to use for animated latter with climbing camera. See updated Templates demo styling, and using this, convert existing demos into new form in Templates to allow play/pause/step/panel jumping and to push all demos into main menu interface. Then work down the card list in card order, skipping items that are blocked or that require permission requests."
So: (1) the ladder maneuver (D160); (2) every demo in `DemoScripts/` moves to Templates' v1.6 form (panels through a copy of `fcn_Templates_demoPanels`, the figure menu `fcn_Templates_demoMenu` replacing the DebugTools menu in `script_demo_VD.m`, an explanation file per demo), as W109; (3) then the cards in rank order, skipping Blocked cards and any step that would raise a permission prompt.
Why the hold ends: Templates released `Templates_2026_12_16` (template v1.6, its demo-panels work), the release D155 waited for.
Affects: W109 (new), W107, W095, W070, W075, W093, `script_demo_VD.m`, `DemoScripts/`.

## D158 · 2026-12-17 about 1:20 AM ET · Sean Brennan  ← Q177 (B)
Demo story lines that run past the figure's edge are wrapped, keeping their words; the narration area grows to fit. In v1.6 the story lines become each panel's narration lines.
Affects: W109, W093.

## D159 · 2026-12-17 about 1:20 AM ET · Sean Brennan  ← Q179 (A)
When the overnight run meets a look-and-feel choice with no one to ask, Claude takes the default, records it as a Q-item in the work queue and in the morning review file, and goes on. Sean judges everything in the morning from one review `.md` with pictures.
Affects: tonight's run (W109 and the cards after it).

## D160 · 2026-12-17 about 1:24 AM ET · Sean Brennan  ← Q180 (A, with changes in his words)
The animated ladder's maneuver (W095): Claude's option A, a road whose bends tighten along it, driven at a steady 20 m/s, peak lateral acceleration rising from about 2 to about 7 m/s². Sean's changes: "don't make the bending repetitive. We want this to be visually interesting, with some randomization of rightward/leftward motions, lengths of curves, smooth transitions between straight and curved roads (e.g. a spiral connector). Also suggest each path exist on a single-lane "road" (12 ft lane width, light grey background) perhaps even with very simple semi-transparent blocky "trees" between the separate roads (each model is on it's own road) and feel free to add similar simple roadside items for visual interest."
Claude's reading, open to change: short straights appear only as connectors between bends (D147 still rules out a straight traversal); the randomness uses a fixed seed, so the road is the same on every run; lane width 12 ft = 3.66 m.
Affects: W095, W070.

## D161 · 2026-12-17 about 2:19 AM ET · Sean Brennan  ← Q182 (A), after his PAUSE at 2:17 AM
The overnight run goes on with one batch MATLAB at a time and no MATLAB-running forks; animations are checked by sampled frames. osmRouteDrive stays in its old form for tonight (fork D's attempt kept in scratch). Why: Sean, 2:18 AM, the system warned that more than 12 GB of memory were in use (L025).
Affects: W109, the rest of tonight's run.

## D162 · 2026-12-17 3:36 to 4:44 AM ET · Sean Brennan  (the animated ladder's layout; answers Q181 for two models)
Sean, 3:36 AM, on the 15 m view (one model in view at a time, no name on it, a slow start): "Let's perhaps mock this up with just 2 vehicles side-side first, and not add 3rd until layout is ready. Let's do the easy ones: point-mass vs kinematic". On the mockup (both roads in view, the view about 30 m wide, each name beside its vehicle), 4:44 AM: "the visuals look much better, and the position of the camera looks good in terms of fitting the vehicles together."
So: the view is sized to hold the roads in view (setting roadsInView, now 2), its width following from the plot box, not fixed at 15 m (replaces D145's width for this demo); the third model waits until the layout is settled.
Affects: W070, W095, Q181.

## D163 · 2026-12-17 5:05 to 5:13 AM ET · Sean Brennan  ← Q185 (B, in his words), Q184 (C, in his words), Q187 (A); Q186 open (discuss first)
The ladder's road (the same for every model, one seed) tells a story in zones. Sean, 5:05 AM: "Suggest that we have more curvature toward the end and higher speeds. Goal is to show situations that cause models to agree, and to show smal differences, and to show how they break. We might even have a shaded area at the end that is not physically feasible". 5:08 AM, on a steady speed: "how are we showing the effect of the longitudinal axis degree of freedom that is a key part of the 5 and 7 DOF models?" Q185: "I like the idea of B [...] a curve near the end of the traversal that can only be managed with hard braking. [...] two zones of breakage. One that's perhaps light gray in danger, where a vehicle that cannot slow down is going to go right off the curve. And then another dead man's curve at the very end that is so sharp that even hitting the brakes and turning will not be sufficient." Q184: "Both A and B, but road is tinted to be very white-blue for "ice". Ground around the vehicle is patchy white (or even a white semi-transparent patch object over everything?) to indicate "snow" in the areas between the road. Mu drops to 0.15 in this area."
So, in order along the road: (1) models agree; (2) small differences; (3) a danger bend, shaded light grey, passable only with hard braking first; (4) a dead man's curve at the end, on ice (mu 0.15: road white-blue, the ground patchy white snow), not passable even braking and turning. The impossible stretch is shown both on the road in the frames and in the summary plot. Q187 A: built now, shown first with the point mass and kinematic bicycle, then the other models one at a time with Sean judging each. Q186 (how each model behaves past its limit; whether the simple models are drawn as failed) is to be discussed before the dynamic models are added.
Affects: W095, W070, `fcn_VD_fillStandardReferencePath`, `script_demo_VD_modelLadderAnimated`.

## D164 · 2026-12-17 5:17 AM ET · Sean Brennan  (the model ladder gains a rung; Claude agreed)
Sean: "we have to be careful with the terminology of the 2DOF model because it's 2DOF linear if we don't have any constraint on tire force, but it's very easy to make a 2DOF nonlinear by adding a tire model to it that, for example, saturates the lateral tire force. It does suggest that we may have a 2DOF model that is currently missing in our library, and that will have to wait until after we finish the tire models. But that would be a good illustration of what the tire nonlinearity adds even laterally. And so our model tree would start off with point mass, then kinematic bicycle, then linear 2DOF bicycle, then nonlinear 2DOF bicycle, then 5DOF, then 7DOF."
So: the ladder has six rungs; today's st2dof is named "st2dof (linear)" wherever it is shown; a nonlinear st2dof (a saturating lateral tire, constant speed) is a new item, after the tire models (it takes its tire through the tire family's one interface, Q023, Q024). Claude's note: it separates what the lateral saturation adds (st2dof nonlinear) from what the longitudinal degree of freedom adds (st5dof).
Affects: W113 (new), W075 (the model-ladder doc), W070, the README's model table.

## D165 · 2026-12-17 5:21 to 5:22 AM ET · Sean Brennan  ← Q188 (in his words)
Road markings follow US practice. Sean, 5:21 AM: "the dashed lines on the road should follow standard convention, and that is a pattern that repeats every 30 feet which is a 10-foot stripe and 20-foot space. That's a federal standard. [...] The lane width should be 12 feet." Q188 (one 12 ft lane per model): "Solid edge lines, but federal rules are that the one on passenger side is white, one on driver's side is yellow".
So: each model's single 12 ft lane has no center stripe; a solid yellow edge line on the driver's (left) side and a solid white one on the passenger's (right) side. Any dashed lane line drawn later is 10 ft stripe, 20 ft gap, in meters along the road (not MATLAB's screen-pixel dashes). Checked 2026-12-17: the lane is drawn 3.658 m (12 ft) and every stick figure's body 1.745 m (`DistancesWidth`), 48% of the lane; the snow had been drawn over the roads, making them look narrower (now drawn under them).
Affects: W070, W114 (the shared road-scene function).

## D166 · 2026-12-17 5:29 AM ET · Sean Brennan  (shoulders, and the crash rule; part of Q186)
Sean: "we should have a rule that once any model leaves the road at any location, the model stops at that location. These roads are a bit off in that they are missing a shoulder on either side of the lane markings. Shoulders are typically about 4 feet minimum, but some are 6 feet or even a full lane width. But I'd probably put a 4-foot limit on that, and just have a rule that if any part of the bounding box leaves the shoulder, then the vehicle is considered crashed at that point and has to stop immediately."
So: each lane gets a 4 ft (1.22 m) paved shoulder outside each edge line; a model is crashed the moment any corner of its body box is farther from the road's centerline than half the lane plus the shoulder, and from then on it stays where it crashed, marked crashed. The same rule for every model, decided by geometry, so the simple models crash too when their driver cuts a bend too far. Claude's consequence: lane plus shoulders is 6.1 m wide, so the roads move from 8 to 10 m apart (the ground between them at least 2.1 m at the road's 35 degrees) and the trees get smaller.
Affects: W070, Q186 (partly answered), W114.

## D167 · 2026-12-17 6:02 AM ET · Sean Brennan  (the road's end is impossible by physics; ← Q189, Q190)
Sean, 5:57 AM: "the road profile at the end being a sharp curve instead of a straightaway that all vehicles will fail, even with perfect drivers. In other words, we don't want this profile to suddenly change meaning if we later decide to use a different steering controller (MPC for example). So we want a road where, theoretically, it is impossible to maneuver based on physics, not based on a particular driver setting."
Q189 (Claude's options: fixed speed, tighter than steering lock, both), Sean's answer: "A downgrade on the "straightaway" steeper than can be overcome by friction (16 degrees is allowed in mountains), with sharp turn at the end of the downgrade."
Q190 C (6:02 AM): 12 degrees (21%). Claude's arithmetic: on ice (mu 0.15) a fully braked car still gains g(sin 12 - 0.15 cos 12) = 0.60 m/s^2; even from rest, after 60 m it reaches 8.5 m/s, and the R = 20 m curve then asks 3.6 m/s^2 against 1.5 of grip. So no controller can make it, whatever it does before. (Claude first read "instead of a straightaway" as "no run-out after the curve" and removed it; the drive then stopped before the curve. Corrected 6:08 AM: the straightaway is the stretch before the curve, now the downgrade; a short run-out after the curve stays, so a drive can finish the curve.)
Sean, 6:01 AM, on the 2-D models not knowing grade: "it doesn't matter because we need to add it if it isn't there now, especially for the higher-dof models". Today st5dof and dt7dof take one fixed grade per run; a grade that changes along the road is W115.
Sean, 6:03 AM, correcting Claude's option text ("steeper than real design limits"): "16 is the % grade of the federal limit, but that's for highways. For non-highways, it could be very large numbers, and even 20 degrees has been measured." So 12 degrees is a real (non-highway) grade, not a made-up one.
Sean, 6:04 AM: "the value of friction that we have for ice is a bit high. Wet ice that Sean measured earlier this year on an open highway got down to about 0.05." Then, 6:05 AM: "We can leave everything as it is, no need to recalculate. The 0.1 value is pretty extreme already." So the ice stays at mu 0.15 (D163); Claude read "0.1" as the current value.
Affects: W070, W095, W115.

## D168 · 2026-12-17 6:20 AM ET · Sean Brennan  (how models behave past their limit; closes Q186 ← Q191, Q192, Q193)
Q191 A: one friction-limited speed plan (dry grip) for every model, so the models differ, not their inputs; the point mass, kinematic bicycle and st2dof take a speed over time U(t) (W116).
Q192 A: where a grip-free model (point mass, kinematic bicycle, linear st2dof) first asks more than the road's grip (U^2 k > mu g), a hollow ghost mark in its color, "would have slid here", stays on the road; the model drives on (W117).
Q193, Sean: "Can we program the sim with driver choice as a variable, and default to B? It would be good, later, to allow side-by-side comparisons (this one, essentially) that are the SAME model, but DIFFERENT drivers. Make sense?" So the driver is a setting of the simulation, defaulting to B: a look-ahead that shortens in tight bends (today's is already 0.75 s x speed), so the kinematic models follow the iced curve and only grip-limited models fail there; later, a demo of one model with several drivers side by side (W118).
Affects: W070, W095, W113, W116, W117, W118; D149 (one driver for all stays within one ladder run).

## D169 · 2026-12-17 6:44 AM ET · Sean Brennan  (finish the ladder demo unattended)
Sean: "Please finish up this demo item unattended. Sean approves W116, but please use judgment hereafter so that Sean can depart." Claude's plan: W116 (one speed plan), then W115 (grade along the road for st5dof and dt7dof), then the remaining rungs on the ladder, one at a time, each checked hidden; look choices take the default and are recorded (D159); one batch MATLAB at a time (L025); everything committed on the branch, a review file for Sean's return.
Affects: W070, W095, W115, W116.

## D170 · 2026-12-17 9:55 AM ET · Sean Brennan  (the ladder's two unattended choices kept; W070 finished; ← Q194)
Sean, after Claude's explanation: "Keep both choices; finish the W070 card". So the ladder's speed plan stays at 80% of dry grip (at 90% dt7dof left the road in the danger bend; at 80% both grip-limited rungs make it and still differ), and every model reads the plan by station along the road, not by time (so a lagging model brakes at the same place). W070 is finished; the README GIF its card named was not made and has no card (G1's done-when still lists it).
Affects: W070, W116, G1.

## D171 · 2026-12-17 11:06 AM ET · Sean Brennan  (menu and demo 2 feedback, from his review of card #1, W109)
Sean's points, in short (his full message is in the session; the key words quoted):
- MF1 Menu: "Menu width is too narrow, and it's cutting off the full titles ... Feel free to use more space to widen the menu as needed."
- MF2 "Each menu item at the end should have an approximate estimate of how long the menu item would take ... by simply timing the play button at standard speed".
- MF3 Demo 2: swap the pictures of panel 1 (the road) and panel 2 (the five models at the start): "logically they seem to work better that way".
- MF4 Demo 2, panel 3: "buttons along the bottom that show the possible pairwise comparisons ... if they click any of these buttons while the animation is taking place, would cause the camera to jump to the view that allows that comparison".
- MF5 Demo 2: where the danger bend starts, "a sharp curve icon at the very bottom and the very top of the road stack"; where the ice starts, a slippery-road icon, at the bottom and top of the five-road stack, beside the road, right and left.
- MF6 Demo 2 summary: the y label of the top plot is wrong (it is lateral acceleration) and the x label should be station; more panels for "four different focus areas": stations 0 to about 350 (gentle bends, "nearly all the models agree"), about 350 to 600 ("significant model variation ... the higher degree of freedom models ... have higher predicted accelerations ... larger overshoot for the same curve. They also require more steering inputs"), about 600 to 800 (the severe turn: "show crash locations"), and the ice ("designed to not be physically feasible for any vehicle ... a test of realism ... 2 of the models are not realistic and pass through, and these are clearly incorrect").
- MF7 "Startup of demo 2 takes a long time (roughly 10 seconds or more) ... time this, and put up a waitbar or similar UI to let user know their click was received".
- MF8 Demo 1: "this demonstration example looks clear and straightfoward" (no change).
- MF9 Demos 3 to 6: "Workflow 1 of 3" becomes "steering controller example 1"; closed loop example 2; 3A example 3; 3B example 4.
- MF10 Someday: "a helper function that utilizes the stick figure diagrams of the vehicle to overlay the physical meaning of the look ahead point" (W120).
Claude's note on MF6's ice panel: three models pass the ice (point mass, kinematic bicycle and linear st2dof), not two; Claude writes three, and the point mass and kinematic bicycle are the same model said two ways.
Affects: W109, the demo menu, script_demo_VD_modelLadderAnimated, the four steering-controller demos, W120.

## D172 · 2026-12-17 11:10 AM ET · Sean Brennan  (more menu feedback, continuing D171)
- MF11 "Demo 6 seems to take a very long time to load also, and therefore would also need a wait bar or some other indication that it's running. Without this wait bar, it very much seems like the demonstration has somehow locked up and is broken." (A rule for every slow-starting demo, with MF7.)
- MF12 "Demonstration 8 needs to have its UI fixed. because it's plotting on top of the menu system." (Screenshot: the OSM route map drawn inside the menu figure, behind the menu's buttons.) Demo 8 is osmRouteDrive, the one demo not yet in panel form (W110).
- MF13 Demo 8: "The animation itself plays very well and looks good. The steering of the toy vehicle within the geoplot it would be nice to be able to see the wheels change direction. But overall, this is a very good demonstration."
- MF14 (11:10 AM) "For demonstration 9, we need a parameter entry menu to replace the text-based one that we're using now." Demo 9 is script_demo_VD_vehicleParameters, an interactive Command Window menu today.
- (11:11 AM) "For demonstration 11, we are going to be working on this extensively in the upcoming card set, and so we will not be spending much time right now to refine it." Demo 11 is the tires demo: no changes now.
Affects: the menu, script_demo_VD_tuneLookAhead (demo 6), script_demo_VD_osmRouteDrive (demo 8), W110, script_demo_VD_vehicleParameters (demo 9).

## D173 · 2026-12-17 11:28 AM ET · Sean Brennan  (menu feedback, demos 12 to 18, continuing D171, D172)
- Demo 12 (brake and swerve): panels 1 and 2 are "two back-to-back text-heavy panels ... We need to think about what we want the user to remember." Panel 3 "reminds me of the Ashto guideline on curve geometry ... both curves foundationally come from the relationship of tire behavior to road friction": someday (W121). Panel 4 "would be much better illustrated by showing 3D animations of vehicles making an offset maneuver with an open loop steering input ... That repo is called Animate Car 3D": someday (W122). "So let's hold our edits on this particular demo item until that repo is ready."
- Demo 13 (assessment): to be redone from panel 3 so lateral error and arrival time read as complementary goals; arrival time against time (an ideal 45-degree line, the error a lower and upper bound); a time-space plot (arrival-time error on x, lateral error on y, time on z: "a square tube that moves upward as a green box and our measurement is a blue twisting string that ideally should stay within the box"). "This refinement is going to take a lot of iteration, and we should put this on a someday item rather than hold up release of the repo" (W123).
- Demo 14 (plotting): "fine". Units: "The standard is to use radians. So we might go through all of the plots and make sure that they all have a consistent standard. In areas such as steering angle, where some driver intuition is helpful, we may do y-axis labels on both sides of the plot, with the left side being the standard in radians and right side being degrees." (W126)
- Demo 15 (low-friction patches): "we currently [have] no model in the library that accounts for dynamic weight transfer due to suspension travel, and that would change the results shown here": someday, after a suspension model (W124).
- Demo 16 (work zone): slow to open, "a wait bar is absolutely required"; "why didn't we store these trajectories? In a pre-computed data file and simply load the results. I strongly suggest that we do that just for ease of use of the demos ... a if check to see if the data file exists. And if it doesn't, only then would we run the simulations to refill the data file." The menu, closed while demo 16 ran, did not show 16 as finished when reopened: "again, this emphasizes the need for a wait bar for the user for long entries into demos".
- Demo 17 (maneuver envelopes): slow start; "jumps immediately into some concept called point of no return without any diagram labeling what this means ... The results plots are almost impossible to interpret without a splash page that has a clear diagram of the vehicle situation being studied. This is another someday item" (W125).
- Demo 18 (last chance, a placeholder): "why don't we just add this to the README instead of cluttering the demo area with stand-in placeholders ... it would set a bad example, especially for the students ... Let's use the README and the card system to keep track of upcoming tasking that is not yet done."
Affects: the menu list, demos 12 to 18, W121 to W126, README.

## D174 · 2026-12-17 11:41 AM ET · Sean Brennan  (the model-ladder doc, W075, reviewed; not finished)
Sean's review of `Documents/Documentation_VDClass_ModelLadder.md`, in short (key words quoted):
- Section 2 (from 2.1): each model's subsection gets its own stick figure, alone, "to attune the reader to the relationship between the diagram and the words. Right now they are cognitively separated".
- The bullets must be "standalone truths about each of the models and their expected usage, not very technical items that seem to associate only with a very specific example": e.g. 2.2's "parking the corner at 6 meters per second" and "at 5 meters per second, it ends a lane change"; 2.3's last bullet ("on the same 3-degree lane change at 20 meters per second, its yaw rate peaks at about 0.08 seconds") has "no context at all ... it would be very easy to come up with a case in a simulation where none of that is true". Remove such specifics.
- Section 4: input or state "could be very well illustrated using a block diagram form ... inputs pass in from the left ... states come out on the right. Parametric dependence ... a dotted arrow that comes in from the top or bottom": two diagrams, speed as an input in one model and as a parameter in another. 4.2 to 4.6 as comparative diagrams: linear vs brush tire curves; per axle vs per wheel (2 tires vs 4); the two wheel orders numbered side by side; the two conventions of item 5 side by side; item 6, a point mass dot beside a single track, whose long axis gives direction ("directionality in the point mass is completely unknown").
- Section 5: "rung" is undefined, "an informal phrasing ... not a technical term that the students will find in the literature. We might actually think about rewording this"; section 5 "is more of an information flowchart than it is a set of bullets ... set up a flowchart that students can essentially trace through to figure out which of the models they should use."
Affects: W075 (reopened, Claude unattended).

## D175 · 2026-12-17 11:44 AM ET · Sean Brennan  (MATLAB = Simulink routes; steering lag; ← Q196, Q197, Q198)
Q196 C: the two friction-estimation Simulink models stay; Sean says where `sfcn_estimateFrictionForce` lives, and Claude brings it in through a change request. Q197 A: st5dof and dt7dof are compared with drag and rolling resistance off and the brake split matched, so the core equations match to 1E-10; the extras stay MATLAB-only and documented. Q198 A: the first-order steering actuator plugs into the st2dof, st5dof and dt7dof closed-loop solvers as a new option `SteeringSubsystem=`, beside `SteeringController=`, off by default.
Affects: W066, W069, W010.

## D176 · 2026-12-17 11:48 AM ET · Sean Brennan  (this session's last batch; then merge and restart; ← Q201 A)
Sean, 11:45 AM: "Starting at step 5, we're doing much deeper levels of code development and tool building that, in Sean's view, would require new context and therefore a restart of the session." Claude agreed. Q201 A: this session finishes cards #1 to #4 unattended (the menu and demo fixes W128, the model doc W075, the MATLAB-vs-Simulink check W066 part b, its demo W069), then one merge request and a handoff; card #5 (steering lag, W010) onward in a fresh session. W066 part a waits on where `sfcn_estimateFrictionForce` lives.
Affects: W128, W075, W066, W069, W010.

## D177 · 2026-12-17 1:50 PM ET · Sean Brennan  (the close-out batch; ← Q089, Q202, Q203)
Sean, 1:47 PM: "Let's continue our work on cleaning up demos and documentation, closing out Cards #1, #2, #44, #45, #36, #39, #29, #30, #31, #7, #22, #23, then #4 updates aligned with #3, and #14 aligned with tire work, #43 aligned with ABS work". Q089 A: the old steering-controllers demo and its data move to `Archive/` (git mv). Q202 A: `fcn_VD_demoFigure` and its test move to `Archive/` (git mv), after one more check that nothing calls them. Q203 (Sean's own answer): "Claude guides Sean's look through item-by-item, showing commands and MD files, both clickable to view in chat". Branch `claude/2026-12-17-closeout`, stacked on `claude/2026-12-17-records2`.
Affects: W059, W111, W128, W075, W069.

## D178 · 2026-12-17 2:07 PM ET · Sean Brennan  (T001 passes; T002 review of demo 2, MF19 to MF26)
T001 A (1:52 PM): the menu's width and play times look right (MF1, MF2 pass). T002, Sean's words (2:07 PM): "Good use of the wait bar. That helped a lot. On the panel 2 plot where we show the road, suggest putting the vertical patches for the sharp corner and the downhill icy corner in their respective locations, even in this plot, to illustrate up front that there are some special situations. The title refers to these as well as Danger Bend and Icy Downslope. Suggest we verify throughout the demo that the same wording is used throughout. Am unable to see all 5 vehicles, even with max zoom out 0.33. Pair buttons are in wrong panel. They should be in the panel with the figure, in the bottom. Labels on buttons, or better, text beside buttons (that have a checkmark on which one was selected) should show meaning: "point mass vs kinematic bicycle" for example. Was expecting these buttons to be along bottom of the plot, or at one of the sides of the plot. Also noticing that the zoom bar should be in different location, probably "atop" the zoom location in figure, to have user avoid hitting the built-in zoom and hit our buttons instead. Warning signs are too small to read. They need to be at least 2x larger. Also: suggest a "wall" of them on each side of the road, lined up from bottom to top, starting with right-hand side of bottom-most road to left-hand side of top-most road. And signs should appear about 1 second in travel distance before the patches start, not at patch edges (or beyond). For the Panel 8, suggest another text line: "the models that continue beyond the 850m station all ignore the limits imposed by turning on ice; they are clearly wrong." Same panel: remove the "Press the x button..." line. The navigation through the menu is VERY easy."
Claude's list (on card #1): MF19 panel 2's road plot shows the danger-bend and icy-downslope patches; MF20 one wording, "Danger Bend" and "Icy Downslope", everywhere in the demo; MF21 all five vehicles visible at the widest zoom; MF22 pair buttons inside the drive's panel, along its bottom or side, with text beside each ("point mass vs kinematic bicycle") and a checkmark on the chosen one; MF23 the zoom strip above the figure's own zoom corner; MF24 signs at least 2x larger, a wall on each side of the road from the right of the bottom road to the left of the top road, appearing about 1 s of travel before each patch; MF25 panel 8 adds Sean's line; MF26 panel 8 drops the "Press the x button..." line.
Affects: W128 (and W112: the strip's place goes to Templates with the mockup).

## D179 · 2026-12-17 2:12 PM ET · Sean Brennan  (T003 review: demo 6 data stored; demo 17 Someday)
Sean, 2:12 PM: "Demo 6 is still taking a very long time to load. And wondering whether or not we can pre-generate the data file for this. As suggested, in one of the other demos also. A 1-minute wait feels forever. Demos 8 and16 started up well, very clear. 17 was a bit slow but tolerable. And empty plot at the start, though, really does not give a cognitive improvement. We need to work on this later (someday item)."
So: MF7, MF11, MF12, MF13, MF16 pass. MF27 (card #1): demo 6 (`script_demo_VD_tuneLookAhead`) loads its runs from a stored data file made only when missing, as demo 16 does. Demo 17's empty first plot goes onto W125 (Someday, already "demo 17 opens with a splash page"), not a new item.
Affects: W128, W125.

## D180 · 2026-12-17 2:15 PM ET · Sean Brennan  (card #2 model doc: accepted but for 4.5)
Sean (answer on card #2): "Looks good, except would make 4.5 diagram overlay correctly atop the 4-tire stick-figure car, with wheels slightly steered. (top view). This does not at all look like a side view. Sean can provide a better image if that helps here (it probably would). Dotted line from rear axle, bottom red (1.50m), and top one (1.63m)  should both end with an arrow to indicate direction of positive measurement. (backwards is positive, in this case)"
So: `Images/ModelLadder_cgPlace.svg` is redrawn as a top view over the dt7dof stick figure, front wheels slightly steered, both CG distances drawn from the rear axle with an arrowhead showing the positive direction (rearward, per Sean); then card #2 closes.
Sean, 2:23 PM, with a picture: "Here's a side view. Thinking about this more, side view would be better. This is an image from one of the other repos that we have, CarMesh3D, where we built this view ourselves using a mesh that itself was free use." 2:25 PM: "The rest of the Model Ladder doc looks good." So 4.5 stays a side view, drawn on Sean's picture (`Images/ModelLadder_cgPlace.png`, replaces the SVG).
Affects: W075.

## D181 · 2026-12-17 2:27 PM ET · Sean Brennan  (cards #2 and #4 close; ← Q204, Q205, Q206)
Q204 (where 4.5's picture comes from): answered by Sean's 2:23 PM side view (D180). Q206 A: the side-view PNG passes; the unused `Images/ModelLadder_cgPlace.svg` is removed (git rm) in this batch's commit. Q205 A: demo 7's story is right (the matching line takes inputs at each stage; the public solvers' 3 cm drawn dotted with the reason); card #4 closes, card #46 (W129) stays Someday.
Affects: W075, W069, W129.

## D182 · 2026-12-17 2:50 PM ET · Sean Brennan  (README "About" and C2 rewritten by Sean; ← Q207, Q208, Q209)
Q207: Sean edited README "About The Project" directly (saved; checked on disk 2:50 PM) and pasted the same text in the chat. Its purpose question now reads: "what makes it easier for people who need tools to simulate a vehicle at a level that predicts accurate general motion of a vehicle for low and high speeds, for collision avoidance, and to predict behavior under driver steering and brake inputs, and to a small extent here understand algorithm-to-vehicle interactions within an automation framework?"; what it is not: "a library of advanced steering control, fine engine or powertrain control, or fine-scale tire behavior for any motions faster than 5 cycles per second"; new: "climb the model ladder", and "Additional subsystem toolsets - ABS systems, suspension behavior, and steering actuators, for example - are in development." Q208: Sean's new C2 (saved in README line 283): errors of the vehicle relative to the reference path, e = r - y; lateral offset positive left; heading error = path heading at the projected point minus vehicle heading; three projection points named; "In this repo and its homework, all projections and look-ahead distances use the CG". Q209 A: DONE EDITING `Documents/Documentation_VDClass_ManeuverEnvelopes.md`.
Q210 A: Claude's word fixes applied (About: "the animated model ladder (...). This demo illustrates"; C2: "the heading error is the path's heading", one double space). Q211 (Sean's own answer): "VDClass and VDCore should receive the edits" (not 2026Fall): a change request to VDCore with the new C2.
Affects: W014, W034, W049.

## D183 · 2026-12-17 3:10 PM ET · Sean Brennan  (README "Points of no return" bullet)
Sean (answering Q212 while reading README section 7 instead of the design doc): "* **Points of no return:** the last place a vehicle can still avoid an obstacle, by steering or braking. Beyond it a collision cannot be avoided, whatever the driver does. This keep-out zone defines an exclusion area that automatic emergency braking and obstacle-avoidance planners need." Already saved by Sean in README line 225 (checked 3:10 PM). Q212 itself (section 7.6 of the design doc) is asked again. Q212 A (3:17 PM): section 7.6 accepted; card #7 closes. Q213 A: the same bullet had also been pasted into the middle of 7.4 step 2 of the design doc; that line was restored to its committed text.
Affects: W049.

## D184 · 2026-12-17 3:19 PM ET · Sean Brennan  (the code follows the new C2 signs; ← Q214 B)
Found by Claude, 3:19 PM: the new C2 (D182) gives heading error = path heading minus vehicle heading and the lateral error e = r - y (positive when the vehicle is right of the path); the code computes heading error = vehicle minus path (`fcn_VD_controllerDriverPath`, `fcn_VD_controllerDriverPathLookAhead`) and lateral errors positive when the vehicle is left (`fcn_VD_pathTrackingError`, `fcn_VD_pathLateralOffset`, their tests). Q214 B: the code follows the new C2. A code change across the controller family (signs, gains, tests, demos), its own card W130, not this batch. C2 stays as Sean wrote it.
Affects: W034, W130.

## D185 · 2026-12-17 4:07 PM ET · Sean Brennan  (demo 9's parameter window: PW1 inputs, PW8 steps, PW4 drawing; ← Q215, Q216)
Q215 (Sean's own answer): "Can Claude suggest patterns by displaying generic options as panels, say 10 to 20 ideas?" Claude showed PW1 to PW15. Q216 (Sean's own answer): "Let's combine the input format of 1, the major-topic-by-topic guidance of PW8, and the visualization of 4. As an approach to finish quickly: let's mock up inputs of 1, but separated out in terms of major parameter groupings: lengths, masses, tires, etc. These will form the step groupings like shown in PW8. If you want to put up more options around this idea, please do!"
Affects: W127.
Claude's mockup 1 (shown in the chat): steps 1 Vehicle, 2 Masses, 3 Lengths and CG, 4 Inertia, 5 Tires and wheels, 6 Engine, 7 Check and save; on each step a PW1 table on the left (field, value, units; the selected row's _Text meaning below) and a to-scale drawing on the right that redraws as values change, the selected row's dimension colored (arrows in the positive direction, as diagram 4.5), a click on a dimension jumping to its row; Restore file values, Back, Next. Q217 (multi): 1.2 a drawing per step (side view for lengths and CG, top view for track and width, axle loads for masses, a tire cross-section for tires, a torque curve for the engine), 1.3 a Check-and-save last step (every change, worked-out values, warnings such as B005, then Save or Save as), 1.4 steps clickable besides Back and Next. Not chosen: 1.1 the drawing on top.

## D186 · 2026-12-17 4:13 PM ET · Sean Brennan  (cards #14, #43 wait; the rest continues here; ← Q218, Q219)
Q218 A: "aligned with tire work" and "aligned with ABS work" mean cards #14 (W076) and #43 (W114) wait for that work (the tire THINK round W092; the ABS controller); nothing built now. Q219 B: this session goes on with card #1's demo fixes MF19 to MF27, then #22, #29, #44; one merge request at the end. (#45 and #47 are new code for sessions of their own.)
Affects: W076, W114, W128, W002, W015, W126.

## D187 · 2026-12-17 5:00 PM ET · Sean Brennan  (radians everywhere, degrees beside every angle; no closing line; ← Q220, Q221, Q222)
Q220 C: every angle plot is in radians on its own axis, with the same values in degrees on a second axis (right for y, top for x). Q221 B: built in this session (card #44). Q222 A: the "Press the x button (or q) to end the demo..." line comes out of every demo, as from demo 2 (MF26), and Claude's panel check drops its check C3 for it.
Affects: W126, W128.

## D188 · 2026-12-17 9:26 PM ET · Sean Brennan  (card #1 closes; T004, T005)
T004 (demo 2): "A, except a very (very) minor edit: the signs on the danger bend area are warning with the wrong arrow direction, the arrows are pointing the wrong way for the curve (the arrows points up and then to right, and should be up and then to left)". Claude made the arrow follow the bend's own turn direction (read from the road); its hidden check was still running when Sean said (9:26 PM) "Let's move on - this is taking too long." T005 (demo 6) A. So card #1 (W128) closes; the arrow fix goes in with tonight's batch, its check result noted when it lands. Tonight: no merge requests until Sean says the night is nearly done (Sean, 9:06 PM, an instruction for tonight).
Affects: W128.
Later, 9:30 PM: the arrow fix checked hidden: demo 2 PASS (C1 to C7), all three Danger Bend arrows point left.

## D189 · 2026-12-17 9:42 PM ET · Sean Brennan  (the missing S-function; friction-utilization script; Simulink grade; ← Q223, Q224, Q225)
Q223 (Sean's own answer): "It is almost certainly this file, which was renamed: Functions\st5dof_Simulink\sfcn_estimateFrictionForce_Bicycle.m". Claude's check: that S-function has 5 input ports and 1 output port, each 2 wide (one value per axle); the two dt7dof models (WithSteeringControl, WithFullControl) are double-track, so they may need 4 wide (per wheel). Whether it fits is tested when card #2 resumes (a stand-in named `sfcn_estimateFrictionForce` that calls it, then a model update). Q224 A: `script_simulateFrictionUtilization.m` moves to `Archive/` (git mv). Q225 B: the Simulink st5dof and dt7dof models get the grade along the road too, compared against MATLAB (a session of its own).
Affects: W066, W001, W052, W115.

## D190 · 2026-12-17 9:45 PM ET · Sean Brennan  (← Q226, Q227, Q228)
Q226 A: the one-moment drawing goes into VDClass's `fcn_VD_plotDriveOnMap` now (moving to PlotRoad later with the rest), so the map-to-drive demo can play as panels (card #32, W110; a session of its own, about 2 h). Q227 A: send Templates the navigator's limits (REQ_VDClass_W112), with tonight's placements. Q228 A: the stage-sampled input option for the public st5dof/dt7dof solvers is wanted (card #39, W129), in a session of its own.
Affects: W110, W112, W129.

## D191 · 2026-12-17 9:55 PM ET · Sean Brennan  (layout rule accepted; README contents; cards by theme; ← Q229, Q176)
Q229 A (card #25): the layout and naming rule stands, "But a note: the README sections are not being linked correctly to the Table of Contents. There's many subheadings and sections that should be in the TOC, but aren't. The readme needs this quick update."
Q176 (Sean's own answer): "Make the Cards more compact: less content in each. For example, the What and next items in Card #1 are entire pages of details. Sean isn't reading these when trying to sort cards, he's thinking about themes of work and whether one repo's work will slow/speed another's work. Save the details for W-item listings. What should be one line, maybe 2 or 3. Next should definitely be one line. Make the cards more general, less specific, so there's fewer. Group the work items into categories: tire modeling? currently spread across cards #10, #11, #12, #13, #15, #16, #17, #18, (etc) friction modeling? #4 friction utilization, #2 is a card that really is just stating a rule, but is really asking about friction estimation, Mailbox issues? * DebugTools messaging (#5, #6) * PlotRoad's general map drawing (#8) * OSM route tools moved to other repo (#9) subsystems? #3 on steering lag, ABS, etc About menus and demos and upkeep? #1, #14, #19, #20 (not even sure this is supposed to be here), #21, Etc."
Affects: W015, the work queue's card list (all cards).

## D192 · 2026-12-17 10:10 PM ET · Sean Brennan  (theme cards; ← Q230 A)
Q230 A: the 40 cards become 7 theme cards, as Claude listed them: #1 menus, demos and plots; #2 tire modeling; #3 friction and road surfaces; #4 subsystems (steering lag, ABS, actuators); #5 models and solvers (MATLAB = Simulink, signs, wheel order); #6 code layout and organization; #7 other repos (the mailbox). Each card's What is 1 to 3 lines and its Next one line; the 40 detailed cards moved, unchanged, below "Item notes" as "The W-item listings" (headers "#### old #N"). Every W-ID of the 40 is named on one theme card (checked by Claude against the old list).
Affects: the work queue's card list (all cards).

## D193 · 2026-12-17 10:13 PM ET · Sean Brennan  (Claude orders the details; Sean works on whole themes; tires now)
Sean: "Let's stop organizing details. This is not Sean's problem - Sean has to trust Claude to handle this. We need to sort entire groups. Sean needs to work on "Tires" now, not if parking code goes out before merge duplicates. The thinking here is too detail oriented, and it's killing our time that we should be working on actually big ideas." So: the order of work inside a theme card is Claude's call (card #6's included); questions to Sean are about whole themes; next, Sean works on card #2, tires. Q231 and Q232 withdrawn.
Affects: all cards; W092.

## D194 · 2026-12-17 10:15 PM ET · Sean Brennan  (the theme cards sorted, on Claude's sort board)
Sean's order: 1 menus, demos and plots: Now, both; 2 tire modeling: Next, both; 3 friction and road surfaces: Later, both; 4 subsystems: Someday, Claude; 5 models and solvers: Later, Claude; 6 code layout: Later, Claude; 7 other repos (mailbox): Someday, both. Applied to the cards' Status and Next by.
Affects: all theme cards.

## D195 · 2026-12-17 10:20 PM ET · Sean Brennan  (how work is ranked, inside every card)
Sean: "In the big picture, let's organize our work based off of the following concepts. One, is it broken code that others may be using or seeing? If yes, then that is highest priority. Two, is it code that is needed to where it is blocking activity, either in this repo or others? If yes, then that is high priority. Three, is it a logical extension of work that was just done? If yes, then that is ordinary priority. For, is it something that doesn't yet exist and is not yet essential? If yes, then it is low priority." Q235 (what the menu leads with) is set aside by this: the menu's reorganization is a new idea, not yet essential (low).
Affects: all cards.

## D196 · 2026-12-17 10:29 PM ET · Sean Brennan  (card #1's three items; the rest later)
Sean, 10:23 PM: 1.1 the radians in narration "right now"; the parameter entry is "missing details about the kingpin axis and the pneumatic trail. So all we have to do right now is add those details immediately"; the map drive "has to go into our menu right now"; "Everything else is not essential and low priority. And after we finish these 3 things, we may pull everything else off and put it onto a new card so we can quickly move on to the card 2." 10:24 PM: demo 9's panel form "is both low priority and an unattended item ... It should just be tagged as something that can be picked up when Sean is not here." Q236 A: demo 8 as panels runs in its own session, "as long as separate session does not interfere with our interaction" (its own worktree and branch, `demo8-panels`). 10:29 PM: "The kingpin axis of a 2013 Toyota Prius ... is approximately 12.17 degrees according to this reference" (jltechno.com alignment specs, Toyota (EUR) Prius 17 inch; the page could not be fetched by Claude: self-signed certificate). So: SteeringAxisInclination = 12.17 deg = 0.2124 rad (P); the other card #1 items are card #8 (Someday, unattended).
Affects: W126, W078, W110, W127, and card #8.
10:30 PM, Sean (pneumatic trail, with a screenshot of a search summary giving 25 to 35 mm for a 195/65R15 at small slip): "For my research work, we typically find values of about 3 cm, which is dead-on middle of the data range given here." So both trails are 0.030 m (S).

## D197 · 2026-12-17 10:39 PM ET · Sean Brennan  (tires: no truth model yet; physics anchors instead; ← Q233)
Sean: "There is no truth model in this repo since nothing is validated. Let's not get caught in this cycle of which is true as it looks past an obvious issue we face right now: we don't have enough working tire models to cross compare them to each other, and thus we shouldn't be making this decision now. My suggestion: enforce physics onto the tire results. We know, approximately, what their cornering coefficients should be (10 to 15, approximately) and we know their sliding force (mu*normal force) We also know that peak force is usually about 15% higher than sliding, sometimes a bit more. Unknowns that we can approximate? the slip at peak lateral/long force, zero-crossing moment on aligning moment, and load sensitivity (which we know is roughly ratiometric 1:1 for low loads and drops, mostly linearly, to 1:0.8 near tire's rated peak load - which is given on the tire). From all these numbers and approximations, Sean's quite certain that the differences in the tire models will be more in modeling error than parametric error. It's these differences we are trying to find and teach."
Affects: W092 (the THINK round's question is answered this way), the whole tire card (#2).

## D198 · 2026-12-17 10:45 PM ET · Sean Brennan  (the tire physics anchors; ← Q237)
Claude's proposed anchors (the anchors board, 10:40 PM): cornering coefficient front 10.2, rear 14.2 /rad; longitudinal stiffness coefficient front 22.9, rear 22.9 (file has 45.8, to check); sliding mu 0.75; peak/sliding 1.15; slip angle at peak lateral force 0.11 rad; slip ratio at peak longitudinal force 0.12; aligning-moment zero crossing 0.11 rad; pneumatic trail at zero slip 0.030 m; rated load 6033 N (index 91 assumed); C_alpha/Fz at rated load 0.80 of low load. Sean: "Anchors for all tires would include: * Zero slips produce zero forces and moments * Slope of force (y-axis) vs slip (x-axis, in radians or unitless) should be cornering stiffness - this value divided by normal force on tire should be roughly 10 in front, 14 in rear. We expect these numbers to be about 20% less - 8 and 11ish - when tire is fully loaded) * items above look right * aligning moment should be, near origin, total trail (pneumatic and mechanical) times lateral tire force at origin, e.g. the slope of lateral predicts the aligning moment, approximately".
Claude's note on the last anchor: at the tire itself the aligning moment is lateral force x pneumatic trail; about the steering (kingpin) axis it is lateral force x (pneumatic + mechanical trail). Both are checked: the tire models against the pneumatic trail, the steering moment against the total.
Affects: W092, the tire card (#2): the anchor function and every tire model's fit.

## D199 · 2026-12-17 10:49 PM ET · Sean Brennan  (the tire models held to the anchors)
Sean, 10:47 PM: "Let's next discuss which tire models are held against the anchor functions, and how. The models we want include: Linear tire model; Linear tire model saturated; Dugoff; Magic (simple form); Magic (hard - not sure if we have this); LuGre Brush type". On Claude's list of others (Q239): "Brush (Svendenius) is nearly identical to LuGre. Sean's pretty sure the teams worked together".
Claude's notes: Magic "hard" exists (the 1989 and MF 5.2 load-dependent coefficient sets); LuGre is not built. Svendenius's brush model and LuGre both come from Lund (LuGre = Lund-Grenoble), so Sean's link is likely; the distributed LuGre model in steady state is a brush model with a speed-dependent friction (Stribeck), which gives the peak above sliding. So the repo's brush tire is the steady-state stand-in for "LuGre brush type" now; LuGre proper adds the Stribeck peak and the bristle dynamics later.
Sean, 10:49 PM: "That's what I remember - I have NOT checked the equations." So the brush = LuGre-steady-state link is to be checked against the papers' equations before it is relied on. Q240 (multi): TMeasy (Rill), Fiala and a relaxation-length layer also go into the comparison; Sean, 10:49 PM: "For the 3 just clicked, let's put them in low-priority, unattended builds." So they are W131 (low, unattended), not part of tonight's `tire-anchors` session (told so).

## D200 · 2026-12-17 10:51 PM ET · Sean Brennan  (TMeasy, Fiala dropped; relaxation length is a subsystem)
Sean, 10:50 PM: "Why? They aren't taught in the standard material (yet, maybe Fiala is, but not the others)". 10:51 PM: "Relaxation-length modeling across tires is usually treated, weirdly, as a "subsystem" input, e.g. something the ideal tire force has to pass through, like an actuator, before it gets to the ground. The nice thing about this viewpoint is that it's a simple on/off switch on whether or not to include it, and all models automatically get it, if the answer is "yes"".
So (Claude's reading, Sean may reverse it): TMeasy and Fiala are dropped (not taught; the brush tire covers Fiala's idea); the relaxation length moves to the subsystems card (#4), as a switch the tire force passes through before the ground, like the steering actuator, so every tire model gets it at once. W131 becomes that subsystem item.
Sean, 10:54 PM, on Fiala: "For historical context, the course used to teach the Fiala model. But history has seen the LuGre model become more predominant. Because it's more accurate, it's easy to test using entire components, it's predictable from tire chemistry, etc. But the real reason for dropping it is that essentially both tire models give nearly identical results. There's really no reason to compare, at least, not for the types of driving we are studying here." Fiala stays dropped.
Affects: W131, cards #2 and #4.

## D201 · 2026-12-17 11:01 PM ET · Sean Brennan  (which anchors each tire model is fitted to or checked against; the anchors grid)
Anchors 1-11: 1 zero slip, zero force and moment; 2 slope = cornering stiffness (10 front, 14 rear x Fz); 3 slope falls to 0.8 at rated load; 4 longitudinal stiffness (22.9 x Fz); 5 sliding force mu Fz; 6 peak 1.15 x sliding; 7 slip angle at peak 0.11 rad; 8 slip ratio at peak 0.12; 9 Mz near 0 = -Fy x pneumatic trail; 10 Mz zero crossing at 0.11 rad; 11 steering moment = Fy x (pneumatic + mechanical trail). Sean's grid (* changed from Claude's start):
- Linear: 1 check, 2 fit, 3 fit, 4 fit, 5 na, 6 na, 7 na, 8 na, 9 fit, 10 na, 11 check
- Saturated linear: 1 check, 2 fit, 3 fit, 4 fit, 5 na*, 6 fit*, 7 fit*, 8 fit*, 9 fit, 10 fit*, 11 check
- Dugoff: 1 check, 2 check*, 3 fit, 4 fit, 5 fit, 6 fit*, 7 check*, 8 check*, 9 fit, 10 fit*, 11 check
- MF simple: 1 check, 2 fit, 3 fit, 4 fit, 5 fit, 6 fit, 7 fit, 8 fit, 9 fit, 10 fit, 11 check
- MF hard: 1 check, 2 check, 3 check, 4 check, 5 check, 6 fit*, 7 check, 8 check, 9 check, 10 check, 11 check
- Brush (LuGre): 1 check, 2 check*, 3 check, 4 check*, 5 fit, 6 check*, 7 check, 8 check, 9 check, 10 check, 11 check
Claude's notes (11:01 PM), where the grid asks more than a model's form gives: (a) saturated linear has two numbers per direction, slope and saturation level; with 2 fit and 6 fit, the slip where it saturates is 1.15 mu Fz / C_alpha (about 0.085 rad front), so 7 and 8 cannot also be fitted: they become results, reported against the anchor. (b) Its Mz (trail x force) and Dugoff's (no Mz of its own) cannot cross zero (10) unless the trail itself falls with slip, reaching zero at 0.11 rad: that falling trail is the fit, added as an option to both. (c) Dugoff reaches 1.15 x sliding (6) only with its friction falling with sliding speed (the original paper's reduction factor); that is the fit. Default unless Sean says otherwise.
Affects: the `tire-anchors` session's test plan.
Sean, 11:02 PM: "There's a few places where I wish I had a question mark instead of a fit or check. Some of the details can be tricky, and there's multiple ways that we can come at the parameters. So the distinction between whether or not something is fit or checked becomes gray very quickly." Claude offered a "?" state (try both, report the gap); Sean, 11:07 PM: "Done with the estimations." So the D201 grid stands as sent.

## D202 · 2026-12-17 11:09 PM ET · Sean Brennan  (tire model priorities, 0 to 10)
Sean's ratings: linear 10; saturated linear 10; Dugoff 10; relaxation length (subsystem) 10; Magic Formula simple 7; brush (LuGre stand-in) 7; LuGre proper 5; Magic Formula hard 3.
So the order: the 10s first (linear, saturated linear, Dugoff fitted and checked against the anchors; then the relaxation length as a standalone first-order lag every tire force can pass through), then the 7s (Magic simple, brush); LuGre proper (5) next after those; Magic hard (3) goes to Someday, unattended. The relaxation length (W131) moves from Someday on the subsystems card to the tire card, at the top.
Affects: the `tire-anchors` session's order; W131; cards #2 and #4.

## D203 · 2026-12-17 11:19 PM ET · Sean Brennan  (the tire card's scope; Claude's confidence ratings refined)
Claude's self-rated confidence to code and test each model unattended (11:13 PM): linear 9, saturated linear 8, Dugoff 7, Magic simple 7, brush 6, Magic hard 6, relaxation length 6, LuGre proper 4; the anchors gate steady-state curves, not dynamics.
Sean, 11:19 PM, in short (his words quoted): "a saturated linear tire model does not have an aligning moment that crosses back into zero. So that invention is technically not saturated linear. And the aligning moment form itself is much more trivial than Claude is making it. So that might push the confidence up to a 9." On the hard Magic Formula: "the parameters that are given have almost universally been wrong ... it required a tremendous amount of time and honestly fiddling ... there was absolutely no justification from measurements ... for this reason, in my career, I've steered away from the hard magic formula. For roughly 10 years now." On LuGre: "the Lugre model is in 2 forms. One of them is in (1D) directional prediction, which is purely lateral or purely longitudinal, and then the other is as Claude describes with distributed bristle states numerical integration, etc. I do not recommend that we use that form. A trick in using the 1D Lugre is that once it's calculated, the blending function between lateral and longitudinal forces ... looks a lot like the Dugoff form ... there's at least 2 and maybe 3 or 4 different forms of Lugre". "I would recommend that we would put a dividing line somewhere between the brush model with the Lougre stand-in and the hard magic formula ... as far as this card goes and getting this library ready, let's stop there. I would also suggest that we pull the relaxation length term into the subsystem analysis and in essence leave the magic formula hard form and the full 2D Lougre form as someday items."
So: the tire card's scope is linear, saturated linear (aligning moment = trail x force, no zero crossing: anchor 10 is n/a for it), Dugoff, Magic simple, brush (LuGre stand-in). Someday: Magic hard, the distributed 2D LuGre (and the other LuGre forms, 1D with a Dugoff-like heuristic blend among them). The relaxation length returns to the subsystems card (#4), with the steering lag. Claude's rating for saturated linear becomes 9.
Affects: the `tire-anchors` session; W131; cards #2 and #4.

## D204 · 2026-12-17 11:23 PM ET · Sean Brennan  (what "up to the line" includes; ← Q242)
Sean asked whether Claude's plan builds the models up to his line; Claude: partly (the tire session fits and checks, but the library pieces were not in its brief). Q242 (multi): the line includes one interface (W032), one folder `Functions/TireModels/` (W084) and the tire demo on the menu (W076); the vehicle models switching to the interface is NOT on this card (it stays with code layout, card #6).
Affects: card #2 (W032, W084, W076), card #6.

## D205 · 2026-12-17 11:23 PM ET · Sean Brennan  (where tire parameters live; ← Q024 A; Q023 closed by D198)
Q024 A: the tire parameters live in the vehicle file, `vehicleParameters.TireFront` and `vehicleParameters.TireRear`, each with the family's fields, defaults from today's cornering coefficients and the anchors (D198). Q023 (stiffness vs load) is closed by D198's load rule (C_alpha/Fz 1:1 at low load, falling about linearly to 0.8 at rated load).
Affects: W032 (the interface), the Prius parameter file, `fcn_VD_getStudentVehicle`.
Q243 A (11:24 PM): `fcn_VD_tireRelaxation.m` and its test, built by the tire session before D203 (branch `claude/2026-12-17-tire-anchors-9fd68f`, 1f8a3ad, PASS), stay as they are, unused, as the start of the subsystems work (W131).

## D206 · 2026-12-17 11:28 PM ET · Sean Brennan  (T006: demo 8 as panels)
Sean ran demo 8 from the `demo8-panels` worktree (11:27 PM): "A, the maps are missing". His screenshot of panel 2 shows the route on plain East/North axes with the OpenStreetMap credit but no map picture behind it, though the session's hidden checks passed. Sent back to the `demo8-panels` session to find and fix, with a check that fails when a map panel has no image.
Sean, 11:28 PM (screenshot of panel 7): "Once it starts, everything looks good"; 11:29 PM: "It's only panels 1, 2, and 3 that are missing a map. That's also the only error that I've seen. Otherwise, overall. It looks really good." So T006 passes but for panels 1 to 3's map; card #1 closes when that fix lands.
Affects: W110.

## D207 · 2026-12-17 11:35 PM ET · Sean Brennan  (the friction estimator for the dt7dof models; ← Q245, Q246)
Q245 (Sean's own answer): "I'd start with per-axle estimation, e.g. take the 4-wheel inputs/outputs and convert these to 2-wheel form. Namely: add the aligning moments on per-axle basis to get data similar to the 2-wide version, and try that. Physics predicts it should work, but will have a bit more error than the 4-wide version would have on a per-tire estimation form. The hard part: there's actually several estimators that this model has used before, and I'm just guessing at this point that this is the one that essentially inverts the aligning moment to infer the friction value. The idea is that: large friction means large aligning moments. There's an older estimator that is based on longitudinal slip estimation, like with ABS today. That method will NOT work by adding front axle and rear axle states together. Based on the use of this same estimator within a single-track form, my inference is that it's indeed the one that uses aligning moment."
Claude checked the file: `sfcn_estimateFrictionForce_Bicycle` cites "Rapid Road Friction Estimation using Independent Left/Right Steering Torque Measurements" and takes the aligning moment as input 1, so it is the aligning-moment estimator (Sean's inference holds); its math is element by element (comments number tires 1 to 4), only its ports are fixed at 2 wide. Q246 A: per wheel first: a copy named `sfcn_estimateFrictionForce` whose ports take the model's width; Sean's per-axle sum is the fallback if the model's wiring does not fit.
Affects: W066 (part a), W001 (the two dt7dof models' placeholder tests).
Result (Claude, 11:37 PM, `scratch\claudeRun_W066a_probe.m`, the stand-in `scratch\W066a\sfcn_estimateFrictionForce.m`: the Bicycle estimator with port widths from the model and its output sized to match): `mdl_VD_dt7dofModelWithSteeringControl` RUNS (3 s, the path-following test's variables). Friction estimate at 3 s: front tires 0.919 and 0.918 against the true 0.9 (about 2% high); rear tires about 0, as expected: unsteered, rear slip angle about 2e-5 rad, so their aligning moment carries no friction information. `mdl_VD_dt7dofModelWithFullControl` gets past the estimator but stops on its own test variables (a speed controller's gains, then a parameter of its trajectory query): test wiring, not the estimator. Left (Claude, unattended): the per-wheel S-function into the repo beside the Bicycle one, the two placeholder tests made real (estimate vs true friction on steered tires), the full-control model's missing variables found.
Done (Claude, 2026-12-17 11:58 PM): `Functions/dt7dof_Simulink/sfcn_estimateFrictionForce.m` (the per-wheel form); both tests real and PASS: front-tire estimate 0.900 against the true 0.900 (median, last second of 4 s), full-control speed 24.95 to 25.00 m/s (its missing variable was `desired_U`; speed-controller gains chosen by Claude). Caution: the estimate is exact because the estimator inverts the same brush tire the simulated car uses, so the test shows the chain is wired and consistent, not real-world accuracy.
Affects: the tire card (#2), the `tire-anchors` session's model list.

## D208 · 2026-12-18 00:53 ET · Sean Brennan  ← Q247 (A)
Q247 (card #3, the friction grid in fcn_VD_roadSurface): "A Station-transverse". Sean, 12:49 AM, why: "if we are driving through a winding mountainous road, keeping all of the XY values available as a matrix for the entire mountainside has a huge computational cost and memory overhead ... a small array that curves and bends alongside the road center line with coordinates aligned with the center line, the amount of data necessary to represent the road is rather sparse." Claude found that the design note already said friction follows the road in st (D069); only the height grid is XY. Claude had first planned an XY grid on its own assumption; Sean paused it (12:46 AM).
Built (Claude, 12:53 AM): friction type `stGrid` (Stations 1 x S, Transverse 1 x T, Mu T x S; Method linear or nearest; off the grid the nearest edge value with one warning, none in fast mode). Tests 20009 to 20012 PASS; a 5 km x 20 m road at 1 m x 0.5 m is 1.6 MB.
Note: Q244 was given twice tonight (the 15-minute friction check, then this question); this one is Q247. IDs are not reused.
Affects: W030.

## D209 · 2026-12-18 01:01 ET · Sean Brennan  ← Q248 (B, superseded), Q251 (A)
Sean, 1:00 AM, with a search summary (economy/touring sedans 8.0 to 9.7 per rad; rear above front for understeer, 1.5 to 4 deg/g): "Based on this query result, I am leaning toward B" (Q248 B: lower the front cornering coefficient). Claude checked and found its own Q248 options wrong: a tire curve lies below its starting slope, so it reaches peak force only past peak/stiffness (0.8625 Fz / 8 = 0.108 rad at a coefficient of 8); a peak at 0.11 rad is then impossible, and moving the peak slip down (Q248 A) fails the same way. Q251 A: front coefficient 8 per rad, rear 11 (about 1.9 deg/g understeer); slip angle at peak 0.16 rad (about 1.5 to 2 times the straight-line crossing). Replaces D198 anchors 2 and 7. The search summary is an AI overview; its sources were not checked.
Q249 (load index 89 vs 91) and Q250 (C2 signs overnight) were closed by Sean's message before an answer: Claude goes on the recommended defaults, both reversible: rated load from the sidewall, index 89 (5690 N); W130 on its own branch, nothing merged before Sean reviews.
Affects: W092 (tire anchors), W130, the tire demo.

## D210 · 2026-12-18 01:20 ET · Sean Brennan  ← Q252 (A)
Q252 A "Whole vehicle": the Prius file keeps cornering coefficients 8 / 11 (D209) for every model, not the tire library only. Claude reruns the studies, updates every quoted number (README table B, the work-zone study, the steering tuning, tests), and lists each old and new value for Sean.
Affects: W092, README B, W061 (work zone), the controller tuning tests, the tire demo.
Done (Claude, 2026-12-18 09:39 AM): every test that moved passes again (retests `scratch\D210_retest.txt`, `D210_retest2.txt`). Old -> new: Ca per wheel 41,680 / 38,090 -> 32,690 / 29,510 N/rad; Cx per wheel 93,700 / 122,800 -> 73,400 / 95,200; steering tuning worst error 0.244 -> 0.328 m (best gain still Kp 1; the worst scenario is no longer the corner); work zone 20.6 m taper on gravel: tuned 1.31 -> 1.30 m, gentle 0.79 -> 0.91 m, gentle with softer tires 1.12 -> 1.34 m; MUTCD taper gentle 0.10 -> 0.12 m; the shortest taper where every case stays in its lane 25 -> 30 m; st2dof maneuver reach 0.47 of the kinematic one. Not rerun: the work-zone doc numbers toward the cones and on the patch (marked in the doc), and its last-panel picture (still shades below 25 m).
Also: the rear-axle friction estimate on a 100 m circle is 0.900 vs the true 0.9 (card #3 closes). And `script_test_fcn_VD_plotTargetAxes` had been broken on main by W126 (degree axes counted as axes); fixed here.

W115 Simulink side (Claude, 2026-12-18 10:04 ET; D189 Q225 B): `mdl_VD_st5dofModel` and `mdl_VD_dt7dofModel` read the grade at the CG's station: global Goto blocks on East and North, and in "road properties" a MATLAB Function block "grade along road" in place of the constant road_properties.grade. Optional road_properties.GradeReferencePath and GradeProfile; without them, the old constant (every old caller unchanged; MATLAB vs Simulink still 1e-13 on the open-loop comparisons). Test 20003 in both Simulink test scripts: level 50 m then -0.06 rad; on the slope the same speed-up as downhill everywhere (0.5795 vs 0.5796 m/s^2, st5dof), 1.5 to 3 percent below g sin(0.06) (likely the wheels' spin inertia; not checked). Not done: a direct MATLAB-vs-Simulink run on the same grade profile (the two take different vehicle structures). Both models exported back to their earlier releases (st5dof R2019b, dt7dof R2020b); Simulink warned that the new block's 1-D output setting does not exist before R2021b; its output is one number, so no effect expected (not checked on an older MATLAB).

W127 built (Claude, 2026-12-18 22:50 ET; D185 layout): `fcn_VD_vehicleParameterWindow` (steps 1 Vehicle to 7 Check and save; a table per step, the field's meaning below, a to-scale drawing whose dimensions select their rows when clicked, Restore file values; the check step lists every change, the worked-out values and warnings: for the Prius, B005 (CG gives 60.4% front, axle masses 55.5%) and the engine (torque x speed gives 104 hp against 134 hp, probably the hybrid system power)). The field list moved, unchanged, into `fcn_VD_vehicleParameterTemplate` (one list for the menu and the window). Demo 9 opens the window; the old menu stays callable. Tests pass hidden; the window's layout and feel wait on Sean (T007).

## D211 · 2026-12-18 23:45 ET · Sean Brennan  ← Q253 (A)
Q253 A "Go ahead": W130, the code follows README C2 (D184, Q214 B), on its own branch, unmerged until Sean reviews it. What Claude found and did (23:28 to 23:45): C2 has two lateral quantities, the error e = r - y (+ when the vehicle is RIGHT of the path) and the lateral offset (+ when LEFT); heading error = path minus vehicle. `fcn_VD_pathLateralOffset` and the controllers' steering laws already use the offset, so they stay. Changed: `fcn_VD_pathTrackingError` returns r - y (MaxLeft and MaxRight still magnitudes); `fcn_VD_controllerDriverPath` stateFeedback and `fcn_VD_controllerDriverPathLookAhead` heading error = path minus vehicle, the stateFeedback law flipping its heading term with it. Proof that no car drives differently: closed-loop stateFeedback lane changes (st2dof, dt7dof) and two controller calls are bit for bit the same as before the change (`scratch\claudeRun_W130_baseline.m`). Plots that show an error now say "r - y (+ = right)" (assessment demo, closed-loop workflow demo, the evaluation's plot); the work-zone and track-one-setting demos show the CG's lateral offset (+ = left, toward the cones), so their pictures and quoted numbers do not change. No document stated a sign for the error or heading error.
Affects: W130, card #5.

## D212 · 2026-12-19 00:45 ET · Sean Brennan  ← Q255 (B)
Q255 B "CG 1.63 m (60.4%)": B005 is settled for the CG. `DistancesCGFromRearAxle` = 1.63 m stays; the axle masses in `Data/vehicleParameters_2013ToyotaPriusFour.mat` are set to match (about 834 / 546 kg of 1380 kg). Source Sean gave (00:45, a screenshot of a web search summary, secondary): Consumer Reports' road test of the third-generation Prius, 60% front / 40% rear; a Japanese ZVW30 inspection sheet, 830 / 530 kg of 1360 kg (61.0% / 39.0%); wheelbase 2.700 m. Checked by Claude: 1.63 m / 2.70 m = 60.4%, between the two quoted splits. The primary sources were not opened (flag E).
Affects: B005 (Claude re-saves the file, updates B004's old help text in it, adds a test that the axle masses and CG agree), demo 9's window warning, README "Vehicle and road parameters" A.

## D213 · 2026-12-19 00:45 ET · Sean Brennan  ← Q256 (B)
Q256 B "Keep holding": W060 (the Templates naming request, D085) stays held on Sean's word, even though the mailbox is in use.
Affects: W060.

## D214 · 2026-12-19 00:45 ET · Sean Brennan  ← Q257 (A)
Q257 A "Accept all three": goals G1, G2 and G6 lose "(draft)", wording unchanged. G5's and G6's done-when lines are still to be set.
Affects: work_queue.md Goals.

## D215 · 2026-12-19 00:49 ET · Sean Brennan  ← Q258 (A)
Q258 A "All closed": DONE EDITING for `Documentation_VDClass_DemoBrakeAndSwerve.md`, `_DemoLowFrictionPatch.md`, `_DemoFlow.md`, `_TireModels.md`, `_RoadSurface.md`, `_ThinkReversedFlow.md`, `_ManeuverEnvelopes.md`. Claude may update them as their cards come up.
Also (Q260 B, 00:49): Sean will word G5's and G6's done-when himself; Claude's drafts are not used.
Affects: those seven documents; work_queue.md Goals G5, G6.

## D216 · 2026-12-19 00:50 ET · Sean Brennan  ← Q261 (B; replaces Q259)
Q261 B "Approve for comparison": Sean adds `C:\Users\snb10\Desktop\Claude\Project_VDCore\scratch\VDClass_baseline\` (read only) to CLAUDE.local.md "Approved folders". Claude then compares VDCore's 2026-12-03 pass/fail table (`W043_results.tsv`, `W038_inventory.tsv`) with today's test results, to catch any test that passed then and fails now (W133). Claude reads the folder only once the line is there.
Affects: W133 (new), W001, CLAUDE.local.md; replaces D002's purpose (copying the inventory for W001).

## D217 · 2026-12-19 01:25 ET · Sean Brennan  ← Q262 (B)
Q262 B "Claude decides each": in tonight's unattended batch Claude settles `Documentation_VDClass_TireAnchors.md` section 6's open items 6.2 (brush rear Cx/Fz 45.8 vs the 22.9 anchor), 6.4 (kink in the load-sensitivity curve at the static load), 6.5 (no anchor for the aligning moment's peak) and 6.7 (Cx/Fz = 22.9 likely a race tire's value), each with a source and its reason written in the document. Because the tire curves may change, card #2 runs before card #1's work-zone rerun.
Affects: card #2 (W092), card #1 (W132) order, the vehicle file's tire parameters if an anchor moves.

## D218 · 2026-12-19 01:25 ET · Sean Brennan  ← Q263 (A)
Q263 A "Yes, tonight": B005 fixed in the batch: re-save `Data/vehicleParameters_2013ToyotaPriusFour.mat` with axle masses matching CG 1.63 m (about 834 / 546 kg of 1380 kg, D212), fix B004's old help text in the same file, add a test that the axle masses and CG agree; check that every other field is unchanged.
Affects: B005, B004, demo 9's window warning.

## D219 · 2026-12-19 01:25 ET · Sean Brennan  ← Q264 (C, with a test helper)
Sean: "C, but let's create a helper function that tests for wrong-wheel bugs. Helper function can input one-tire steering and braking commands, keeping all other tire steering and braking values to zero. And helper function can ingest the net lateral, longitudinal, and moment forces on the body. Using this inject/measure approach, tire labeling is easy." His sign table, in order (F_lateral, F_longitudinal, Moment), B = braked, S = steered a small positive amount: FL B (0,-,+), S (+,0,+); RL B (0,-,+), S (+,0,-); RR B (0,-,-), S (+,0,-); FR B (0,-,-), S (+,0,+). "all forces produce moments, so no zero option on this".
Meaning: card #4 tonight is W129, W133 and W018 with its code change; the wheel-order test helper is built first, run on today's code to record its signatures, and must pass after the reorder. Claude checked the table by hand in ISO body axes (x forward, y left, Mz = x Fy - y Fx): all eight rows hold, and the four wheels have four different (B, S) signatures.
Affects: W018, W129, W133, card #4.

## D220 · 2026-12-19 02:00 ET · Sean Brennan  ← Q265 (A)
Q265 A "Per-wheel steer option": `fcn_VD_dt7dofDerivatives` gets an optional 4-value steering input (default unchanged: both front wheels by one angle, runs bit for bit the same). The wheel-order helper uses it; rear steering or Ackermann may later. Simulink takes one front angle only, so its check is the braking half plus "the braked wheel's own spin state slows".
Affects: W018.

## D221 · 2026-12-19 02:00 ET · Sean Brennan  ← Q266 (A)
Q266 A "Claude keeps it awake": Claude turns on the desktop app's keep-awake for the batch and off at its end; every MATLAB run's log gets a start line.
Affects: tonight's batch.

## D222 · 2026-12-19 02:00 ET · Sean Brennan  ← Q267 (A)
Q267 A "One branch, card commits": branch `claude/2026-12-19-batch` from `origin/main`, records first, then one commit (or more) per card, pushed. Cards end "ready for Sean's look" with one review file of pictures and numbers; they close on Sean's word. One merge request with its copy/paste box, naming its demo changes on their own line (L030).
Affects: cards #1, #2, #4, B005.

## D223 · 2026-12-19 12:48 ET · Sean Brennan  ← Q268 (B)
Q268 B "Full reorder": every dt7dof array, MATLAB and Simulink (all 10 models' wiring), goes to the README C5 order FL RL RR FR; one order everywhere. A day or more, in stages. Every caller changes (553 references in 106 files, measured 2026-12-19). Claude had recommended A (C5 at the public entry points only); Sean chose B after Claude's 12:24 PM explanation of "public". The wrong-wheel test (D219) must find FL RL RR FR in slots 1 to 4, inside and at the entry points, after every stage. Sean then asked for a session restart before the work starts (12:49 PM), so the reorder begins in a fresh session from branch `claude/2026-12-19-W018-reorder`.
Affects: W018, card #4, `Documentation_VDClass_WheelOrderC5.md`.

## D224 · 2026-12-19 15:09 ET · Sean Brennan  ← Q269 (A)
Q269 A "Approve as listed": W018's six stages, each ending with the hidden dt7dof tests, the wrong-wheel test and a commit on `claude/2026-12-19-W018-reorder`: (1) the wrong-wheel test probes `fcn_VD_dt7dofRK4` and `fcn_VD_dt7dofSimulink`, expected order in one place; (2) the vehicle structure's per-wheel fields (`perWheel` [1;1;2;2] to [1;2;2;1]) and the Prius file; (3) the MATLAB core, with a temporary [1 3 4 2] permutation in `fcn_VD_dt7dofSimulink` so every MATLAB = Simulink comparison stays asserted; (4) MATLAB callers; (5) Simulink: a survey list of wheel-ordered blocks first, then the 5 part models, then the 5 whole models, `mdl_VD_dt7dofModel` last with the permutation removed; (6) README and docs, release note (index [1 3 4 2]), note to VDCore.
Affects: W018, card #4, `Documentation_VDClass_WheelOrderC5.md` section 5.

## D225 · 2026-12-19 15:09 ET · Sean Brennan  ← Q270 (B)
Q270 B "Sean, in the GUI": Sean rewires the 10 dt7dof Simulink models himself in Simulink. Claude posts, per model, the list of wheel-ordered blocks and their new indices, and runs the model's own test and the wrong-wheel test after each one. Claude does not edit `.slx` files by script for W018.
Affects: W018 stage 5.

## D226 · 2026-12-19 15:19 ET · Sean Brennan  ← Q271 (A)
Q271 A "Merge into stage 3": D224's stage 2 (the vehicle structure's per-wheel order, `perWheel` in `fcn_VD_brushModelParameters`) lands in one commit with stage 3 (the MATLAB core), because changing it alone would give the front-right wheel the rear tire's values while the core still reads FL FR RL RR (MATLAB = Simulink and the one-wheel tests would not catch it). The temporary swap in `fcn_VD_dt7dofSimulink` then also swaps the vehicle's per-wheel fields. Found by Claude 3:17 PM: the Prius file keeps axle values only, so no re-save is needed.
Affects: W018 stages 2 and 3.

## D227 · 2026-12-19 23:42 ET · Sean Brennan  ← Q272 (A)
Q272 A "Later, as part of W135": the dt7dof Simulink part models keep their built-in input blocks ("State Input", "Steering Input") through W018; W135 later rebuilds them to take external input signals, like st2dof and in the form of the MATLAB functions, together with turning hard-coded parameters into variables set at each sim call. Sean, 11:41 PM: "these models do not seem to be built very well in terms of usability and do not match the functional form of their equivalent MATLAB versions even now"; "it would also allow us to inject our own signals and test routing automatically via input/output signal pairing"; leaning later "because the process is already mid-way".
Affects: W018 stage 5, W135.

## D228 · 2026-12-19 23:42 ET · Sean Brennan  ← Q273 (B)
Q273 B "Kept check each": part models 3 to 5 (WheelSlips, TireForcesBrush, AligningMomentsBrush) each get a kept check in their test fitted to their current inputs, as models 1 and 2 did, knowing W135 may replace them. The before-and-after checker (scratch) is run as well.
Affects: W018 stage 5.

## D229 · 2026-12-20 00:01 ET · Sean Brennan  ← Q274 (A)
Q274 A "Survey first, then decide": the manual rewire of models 4 to 10 pauses. Claude surveys every copy of the dt7dof Simulink subsystems across the 10 models (read-only fingerprints) and tests, in scratch only, whether From/Goto "Vehicle" works through a Subsystem Reference; Sean then picks the single-source method. Sean, 2026-12-19 11:57 PM: "Sean would rather make sure the library is correct one time rather than copy a change 10 times"; with the answer: "Let's assume models 1 to 3 are also rewired. This may revert the changes Sean already did in 1 through 3 - and this is fine. Sean would much rather this be done right, and cleanly (e.g. one fact in one place), than make a mess of the models by doing each one-at-a-time. The survey will confirm if this approach is likely to be fruitful."
Affects: W018 stage 5 (D224's stage 5 plan), W135.

## D230 · 2026-12-20 00:01 ET · Sean Brennan  ← Q275 (A)
Q275 A "Claude, by script": if the subsystems become single-source files, Claude swaps each copy for the shared file by a MATLAB script and saves the models; the exact checker and the MATLAB vs Simulink tests verify each. This changes D225 for that step (D225: Sean rewires in the GUI).
Affects: W018 stage 5, D225.

## D231 · 2026-12-20 00:08 ET · Sean Brennan  ← Q276 (A)
Q276 A "Subsystem References": the dt7dof Simulink subsystems that the models copy (normal forces, slip angles, wheel slips, brush tire forces, aligning moments, body dynamics) become one Subsystem Reference file each in `Functions/dt7dof_Simulink/`; Claude builds them and swaps the copies by script (D230), each model checked bit for bit. Evidence (Claude's survey, `Project_VDClass\scratch\W018_subsystem_survey.md`): the copies share their math apart from a short list of differences; a From "Vehicle" inside a Subsystem Reference reads the parent's global Goto (scratch test).
Affects: W018 stage 5, W135.

## D232 · 2026-12-20 00:08 ET · Sean Brennan  ← Q277 (B)
Q277 B "Decide each one": where copies disagree (SV1 the 1-step Delay before load transfer, SV2 the Abs in the brush tire slip, SV3 the contact patch source), Claude asks each as its own question with its evidence before building. SV4 (two friction estimators) stays out of this step.
Affects: W018 stage 5.

## D233 · 2026-12-20 00:53 ET · Sean Brennan  ← Q278 (A)
Q278 A "Keep the Delay" (SV1): the shared normal-force Subsystem Reference keeps the whole models' 1-step Delay on the acceleration before load transfer, as `fcn_VD_dt7dofDerivatives` does ("Load transfer uses the acceleration of the previous time step"). Part models 1, 4, 5 then compute Fz one step later; their baselines are re-recorded for this reason.
Affects: W018 stage 5.

## D234 · 2026-12-20 00:53 ET · Sean Brennan  ← Q279 (A)
Q279 A "Keep the Abs" (SV2): the shared brush tire-force file keeps the whole models' Abs in "tire slip", as `fcn_VD_dt7dofTireForcesBrush` divides by abs(3*friction_coefficient.*normal_force). Part model 4 gains it (same results while every Fz > 0).
Affects: W018 stage 5.

## D235 · 2026-12-20 00:53 ET · Sean Brennan  ← Q280 (A)
Q280 A "vehicle field" (SV3): the shared aligning-moment file takes half the patch length from `vehicle.contact_patch_length/2` per wheel, as `fcn_VD_dt7dofAligningMomentsBrush` does; the two tests that set `vdParam.contactPatchLength` set `vehicle.contact_patch_length` instead (same 0.15). Sean, with the answer: "for future questions, especially as we build out changes in the Simulink diagram: let's chose whichever answers match to the MATLAB function behaviors. Our goal is to "test" the Simulink models by side-by-side comparison with the RungeKutta codes, so at every Simulink choice, let's choose the situation that maintains this match." (recorded as L032)
Affects: W018 stage 5; every later Simulink choice (L032).

## D236 · 2026-12-20 01:44 ET · Sean Brennan  ← Q281 (B)
Q281 B "Chase it now": before stage 6, Claude finds which block makes `mdl_VD_dt7dofModelWithSteeringControl`'s friction estimate differ (up to 3.2e-5 in 15 of 801 steps, t = 0.24 to 0.45 s) between the old wiring and the shared Subsystem References, by logging the friction estimator's internal signals in both.
Affects: W018 stage 5.

## D237 · 2026-12-20 02:29 ET · Sean Brennan
"R2025b is fine": the dt7dof Simulink models saved in R2025b format by W018 (before: R2019b to R2023b formats) stay so; no export to an older release for students.
Affects: W018 (merged as d0de5fa, #25).

## D238 · 2026-12-20 02:34 ET · Sean Brennan
PlotRoad's saved Reber-to-Creamery drive (W134, top speed 91.4 mph, the friction-limited plan) needs no posted-limit version. Sean: "No, the route is so very obviously silly (and a joke) that no human driver would take it seriously. This is not at all a concern, and open question on this should be closed. (Ironically, the traffic on this road is usually so high that even the speed limit of 15mph is usually not even possible)"
Affects: W134 (closed), REQ_PlotRoad_W033.

## D239 · 2026-12-20 21:42 ET · Sean Brennan  ← Q283 (A)
Q283 A "One helper, every wrapper": a new `fcn_VD_reloadIfStale(modelName)` is called by each `fcn_VD_*Simulink` wrapper before it simulates. If the model is loaded and its ModelVersion differs from the file on disk, the helper closes it and loads it again; if the loaded copy has unsaved changes, it stops with an error that names the model. Why (Sean, 9:40 PM): "We should probably clear this variable before running demos, for whichever variables the demo is testing. One purpose of the demos is to perform exactly these kinds of tests - has anything broken due to a recent fix? - so these types of hidden errors are particularly troublesome." Found when demo 7 panel 6 reported a difference of 8 in Sean's MATLAB: the pre-W018 `mdl_VD_dt7dofModel` was still loaded in memory (Claude reproduced 7.98 and Y = 18.25 with the old model, `Project_VDClass\scratch\claudeRun_W018_staleModel.m`); after Sean closed the loaded dt7dof models, demo 7 passed.
Method changed 2026-12-20 21:55 (Claude, measured; same intent): "stale" is the save time inside the .slx file (metadata/coreProperties.xml) differing from the loaded model's LastModifiedDate, not ModelVersion: R2019b-format files load with a different ModelVersion than their file holds (`mdl_VD_st5dofModel`: v1.0 loaded, v13.1 in the file), and two different saves can share a number. The save times agreed to the second in every file tested, R2019b to R2025b (`Project_VDClass\scratch\claudeRun_W137_saveTime.m`).
Affects: W137.

## D240 · 2026-12-20 21:42 ET · Sean Brennan  ← Q284 (B)
Q284 B "No": demo 7 (rk4VsSimulink) stays a visual check; no test asserts its panels' MATLAB vs Simulink numbers. The three `script_compare_*_MATvsSIM` scripts remain the asserted checks.
Affects: script_test_fcn_VD_demoRunExample (unchanged).

## D241 · 2026-12-21 13:49 ET · Sean Brennan  (card #3's order; ← Q288)
Q288, Sean (1:31 PM): "Let's do W010, then a demo for this, then review; then W131, a demo for this, then review; and then finally the ABS, a demo, and review. W114 lacks context for Sean so unable to decide on this one." So card #3 runs in three stages, each with its own demo and Sean's review before the next: (1) the steering lag W010 (`SteeringSubsystem=`, D175); (2) the relaxation length W131; (3) the ABS controller W138. W114 (the shared road-scene function for the wet-road ABS demo) is undecided until Claude explains it.
Affects: W010, W131, W138, W114, card #3.

## D242 · 2026-12-21 13:49 ET · Sean Brennan  (the ABS controller's form; two new Someday cards; ← Q289 A)
Q289 A, Sean (1:31 PM): "Let's do A, as this is more of industry standard and representative of early-generation ABS systems. Let's add option B to a "Someday" card. Before starting with option B, we need to integrate a Kalman Filter that estimates, based on simulated measurements from an accelerometer and wheel rotation measurements, the actual wheel slip. This also implies that, for option B, we need to build out another capability first, which itself is another card: the ability to convert simulated outputs into simulated sensor measurements. For simulated sensor measurements, this will require sensor characteristics - random variation, random walk, power spectral density, sampling rate, etc. - to be specified such that the "simulated measurements" have qualities very similar to an actual vehicle. Again, this is a different card than the "Proportional Integral ABS Control" card. Please call this other card "Simulated Measurement Error"."
So: W138 is the slip-threshold ABS controller (rule-based: cut brake torque above one slip, restore it below a lower one, with a hold). W139 "Proportional Integral ABS Control" (Someday) needs a Kalman filter that estimates wheel slip from simulated accelerometer and wheel-speed measurements, which needs W140 "Simulated Measurement Error" (Someday): outputs turned into sensor measurements with specified noise, random walk, power spectral density and sampling rate, close to a real vehicle's.
Affects: W138, W139, W140, card #3, two new cards.

## D243 · 2026-12-21 15:02 ET · Sean Brennan  (the Tires demo's goal panel; ← Q301, Q302 A, Q304 A, Q305 A, Q306 B)
Sean, 2:20 PM: the goal panel shows the three things a tire makes from slip, in 3 columns and 2 rows: on top a stick-figure sketch each (top view, lateral force; side view, r omega against V at the patch, Fx at the hub; top view, the lateral force on an arm behind the kingpin's ground point, with an arc for Mz; the same slip angle in both top views), below the linear tire as a placeholder. Q301 fixes (Sean): "rim velocity", not "speed", beside V; sign notes "(positive as shown)" / "(negative as shown)" under Fy, Fx, Mz; an arrowhead on the alpha arc and "(negative value shown)"; the Fx label off the rim; "Normalized" in the plot titles. Q302 A: a dot on each plot at the sketch's slip. Q304 A: build it. Q305 A: the Fx arrow points backward (braking, negative), as drawn. Q306 B: the panel must read at the demo's 760x720 window (L034): Claude trims the sketch labels Claude added and shortens the rest; a larger window only if that proves hard. Built as `fcn_VD_plotTireSlipSketches` (+ test).
Affects: script_demo_VD_tires panel 1, fcn_VD_plotTireSlipSketches, L034.

## D244 · 2026-12-21 15:02 ET · Sean Brennan  (the Tires demo's story, redrawn; ← Sean, 2:58 PM)
Sean, 2:58 PM, panel by panel of the old demo: "Old Panel 2 of demo is already, essentially, Panel 1 of new demo. We could just reuse it and redo the titles to "start" the story of the demo's assertion/evidence style. Old Panel 3 is good, but needs to be in the same 2x6 plot style of the new Panel 1. Old Panel 4: same comment [...]. Old panel 5. This introduces the idea of a g-g plot. Suggest that this be it's own panel style, e.g. ONLY showing this. But we should think about what this looks like across all the tire models so that user understands that the brush model is adding value in terms of "mixing" the effects correctly. Of note: the linear tire model will simply just go out of the limits directly, so we could show this but don't need to expand the friction ellipse too much - the idea is to show that the linear tire model really has no awareness of the friction ellipse. Let's mock up this up. The side-by-side panel show (Panel 6, step 1 in old demo) is really nice to illustrate that, locally, the effect of the ellipse doesn't matter. I'd suggest this side-by-side view AFTER the ellipse (by itself) has been shown and presented. Also, the green "linear within" area shown in the left-hand plot, this same area should be plotted with green point styling in the friction ellipse side [...]. In the old demo, panel 7, step 1: suggest the first step to NOT show any tire data yet (let that be step 2). Rather, we need to explain the meaning of a model "anchor" in this very first step of the panel. Let's ONLY show the anchors, and add text next to each that explains the physical meaning associated with each x value. Also, this might be a good panel to return back to the 2x3 view [...] or perhaps [...] a 1x3. The goal is to show that anchors should/could exist in lat, long, moment plots (even if we don't have them, yet). [...] Let's get the "core" panel styling done for the remainder of the demo, review these first, and then we'll switch from the old demo to new demo, and then do a final review."
Affects: script_demo_VD_tires (all panels), its DemoExplanation doc, card #1.

## D245 · 2026-12-21 15:16 ET · Sean Brennan  (the Tires demo's core panels; Dugoff and brush reach their anchors; ← Q307 B, Q308 A, Q309 A, Q310 B, Q311 A, Q312 A)
Q308 A: the linear tire, then the brush tire dry and wet, each in panel 1's 2x3 style (sketches on top; normalized lateral, longitudinal, moment below). Q309 A: the g-g plot alone, all five models holding one slip angle while braking 0 to 30%, one model per step (linear first). Q310 B: the side-by-side after it: on the right only the left plot's pure-lateral sweep, green for the same slip angles as the left's band (one-to-one). Q312 A: the anchors panel's first step shows only the anchors (1x3), each with its physical meaning; the models come from step 2.
Q307 B, Sean (3:13 PM): "B, but let's discuss Dugoff model also. Sean's understanding of this model is that one of the inputs to this model was sliding friction. This "anchor" can (and should) be shown, to demonstrate that the model's output is asymptotically approaching the given anchor value. In other words, let's fix Dugoff first, then brush." Q311 A: the library's Dugoff takes the sliding friction alone (textbook form; reverses D201 (c)'s friction falling from the peak); its force rises toward the sliding anchor and never passes it; the peak anchor is one its form cannot reach. Then the brush tire gets two frictions, a peak and a sliding one, in fcn_VD_tireBrush itself (the vehicle models' code), with the MATLAB vs Simulink checks redone (L032: the Simulink brush follows).
Affects: fcn_VD_tireModel (Dugoff), fcn_VD_tireBrush and the Simulink brush subsystems, script_demo_VD_tires, Documentation_VDClass_TireAnchors.md (6.8, 6.9).

## D246 · 2026-12-21 15:24 ET · Sean Brennan  (the brush tire keeps one friction; ← Q313 C)
Claude's test (`Project_VDClass\scratch\claudeRun_brushTwoFrictions.m`, the repo's brush formula in pure cornering, 8 per rad, sliding 0.75): with a peak friction in the adhesion limit, the peak reaches 1.15 mu only at mu_peak/mu_sliding about 1.75, and even then it sits at about 0.26 rad (anchor 0.16), full sliding from about 0.46 rad; at a ratio of 1.15 the peak is 1.006 mu. The peak's place is set by the slope and the peak friction, not free. Q313 C: the brush keeps one friction; like textbook Dugoff it approaches the sliding anchor and has no peak, and the demo explains it. No vehicle-model or Simulink change. Replaces the brush half of D245 (Q307 B).
Affects: D245, script_demo_VD_tires (anchors panel), Documentation_VDClass_TireAnchors.md (6.9).

## D247 · 2026-12-21 16:33 ET · Sean Brennan  (the brush tire gets Svendenius's static friction; the load panel dropped; ← Q314, Q315 A, Q316 B, Q317 A)
Q314, Sean (3:46 PM): "Style looks correct, but brush model looks wrong. Suggest dropping panel 7, as it's not about comparing different tire models (the point of the demo) but about load sensitivity. Still not clear to Sean why brush model is not showing ability to meet anchors. Sean thought (and may be wrong) that this model included both sliding and peak friction effects." The load-rule panel is dropped (the TireAnchors doc keeps the load rule).
Q315 A, Sean: "A, but don't simply adopt that value. The goal in reading is to test whether the 1.15 assumption (e.g., option B) makes sense. The expectation is that the peak friction specification, if entered correctly, causes the peak force value F_peak = mu_peak*Fz, and the sliding friction causes F_sliding (e.g. at large slip angles) = mu_sliding*Fz." Q316 B: Claude downloaded the thesis (Svendenius, "Tire Modeling and Friction Estimation", Lund 2007; 2.9 MB) and read it; Sean (4:24 PM): "Please make a copy of the thesis available in Documents/References folder."
Found (thesis section 4.2, pp. 72-75): with static mu_s above kinetic mu_k the peak comes before full sliding and is BELOW mu_s Fz: eq. 4.11, F* = mu_s Fz (4 - 3m)/(3 - 2m)^2, m = mu_k/mu_s (matches Claude's numbers from the repo's code). So Sean's expectation holds for sliding (F = mu_k Fz) but not for the peak. Svendenius calibrates the other way: from a chosen peak and m, solve mu_s. For the anchor's peak 1.15 mu_k Fz, m is about 0.58, mu_s about 1.72 mu_k; the peak's place follows from eq. 4.10 (about 0.25 rad, not the anchor's 0.16). He notes a "sharp hook" before total sliding and reasons to use equal frictions (p. 75).
Q317 A, Sean: Svendenius's calibration. Built: the vehicle models' brush force code applies vehicle.friction_ratio (mu_sliding/mu_static, the field the aligning moment already used) to the sliding force; every vehicle file has 1, so st5dof, dt7dof and Simulink are unchanged (their tests pass). fcn_VD_tireBrush gets option PeakOverSliding and solves eq. 4.11 for m; the library brush uses the anchor's 1.15; fcn_VD_tireFromAnchors calls fcn_VD_tireBrush instead of its own copy. Measured: the brush's peaks now meet anchor 6 (lateral and longitudinal); the lateral peak's angle matches eq. 4.10 carried over to cornering within 0.002 rad (script_test_fcn_VD_tireMeasureAnchors). Replaces D246.
Affects: fcn_VD_st5dofTireForcesBrush, fcn_VD_dt7dofTireForcesBrush, fcn_VD_tireBrush, fcn_VD_tireModel, fcn_VD_tireFromAnchors, their tests, script_demo_VD_tires, Documentation_VDClass_TireAnchors.md (6.9), Documents/References.

## D248 · 2026-12-21 19:59 ET · Sean Brennan  (the Magic Formula with both slips falls toward sliding; ← Q319 A)
Sean (7:50 PM), on the Tires demo's panel 4, step 4: "it is not clear why the magic formula results go up to the peak force, and then do not decay down to the sliding force. [...] This seems like an error." It was: fcn_VD_tireModel computed Fx and Fy each as if the other slip were zero, then cut the pair to the peak circle, so with the slip angle held the total force stayed at 0.8625 Fz even with the wheel locked.
Q319 A, Sean: one combined slip, a test, and panel 4 extended from 30% braking to a locked wheel. Built: each slip divided by its own peak slip; the size of that pair drives the pure curves; each force (and the moment) takes its slip's share. With one slip alone it gives the pure curves back (largest gap 5E-13 N). At 0.07 rad the total force is now 0.862 at 10% braking, 0.815 at 30%, 0.771 locked (sliding 0.75). A simplification, not Pacejka's full combined-slip formula, and not checked against tire data. Test: script_test_fcn_VD_tireModel 20008.
Affects: fcn_VD_tireModel (magicFormula) and its test, script_demo_VD_tires (panel 4).

## D249 · 2026-12-21 20:18 ET · Sean Brennan  (the Tires demo's closing sentence; finish, merge and release; ← Q320)
Sean (8:12 PM): "The last summary: "Given the same anchors, the five models still differ: that is modeling error." This may not be true. It's better to say: "Even with the same anchors, there are variations between the models that illustrate their differences." This is a minor fix, so no need to review. Please change, and prep for merge and release." Changed in the demo's last panel and wherever the documents and headers made the same claim (Documentation_VDClass_TireAnchors.md, Documentation_VDClass_DemoExplanation_Tires.md, fcn_VD_tireAnchors). D197's own words stay as recorded.
Claude, at the commit: the Svendenius thesis PDF (D247) is NOT committed. This repo is public, and the PDF's first page says "You may not further distribute the material". It stays in Documents/References on Sean's PC, untracked; the documents link to Lund University's copy.
Affects: script_demo_VD_tires (panel 8), the two tire documents, fcn_VD_tireAnchors, release VDClass_2026_12_21.

## D250 · 2026-12-22 07:08 ET · Sean Brennan  (the brush tire follows the thesis; its friction falls with sliding; ← Q321 A)
Sean (6:10 AM), on the Tires demo's panel 4: "the blending behavior that combines lateral and longitudinal combined cases seems like it may be off as the transition shown in the demo (panel 4, step5) seems abrupt compared to the magic formula (panel 4, step 4). One or both of these models seems wrong."
Q321 A, Sean: "A. But before doing this, please compare the thesis to the code. Our goal should be to represent the thesis faithfully and not add significant deviations in code structure. It is OK for us to use anchors to decide parameters such that this model, as much as we are able to, is following our given anchors. But it is not OK to change the equations away from the author's form, as this would confuse anyone else who may be trying to understand the relationship between the code and the thesis. Indeed, in the code itself, please document using clear comments exactly which equation and which page the association between the code (each line or section of code) and the thesis."
Found: the brush force equations match the thesis; the abrupt drop came from D247's constant static friction. Built: eq. 4.14 (p. 74), one friction for all bristles, falling with sliding speed; the moment by (3.39) to (3.41) with both slips; equation and page in the code. The anchors set the sliding friction and the braking peak. Estimated (E): exponent 1, speed scale 1/ln 20 of the forward speed. Not met: the cornering peak (0.82 Fz at 0.256 rad; anchor 0.8625 at 0.16). Eq. (3.40) is printed with the wrong sign; the code follows the integral above it. st5dof and dt7dof forces unchanged. Replaces D247's friction.
Correction to D247 and D249: the thesis read is Svendenius's 2003 licentiate thesis, "Tire Models for Use in Braking Applications", not his 2007 one. Page and equation numbers there stand.
Affects: fcn_VD_tireBrush, fcn_VD_tireModel, fcn_VD_tireFromAnchors, their tests, script_demo_VD_tires, Documentation_VDClass_TireAnchors.md (6.9).

## D251 · 2026-12-22 07:08 ET · Claude, under Q321  (the Magic Formula with both slips: Bakker's 1989 method)
D248's rule gave the wrong direction: at a locked wheel its lateral force was about 25% too small. Now (3.68), (3.70), (3.71), pp. 48-49 of the 2003 thesis; q1 = 1 is an estimate (E). Pure-slip curves unchanged. Replaces D248's rule.
Affects: fcn_VD_tireModel and its test, TireAnchors 6.10.

## D252 · 2026-12-22 07:08 ET · Sean Brennan  (where LargeData is kept; ← Q322)
Sean (6:23 AM): "It is at the following OneDrive account, available to the IVSG engineering team: \\IVSG\GitHubMirror\VehicleSimulations\ChassisModels\VDClass". The thesis PDF is in LargeData/References, not in git; the README has a References section.
Affects: README.md, CLAUDE.md.

## D253 · 2026-12-22 07:08 ET · Sean Brennan  (the steering actuator and its demo; W010)
Sean (6:10 AM): the actuator is usually critically damped, about 3.5 Hz; "the actuator MATLAB function for this behavior should be functionalized, and allow the user to set this frequency and damping ratio, and as well set the slew rate." Demo: panel 1 what lag means (a 5 degree step, ideal and through the actuator); panel 2 both into st2dof, straight at 20 m/s. Built: fcn_VD_controllerSubsystemSteeringSecondOrder, and script_demo_VD_steeringLag rebuilt on two panels (the 7 Hz curve is an extra step in panel 1). The closed-loop version of the demo stays in commit 728fabd.
Affects: W010, D241 (stage 1), Documentation_VDClass_SteeringSubsystem.md.

## D254 · 2026-12-22 07:32 ET · Sean Brennan  (the vehicle models' aligning moment with wheel slip; W141)
Sean (7:17 AM): "Go ahead and start fix 4.3 now, while we review the updated demos. Sean would like the merge to be as error/bug free as possible." Built: (3.39) to (3.41) of the 2003 thesis, written in the paper's Xi form, in both MATLAB functions (optional fifth input, wheel_slip; left out, as before) and the four Simulink blocks. The moment is an output only: the vehicle's motion is unchanged. The friction estimators still assume no wheel slip (W142). Also: the misprint of (3.40) noted in the README beside the reference (Sean, 7:17 AM); the anchors first in the legends of Tires panels 6 and 7 (Sean, 7:24 AM).
Affects: W141, W142, README.md, TireAnchors 6.9 to 6.11, script_demo_VD_tires.

## D255 · 2026-12-22 07:49 ET · Sean Brennan  (anchor 10: the aligning moment's zero crossing; ← Q326)
Sean (7:45 AM): "Move it to 0.298", after asking (7:43 AM) "Why are the moments then so different between two models that give almost the same forces?" The zero crossing goes from 0.16 rad (Claude's assumption, D209) to the brush tire's full slide, front tire, static load. One value for both axles and every load; the rear brush tire's own full slide is 0.222 rad. Anchor 12 follows: 0.0745 rad. Changes the Magic Formula's moment only. Replaces D209 for this value.
Affects: fcn_VD_tireAnchors, Data/vehicleParameters_2013ToyotaPriusFour.mat (TireFront, TireRear), TireAnchors 6.5, the Tires demo.

## D256 · 2026-12-22 08:03 ET · Sean Brennan  (the brush tire's friction fall; ← Q324)
Sean (7:59 AM): "Switch, then merge". Eq. (4.14)'s exponent 2 and speed scale V/2 replace 1 and V/ln 20 (D250). Front tire, static load: cornering peak 0.836 Fz (was 0.820; anchor 0.8625), locked wheel 0.752 (was 0.758; anchor 0.75), braking peak at slip 0.119 (was 0.113; anchor 0.12). The whole patch now slides at 0.304 rad; anchor 10 stays 0.298 as Sean chose (D255). Still estimates, not from tire data. The vehicle models are not affected.
Affects: fcn_VD_tireBrush, TireAnchors 3, 4, 6.5, 6.9, 6.11, the Tires demo.

## D257 · 2026-12-22 09:40 ET · Sean Brennan  (finishing the demo work: scope, Work Zone fixes, brush speed; ← Q329 B, Q328 A, Q327 A)
Sean (9:18 AM): "Let's finish up the demo work". Q329 B: cards #1 and #2, plus the steering-lag demo's review (card #3, stage 1). Q328 A: fix all three flaws in the Work Zone demo's last panel. Q327 A: speed up the brush tire, then the runtime panel, a mockup for Sean first (W143).
Built: the Work Zone summary and step 10 name the patch exception; the gentle driver's note is in its line's color; the taper charts' gray lines are in the legend, each with its own marker. fcn_VD_tireBrush keeps each solved static friction and reuses it: forces identical, bit for bit, in 7200 cases. In one run, 4 tires took 0.57 ms a call against 2.4 ms when every call had a new friction. The load does not matter, since the library sets C_x in proportion to it.
Also measured: the equations-alone code matches the library to 1E-10 N. Library times moved between runs (the brush: 0.51, 0.85 and 0.57 ms), so a time on a panel is a rough size, not a number to quote.
Affects: script_demo_VD_workZoneGravel, fcn_VD_tireBrush, their tests, W143, cards #1 to #3.

## D258 · 2026-12-22 10:14 ET · Sean Brennan  (the last demo fixes; ← Q330 B, Q331 A, Q332 A)
Q330 B, Sean (10:04 AM), with a picture of Work Zone panel 11: "For the work zone demo, this panel's grey plot at bottom is still not labeled in legend". D257 had fixed only the taper charts. Now every chart names its gray lines: panels 10 and 11 as well.
Q331 A: the Tires demo has a runtime panel (panel 8 of 9), timed live when the demo starts. New function fcn_VD_tireEquationsAlone, the Magic Formula's and the brush tire's equations with nothing around them; its test holds it to the library's forces (within 1E-9 of the load, 303 slips, 18 cases each).
Q332 A: the steering-lag demo is accepted with one added sentence on panel 2: with a driver in the loop, the same lag can matter more. Card #3 stage 1 is done; stage 2 (W131) may start.
Affects: script_demo_VD_workZoneGravel, script_demo_VD_tires, script_demo_VD_steeringLag, fcn_VD_tireEquationsAlone, W143 (done), cards #1 to #3.

## D259 · 2026-12-22 10:33 ET · Sean Brennan  (card #1 closes; ← Q333 A)
Sean (10:32 AM): "A: Yes, close card 1". The Work Zone demo's gray lines read right. The other cards move up one rank: old #2 (tire modeling) is #1, old #3 (subsystems) is #2, and so on. Earlier entries keep the old numbers.
Affects: work_queue.md.

## D260 · 2026-12-22 10:36 ET · Sean Brennan  (the Tires demo is closed; W131's plan next)
Sean (10:36 AM): "Tire demo looks good. This demo is now closed. Let's continue with the relaxation length plan". Said after Claude listed what to look at on panel 8, the runtimes. T008 (the anchors document's plots) is a separate look and stays open. MRG012 merged by Sean as 0093374 (PR #30).
Affects: script_demo_VD_tires, card #1, W131.

## D261 · 2026-12-22 10:45 ET · Sean Brennan  (the tire relaxation length; ← Q334 A, Q335, Q336 A; W131)
Q334 A: the lateral force only. Q335, Sean: "A, but default should be the circumference of the tire (rolling radius, or estimate thereof). Typical values are 2 to 2.5 meters in Sean's experience, and exact values are not required. Also, please add a "Someday" item to check the relaxation length value against literature and against this suggestion below: Cornering stiffness divided by the carcass's stiffness, so it grows with the load. Closer to the physics, but needs a carcass stiffness, which would also be an estimate". Q336 A: two panels.
So (Claude's reading): the lag stays off unless asked for (D200's switch); turned on without a number, it is 2 pi x the rolling radius, 1.99 m for the Prius. The Someday item is W144.
Computed after the answer (linear tires, `scratch\claudeRun_W131_circumference.m`): at 1.99 m the car is stable from 2 to 40 m/s, but lightly damped when slow: damping ratio 0.07 and 50% overshoot at 5 m/s; 0.35 and 23% at 20 m/s (6% with no lag).
Affects: W131, W144, Documentation_VDClass_TireRelaxation.md.

## D262 · 2026-12-22 11:34 ET · Sean Brennan  (the lagged tire force stays in the friction circle; ← Q337 A; W131 built)
Q337 A: "Cap at friction". Found first: at one tire circumference, braking hard in a turn pushed a tire's total force to 1.43 mu Fz (dt7dof; 1.22 in st5dof) for 2.3 m of rolling, since the old lateral force dies slowly while the braking force is instant. Now each lagged lateral force is kept within what the friction circle leaves after the longitudinal force; the total is at most 1.00 mu Fz. The cap is not part of the relaxation equation.
W131 built: option TireRelaxationLength in fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4 (off by default, bit for bit as before), fcn_VD_tireRelaxationLength, and the menu's new last demo, script_demo_VD_tireRelaxation. Waiting for Sean's review of the demo (D241).
Affects: W131, the three solvers and their derivative functions, Documentation_VDClass_TireRelaxation.md, README.md.

## D263 · 2026-12-22 11:57 ET · Sean Brennan  (the relaxation length is one rolling radius; ← Q338, Q339 A; B016)
Sean (11:42 AM), on the demo: "(Panel 2, step 1) Avoid dotted lines. (Panel 2, step 2) Adding lag should not cause yaw rate to oscillate - this is a very odd behavior. Looks wrong. Was lag added as a 1st order term? Seems like it was. Low speed behavior, in particular, would never oscillate this way."
Found: the equation is solved exactly; one circumference (2 m) was too long a length. The equation's length is to 63% of the force; one full turn is about where the force is complete. Q339 A: the default is one rolling radius, 0.32 m for the Prius ("rollingRadius" in place of "circumference"), and the demo steers through the 3.5 Hz actuator. The yaw rate at 5 m/s then passes its steady value by 7%, not 43%, and settles in 0.33 s. Replaces D261's default.
Sean (11:54 AM): "Sean checked typical relaxation lengths, and it looks like (online) most reported values are around 0.3 meters. Sean will have to update his notes with this." So W144 keeps only the comparison with cornering stiffness over carcass stiffness, and a citable source.
Affects: fcn_VD_tireRelaxationLength, the three solvers' headers and tests, script_demo_VD_tireRelaxation, its documents, W131, W144, B016.

## D264 · 2026-12-22 12:01 ET · Sean Brennan  (the tire relaxation demo accepted and merged; ← Q340 A)
Sean (11:59 AM): "A: Accept"; (12:00 PM): "Merged". MRG013 is on main as e98bdf2 (PR #31). Card #2 stage 2 (W131) is done; stage 3, the ABS controller (W138), starts with its plan, Documentation_VDClass_ABSSubsystem.md.
Affects: W131, W138, card #2.

## D265 · 2026-12-22 12:43 ET · Sean Brennan  (the ABS stage: a friction peak, two plain panels; ← Q341 A, Q342 A)
Q341 A: the tire library's friction peak (1.15 x sliding, an estimate) becomes an option in st5dof and dt7dof, off by default, and the ABS demo uses it: with their constant friction ABS can never shorten a stop. Q342 A: the demo has two plain panels (one wheel; braking while steering on a wet road). W114, the animated wet-road scene, goes to Someday.
Affects: W138, W114, Documentation_VDClass_ABSSubsystem.md.

## D266 · 2026-12-22 13:49 ET · Sean Brennan  (the ABS demo: three panels, blue and red; ← Q343 B)
Sean: "Panel 2 - the stopped car needs to be a very different color (red) than the "with ABS" series of boxes (suggest blue for these). Also, after panel 1 and before panel 2, was expecting a side-by-side of no-ABS versus ABS, with box-car representations of both, on XY plot, similar to panel 2's plots but not overlapping, instead side-by-side and only for straight-line stopping. (no "stopped car" in this either, save that for after the straight-line testing) Make sense? Also, suggest a step 3 on panel 1 that shows the slip (x-axis) versus longitudinal force (y-axis), with the utilized slip/force values plotted against the tire curve. The idea is to show that ABS is cycling back/forth across the peak value."
Done as asked: ABS blue and the stopped car red; new panel 2, the two straight stops in neighboring lanes; panel 1, step 3, force against slip. Found: the slip runs between 0.054 and 0.157, across the peak at 0.078, about a third of the time below it; the force averages 99% of the peak.
Affects: W138, script_demo_VD_ABS, its explanation, Documentation_VDClass_ABSSubsystem.md, menu test case 20022.

## D267 · 2026-12-22 18:48 ET · Sean Brennan  (the ABS demo accepted; ← Q343 A)
Sean: "A: Accept". W138 is done, waiting for its merge (MRG014). With it, card #2's three stages (steering lag, tire relaxation, ABS; D241) are done; its small open questions remain (Q325, SUB-Q001 to SUB-Q003).
Affects: W138, card #2, Documentation_VDClass_ABSSubsystem.md, Documentation_VDClass_DemoExplanation_ABS.md.

## D268 · 2026-12-22 20:38 ET · Sean Brennan  (what is left of the subsystems card; ← Q325 A, SUB-Q001 A, SUB-Q003 "Fix it now")
Q325 A: the friction estimators, MATLAB and Simulink, take the wheel slip (W142). SUB-Q001 A: `fcn_VD_st2dofClosedLoopControllerRK4` gets the steering-actuator option. SUB-Q003, Sean's own words instead of an option: "Fix it now": the Simulink models get the steering actuator now, not as a later W-item (W145).
Done by Claude, with these choices of its own: the evaluator and the tuner pass the option through; Simulink calls the actuator's MATLAB function (one shared part), so student-written actuators and both limits work; the friction estimate takes the physically possible solution of the cubic, since the paper's closed formula fails when braking; when two frictions fit, the smaller is given, with a flag. Merge: MRG014 is on main (180e9ae).
Affects: W142, W145, W138, card #2, Documentation_VDClass_SteeringSubsystem.md, Documentation_VDClass_TireAnchors.md, README.md.

## D269 · 2026-12-22 20:51 ET · Sean Brennan  (hard rule: no merge before the demo is approved; MRG015 withdrawn)
Sean: "Let's no do merge requests before results are checked. Sean has seen no demo items that show the effects of steering lag or dynamics. Past demo results have shown that merge requests prior to demo check-offs have pushed incorrect code implementations. Please add a hard rule: there should be no merges until demo items of the code being merged have been completed and approved. Please withdraw this merge request until the demo item is presented to Sean."
Done: the rule is in CLAUDE.md, Git section (L036). MRG015 is withdrawn; no pull request had been opened on GitHub, and the work stays on `claude/2026-12-22-subsystems-close`. Not yet shown to Sean: a driver tuned with the lag, the lag in Simulink, the friction estimate while braking.
Affects: CLAUDE.md, W142, W145, W146, card #2.

## D270 · 2026-12-22 21:00 ET · Sean Brennan  (the demos for the steering lag and the friction estimator; ← Q344, Q345 A, Q346 B)
Q344, Sean: "The steering lag should not be changed. Rather, the demo should show in panel 1 the difference between an instantanous steering response versus response with an actuator. [...] (Panel 2) The same 2 inputs from panel 1 [...] are passed into a representative model (perhaps the 7dof model?). The 3 primary outputs appear as 3 subplots (a 1x3 grid): 1) yaw rate versus time, 2) lateral velocity versus time, and 3) XY plots. [...] Choose a nominal speed wherein vehicle dynamics are evident, 20 m/s. (Panel 3) Finally, the effect of actuator dynamics on closed-loop control should be shown. Choose a controller that is fairly well tuned at 20 m/s (a fixed time preview controller, for example) for the actuator-free case. Then show how the closed-loop behavior changes with actuator dynamics, for exactly the same controller gains and preview settings. [...] For all cases, assume actuator dynamics typical of industrial steering systems, e.g. 3 Hz bandwidth, critically damped."
Q345 A: a new three-panel demo of the friction estimator. Q346 B: the demos first, then W146.
Claude's readings, open to correction: bandwidth is the -3 dB one (natural frequency 4.66 Hz), and the library's default actuator stays as it is. Both demos built the same evening; they wait for Sean's review, and nothing merges before it (D269).
Affects: script_demo_VD_steeringLag, script_demo_VD_frictionFromMoment, their explanations, W142, W145, W146.

## D271 · 2026-12-22 21:38 ET · Sean Brennan  (the steering demo's review: name, lines, gain)
Sean: "Technically, this is not steering lag - lag usually implies pure delays. This is steering dynamics. Demo and titles in demo need to be renamed to "steering actuator dynamics"." "Avoid dotted lines (this should be a general rule in demos). Choose a color for without actuator (black?) that will be consistent throughout all panels." "Gain is not shown in panel 3 step 2 [...] but gain is shown in Step 3. Gain should be shown, and in same format, in both locations."
Done: renamed to script_demo_VD_steeringActuatorDynamics (menu, explanation, picture and the texts that point to it); solid lines in this demo and in the friction demo, black without and orange with the actuator throughout; gain and preview in the plot title and the narration of every step of panel 3. The rules are in CLAUDE.md (L037, L038). The other demos and functions: W147, W148.
Affects: script_demo_VD_steeringActuatorDynamics, script_demo_VD_frictionFromMoment, CLAUDE.md, W147, W148.

## D272 · 2026-12-22 22:17 ET · Sean Brennan  (both demos approved; where the rest is shown; the menu's groups; ← Q347, Q348 A, Q349 A)
Q348 A: script_demo_VD_steeringActuatorDynamics approved. Q349 A: script_demo_VD_frictionFromMoment approved.
Q347, Sean's own words: "MATLAB vs Simulink already has a demo - that test should live in another panel of that demo (Demo 7). For the friction portion, this comparison of estimators could be an addition to the "Driving over low-friction patches", or a demo right after this existing demo." "Demos 3 to 6 already demo steering controllers. The addition of actuator dynamics (and tire relaxation length) both affect this. Perhaps make this Demo 7, after the 3 to 6 sequence, to show how delays in force production due to actuators and relaxation can cause instabilities, but tuning controllers with these effects "in the loop" can still work. This would require renumbering the subsequent demos accordingly."
On the menu: "the nuance of "new users" and "programmers" is at this point very confusing"; Sean lists the topics (models; steering controllers; MATLAB vs Simulink; combined steering and throttle; parameters; maneuvers; tires; braking and steering; assessment; plotting; friction; inversion of signal flows; subsystems) and asks for Claude's view "before reordering demos". Standard maneuvers: "many are missing from ISO / SAE / ASTM / etc. standards. Need to fix this as a W item".
Still no merge: W149, W150 and W151 must be shown and approved first (D269).
Affects: W142, W145, W149 to W153, fcn_VD_demoRunExample.

## D273 · 2026-12-22 22:39 ET · Sean Brennan  (the demo menu in six groups by topic; ← Q350 A)
Q350 A "Parts before drivers": the groups "new users" and "programmers" are replaced by Models; Vehicle and its parts; Maneuvers, scoring, plotting; Drivers; Road friction; Working backward (23 demos). Supersedes the "new users first" part of D029.
Built with it, for Sean's review before any merge (D269): the new demo script_demo_VD_steeringControllerWithDynamics (W149), panel 7 of script_demo_VD_rk4VsSimulink (W150), panel 3 of script_demo_VD_frictionFromMoment (W151). Claude's additions: TireRelaxationLength in the driver solver, the evaluator and the tuner, which the new demo needs (L035); a test that each explanation gives its demo's menu title.
Affects: fcn_VD_demoRunExample, script_demo_VD.m, Documentation_VDClass_DemoFlow.md, W149 to W152.

## D274 · 2026-12-22 22:55 ET · Sean Brennan  (reviews before the merge; ← Q351 B, Q352 A, Q353 B)
Q352 A: panel 7 of script_demo_VD_rk4VsSimulink (the steering actuator in both tools, W150) approved. Q351 B and Q353 B: Sean wants changes in script_demo_VD_steeringControllerWithDynamics (W149) and in panel 3 of script_demo_VD_frictionFromMoment (W151); what to change is still to come from Sean.
Affects: W149, W150, W151.

## D275 · 2026-12-22 23:21 ET · Sean Brennan  (stored results; the friction demo ends with a map; ← Q351 B, Q353 B)
Sean, 11:10 PM: "the biggest issue is the long delay to start the demo. Could we simply save the calculations in a mat file once". Sean named script_demo_VD_steeringActuatorDynamics; Claude did it for that demo, for the new tuning demo (the slowest) and for the friction demo.
On panel 3 of script_demo_VD_frictionFromMoment: "Sean cannot think of any "normal" tire where this condition comes up - longitudinal stiffness is usually MUCH higher (by a factor of ~2) than lateral. [...] It should be deleted." On panel 4: "the last thing viewed is itself a failure, which implies (incorrectly) that this friction estimation method overall is a poor choice [...] we need to emphasize both the "working" and "not working" areas. Could we approximately show these regimes in, for example, a steering magnitude (x-axis) versus friction magnitude (y-axis), assuming steady values"; the two-answer case "should again be deleted".
Done: both parts deleted; the last panel is that map. Its borders rest on an assumed sensor error (5% plus 0.5 N-m). The Simulink estimators are shown in no demo now: Q354.
Found: the car of the 2021 Simulink models has Ca 95000 to 110000 and Cx 65000, the unusual way round (W154).
Affects: W149, W151, W154, fcn_VD_demoStoredResults.

## D276 · 2026-12-22 23:27 ET · Sean Brennan  (every demo item approved; the merge may be asked for; ← Q351 A, Q354 A, Q355 A)
Q351 A: script_demo_VD_steeringControllerWithDynamics approved. Q355 A: the map, panel 3 of script_demo_VD_frictionFromMoment, approved. Q354 A "Tests are enough" for the friction estimators in the five Simulink models. With Q348 A (steering actuator dynamics), Q350 A (the menu's groups) and Q352 A (the actuator in MATLAB and Simulink), every change on claude/2026-12-22-subsystems-close is approved (D269): merge request MRG016.
Affects: W142, W145, W149 to W152.

## D277 · 2026-12-22 23:54 ET · Sean Brennan  (a clean work slate; two features come forward)
Sean, 11:51 PM: "MRG016 merged. Please update the cards so Sean has a sense of what's remaining. The goal is to clear out to-do items and have, as much as possible, a clean work slate. There's two significant feature additions that are needed to wrap up the core library functions, and these need to come forward quickly."
Done: MRG016 is on main (a21aa9c). The work queue is rebuilt into seven cards; the listings of 2026-12-17 and the closed bugs left the file (git keeps them). Card #1 holds the two features, which Sean has not named yet (Q356); twelve old items are proposed for closing (Q357).
Affects: every card; W155.

## D278 · 2026-12-23 00:03 ET · Sean Brennan  (the two features: suspension models, then their kinematics; ← Q356, Q357 B)
Q356, Sean: "We need 1) a range of suspension models (2DOF base-excited suspension example, e.g. one wheel, that includes lift-off testing; and a suspension at each wheel - this adds 8 states, 2 for each tire, and thus produces a 15DOF model) and 2) once the 15dof is done, a combined suspension with kinematics so that anti-dive, anti-pitch, and anti-squat behavior can be included within the 15dof model. NOTE: the standard maneuvers work would follow, but is not really critical or useful until we can start adding dynamic load transfer effects and terrain-aware response, which is the focus of the 2 big code additions above."
Q357 B "Keep some": Sean has not said which, so none of the twelve is closed yet (Q359).
Claude's note: 7 + 8 adds states to degrees of freedom; with the body's heave, pitch and roll, which anti-dive needs, the count is 14 (Q358).
Affects: card #1, W153, W155 to W157, W124, Documentation_VDClass_SuspensionModels.md.

## D279 · 2026-12-23 00:10 ET · Sean Brennan  (no new cards while the slate is cleared)
Sean, 12:09 AM: "Please remove the card and return back to original goal: we are trying to clear out cards now for a fresh slate. Adding card right now only confuses this issue. Are the old cards up to date so Sean can review? We'll need to do a context refresh soon (session restart) anyway."
Done: the suspension card is out; its plan and W155 to W157 are parked as one line, with the standard maneuvers and the simulated sensors. Four cards are left, each checked against the code: the retired files counted again (239, none called by live code), 31 files with the 2021 car's tires, 16 demos with dotted or dashed lines; three outdated looks closed.
Affects: every card; W139, W140, W153, W155 to W157.

## D280 · 2026-12-23 00:58 ET · Sean Brennan  (old files, group by group; cards #1 and #3 now; ← Q361)
12:28 AM: "For A1.6 and A1.11, this will need a demo item and discussion with Claude. It's potentially a core file . The other A1 items are good to Archive." For A2 and A3, check that each original name is not called, "or if it is, that it has a function to receive that call". For A4, "a fast test, and for those that are missing, a W item to back-fill these comparisons".
12:56 AM: "it seems like Card #1 can be started now as a background process"; "Please post Q panel for Card #3 to guide Sean through reviews quickly"; "Card #4 is goal - put everything into release and have cards cleared out completely."
Done: 11 files of A1 in `Archive/`; the checks are in `retired_files_list.md`; W158, W159, B017 added. Suite after the move: 23 of 23 menu cases, 208 of 209 other tests; the one failure is A1.11.
Affects: W012, W158, W159, B017, cards #1 to #4.

## D281 · 2026-12-23 01:14 ET · Sean Brennan  (card #3: T008, SUB-Q002, Q323)
T008 A "Yes, close it". SUB-Q002 C "A later demo" (W161). Q323 A "Yes, download" (Svendenius 2007). Also, 1:07 AM: a question about a demo names the demo's number, and its panel and step if there is one.
Affects: card #3, W161.

## D282 · 2026-12-23 01:30 ET · Sean Brennan  (archive, W146's demo item, the thesis; ← Q362, Q364, Q365)
Q362 A "Yes, all 62": the old plotting functions and comparison scripts are in `Archive/`. Q364 A "Step plus picture": W146 is shown in Demo 3, panel 7, step 2, and in one before-and-after picture in the chat. Q365 A "Yes": the 2007 thesis downloaded (4.6 MB) and the code's citations checked against it.
Affects: W012, W146, W158, card #1, card #2.

## D283 · 2026-12-23 01:41 ET · Sean Brennan  (W146 approved; what the maneuver envelopes are for; ← Q366 A, Q363)
Q366 A "Approve" (Demo 3, panel 7, step 2): checked off for the next merge.
Q363, Sean, 1:39 AM: "The idea behind a maneuver envelope is to calculate a tree of possible paths ahead and indeed move them using matrix transforms. The goal is to show that the transformation method is much faster than recalculating the trajectories over and over. And at least for small angles, the approximation error is quite small. The next goal is to extend this beyond just simple constant radius arc turns and include this as lane change maneuvers for a straight line road. Once this is confirmed, the next idea is to extend this for implementation on roads that have weaves and curves to show how this same transformation technique can be applied in station transverse coordinates directly. [...] And a simple example could show a family of potential lane change maneuvers in ST coordinates and then transform that back into equivalent lane change maneuvers on a winding road. The next step was to show that for a given set of aggressive lane change maneuvers, that a box put in front of the vehicle that is 10 centimeters on each side creates a point of no return [...]. The idea is to map this point of no return as a function of the box and the vehicle width. And then to see how to decompose objects ahead of the vehicle into essentially collection of these boxes and somehow calculate a method of superimposing these points of no return to create boundaries on the road wherein an object on the road maps to constraint sets that the vehicle must not enter, or otherwise a collision must occur. This is a fairly complicated and challenging demonstration, and so Claude is encouraged to tackle it, but probably wait for this to be the last step, since the design and layout may take some back and forth discussion with Sean."
Affects: W159, B017, Documentation_VDClass_ManeuverEnvelopes.md section 7.7.

## D284 · 2026-12-23 02:09 ET · Sean Brennan  (maneuver trees: friction margin, road recovery first, shift up the road; W159)
2:05 AM: "The maneuver tree has to be built with an acceleration margin that accounts for the maximum expected curve-keeping forces. For example, if road friction is 0.9, and staying in lane uses up the equivalent of 0.2 of this (e.g. the friction demand), then the maneuver tree needs to be built to use no more than 0.7 of this."
"My first strategy is to focus ONLY on this road recovery (the same strategy here could be repeated later, by the way, for 'intentional road departure')." "[If] the road recovery strategy to avoid Box A produces a trajectory that intersects another object, call it Box B. Then the entire maneuver tree for Box A is shifted 'up the road' (e.g., in the negative station direction) until Box B is no longer hit. This shift is easy to calculate from the intersection point on Box B. This process is repeated until, within the calculation range of the tree, there are no objects hit. This station-transverse location is then saved as one of the 'point of no return' boundary points. NOTE: the calculation range should include at minimum the stopping distance of the vehicle, so that if the entire roadway is blocked ahead, the vehicle stops, since no swerve action would prevent a collision."
Affects: W159, Documentation_VDClass_ManeuverEnvelopes.md section 7.7.

## D285 · 2026-12-23 02:09 ET · Sean Brennan  (normal tires for the 2021 test car; ← Q368 A)
2:08 AM: "Sean agrees with this answer and approach. Proceed." Sideways 30000 and 35000 N/rad, lengthwise 60000 and 70000 N per wheel, estimated, in one function; st5dof's axle inertia 2.4 kg m^2; a smaller path-following gain. Demo 3, panel 7, step 2 is shown to Sean again.
Affects: W154, B018, card #1.

## D286 · 2026-12-23 03:02 ET · Sean Brennan  (Demo 3, panel 7, step 2 approved with the new tires; ← Q369)
3:00 AM: "Approve". W154 is checked off for the next merge.
Affects: W154, card #1.

## D287 · 2026-12-23 03:13 ET · Sean Brennan  (values fixed inside the Simulink models: all six groups before the release; ← Q370 B)
3:13 AM: "All six before". The groups: (1) other time steps than 0.01 s; (2) steering and torque limits as settings; (3) unused mask numbers out, one model reads its car like the others; (4) no memory between runs in three older MATLAB models; (5) the retiring PathClass call replaced; (6) outside input signals for 10 models (D227, Q272).
Affects: W135, W160, cards #1 and #4 (the release waits for them).

## D288 · 2026-12-23 04:14 ET · Sean Brennan  (solid lines and the relaxation wording approved; ← Q371)
4:13 AM: "Approve", for the seven before-and-now sheets (16 demos). W147 and W148 are checked off for the next merge.
Affects: W147, W148, card #1.

## D289 · 2026-12-23 04:39 ET · Sean Brennan  (a dotted route on the campus-drive map is fine; ← Q372)
4:39 AM: "This is fine as an exception. Sean's comments about the dotted lines was mostly about having these appear alongside other plots. Dotted lines are especially confusing in XY plotting as they look like lane markings. The exception here is fine."
Claude's reading: this removes the reason to hold W097 back, so it is done before the release, as card #4 says; no request to PlotRoad for a solid route. Demo 18 is shown to Sean again.
Affects: W097, L037 (CLAUDE.md), card #4.

## D290 · 2026-12-23 05:10 ET · Sean Brennan  (VDClass follows PlotRoad's map drawing as it is; ← Q374 C)
5:00 AM: "Use PlotRoad's format. Roughly 10 hours of compute time were spent to optimize this display across PCs, laptops, at different refresh rates, etc. The suggested changes here break many of these fixes. These changes were made carefully and intentionally, and VDClass should follow them if possible."
Sean also asked whether the two failing tests were content-critical or stylistic. Checked: stylistic. The car, the trace and every distance mark are where they should be, and nothing is left behind when the views are deleted; the tests looked for VDClass's own label names, object counts and one more mark. They check the content now.
Also: live play runs in real time by default, as PlotRoad's (it was 4 times faster).
Affects: W097, W162, Q375, Demo 18.

## D291 · 2026-12-23 05:20 ET · Sean Brennan  (the request to PlotRoad is withdrawn; ← Q375)
5:19 AM: "Yes, withdraw it". REQ_VDClass_W163 asks PlotRoad to change nothing.
Affects: W162, W163.

## D292 · 2026-12-23 05:42 ET · Sean Brennan  (Demo 3, panel 8, and the hidden-memory picture approved; ← Q373)
5:42 AM: "Approve". W135 and W160 are checked off for the next merge.
Affects: W135, W160, card #1.

## D293 · 2026-12-23 05:47 ET · Sean Brennan  (tests stand for two fixes; the release goes first; ← Q376 A, Q367 A)
Q376 A "Tests are enough": B017 and B019 go into the merge without a demo item. Q367 A "Release first": the maneuver envelope stages (W159) start after the release. Q359: Sean asked for a clickable keep/remove panel with a text box per idea; posted.
Affects: B017, B019, W159, card #4.

## D294 · 2026-12-23 05:50 ET · Sean Brennan  (older ideas: five kept, seven closed; ← Q359)
Keep: W037 "High priority"; W113 "Medium priority"; W085 "Someday item. Would like to check these against models"; W089 "Someday item. Would like to add water depth and LuGre models to the tire model set"; W114 "This is in support of the wet-road models of W089". Remove: W009, W021, W023, W024, W028, W036b, W077.

## D295 · 2026-12-23 06:22 ET · Sean Brennan  (MRG017 merged, VDClass_2026_12_23 released)
6:20 AM: "MRG017 squash-merged, branch deleted on origin". 6:21 AM: "Release VDClass_2026_12_23 is made". Checked: main 1d72fd1 is identical to the tested branch; GitHub lists the release as the latest, not a pre-release.
Affects: card #4 of the 2026-12-23 slate.

## D296 · 2026-12-23 06:52 ET · Sean Brennan  (path trees are corrected by a table, one offset per path point, looked up by curvature; ← Q381)
6:41 AM: "For each path-point (each having a different arc) there will be a unique offset." 6:52 AM: "Before moving forward with functionalizing this method, let's check Claude's note" (st5dof).
Claude reads this as Q381 A; Sean did not name the option. The check: the table holds with st5dof if the stored turns lie closer together near the grip limit (Documentation_VDClass_PathTrees.md section 2.6).
Affects: W159, Q382.

## D297 · 2026-12-23 07:01 ET · Sean Brennan  (the table of path corrections and Demo 22's panel use st5dof; ← Q382 A)
"st5dof, five turns": five stored turns, spaced evenly in the steering that holds the turn; the table is kept in a data file for the demo.
Affects: W159, Demo 22.

## D298 · 2026-12-23 07:09 ET · Sean Brennan  (the method's document is the first part of a demo; the obstacle comes next)
"Yes, please document this method with a flow chart and step-by-step diagram within an MD file, and we'll use this as the first part of a demo." It also confirms D296.
"A function would ingest the precalculated values that are specific to a maneuver tree 'template' and return the true maneuver tree for the given curvature. Note: the results will be model-specific, friction specific, probably speed-specific. But the goal is to generate very fast estimates of maneuvering trajectories."
The obstacle: "take the vehicle's half width and dilate the 10 centimeter square in the sideways direction by a half width and dilate the front of the object facing the vehicle by the distance from the vehicle's origin to the front bumper. This way we could treat the vehicle as a point mass"; "impose a maneuver tree that is constrained to a particular acceleration limit up against the box to determine the last moment at which a recovery maneuver is allowed"; "the recovery maneuver is always going to be toward the center of the pavement, and [...] the object, at least at first, is going to be on the right side of the pavement. This will reduce our maneuver tree from many possible turning maneuvers down to only one"; wider objects "by essentially pushing the offset point in the negative station direction".
Closes Q377 (Claude's reading: the step-by-step story replaces the panel of errors).
Affects: W159, Q383, Documentation_VDClass_ManeuverTrees.md.

## D299 · 2026-12-23 10:18 and 10:22 ET · Sean Brennan  (the swerve is one period of a sine; the last-moment outline is the keep-out zone; ← Q383)
"We could make the tree template a single 'wave' of a sinewave, with varying amplitude and frequency, rather than a constant steering input. [...] It's a common template maneuver because it generates this offset, starts and ends steering at zero degrees, and is easy to parameterize by only 2 values: frequency and amplitude."
"this 'last moment' outline around an object creates the keep-out zone for vehicle control systems - any entry into this area, while following the road (e.g. 'straight line' means constant transverse position, even on curving roads)." To do: the 10 cm box, then a car parked partially in the right-hand lane, on a straight road and then on a curved one. "We'd use these results as panels for a demo addition."
Closes Q383 (Claude's reading: the sine swerve is the recovery that decides the last moment).
Affects: W159, Q384, Documentation_VDClass_ManeuverTrees.md part 3.

## D300 · 2026-12-23 11:12 ET · Sean Brennan  (the last-moment swerve goes no further left than the centre line; ← Q384 A)
"To the centre line": the car's CG stays on the right of the pavement's centre.
Affects: W159, fcn_VD_maneuverEnvelopesKeepOutZone (FarthestLeft = 0).

## D301 · 2026-12-23 11:16 ET · Sean Brennan  (what the new demo shows)
"When ready, Claude can use the results to begin a demo to be added to the list that illustrates the main concepts, differences between lane-change and hard steering, shows a few verifications including a panel that compares computational difficulty of the method versus iterative search using simulations, and discusses tradeoffs. The demo should finish with a summary figure that has a plot or plots that answer the question: does this method work, generally?"
Affects: W159, script_demo_VD_lastMomentSwerve.

## D302 · 2026-12-23 17:05 ET · Sean Brennan  (first look at the last-moment demo, T009: what changes)
Every road panel: equal axes; the stick-figure cars of the earlier demos for both cars; a light grey road, "two 12-foot lanes, solid yellow on left, dotted white down the middle (in 10ft stripe/20ft gap repeated pattern), and solid white on right", 4 ft shoulders; the parked car "straddling the shoulder into the slow lane". "center is correct spelling". The center of the pavement is the dashed white line: "Sean's preference is to use the dashed white for now, but it might be confusing - we'll have to see how it lays out" (the other choice: a thin purple line, "target recovery offset").
A new panel after panel 1: the car shrunk to a point and the obstacle grown, before and after. The followed path swerves left. The followed path shown lightly on every placed tree, and "radius" after 250 m. The lane change set by its period and amplitude, with equations. One panel for the corner to miss, the next for the paths that just miss it. The keep-out zone closed by a thin line. New words for the curve panels and for check 1.
The tradeoffs panel: "it might be getting into levels of detail that confuse more than help". Claude removed it; the table's cost is one sentence in the panel on the work. The last panel: "Good last panel - very clear."
Affects: W159, T009b, script_demo_VD_lastMomentSwerve.

## D303 · 2026-12-23 17:05 ET · Sean Brennan  (the old rotate function and its failing test are archived; ← Q379 A)
"Q379 (A)": `fcn_VD_rotateReachabilityTree` and its test are in `Archive/`.
Affects: W159, retired_files_list.md.

## D304 · 2026-12-23 17:59 ET · Sean Brennan  (second look at the last-moment demo: two changes, the rest approved; ← T009b)
Panel 1 reworded in Sean's words, as "must", "anywhere" and "no time" "are not quite true". A new panel between 5 and 6: the tree of lane changes, and that tree placed three times on the curve, with "There's no requirement that steering has to be a constant input. A lane change input may be preferred because it keeps the swerving vehicle from departing the road suddenly after missing an object." "Panel 5 looks good." "Rest of the demo looks good!"
Claude reads this as: the dashed white center line stays, and only panels 1 and 6 still need Sean's look before the merge.
Affects: W159, T009c.

## D305 · 2026-12-23 19:52 ET · Sean Brennan  (the last-moment demo is approved, all 17 panels; ← T009c)
"Approved", on panels 1 and 6; the other panels were approved in D304. The demo rule (D269) is met for the branch `claude/2026-12-23-after-release`; Claude posts merge request MRG018.
Affects: W159, MRG018.

## D306 · 2026-12-23 19:53 ET · Sean Brennan  (MRG018 merged)
Pull request 35, squash-merged by Sean. Checked: main 81b6ec1 is identical to the approved branch at cb9d866. No release asked for yet.
Affects: W159, card #1.

## D307 · 2026-12-23 21:05 ET · Sean Brennan  (several objects get a demo of their own; ← Q385 A)
"New short demo".
Affects: W159, script_demo_VD_severalObjects, T010.

## D308 · 2026-12-23 21:06 ET · Sean Brennan  (winding roads: the mean curvature, with a wider side margin; ← Q386 A)
"Q386 (A)": look up the mean curvature over the swerve, with a side margin of about 0.3 m instead of 0.1 m, checked against the simulated car.
Affects: W159 stage 3, fcn_VD_maneuverEnvelopesKeepOutZone.

## D309 · 2026-12-23 21:59 ET · Sean Brennan  (first look at the several-objects demo, T010: what changes)
Panel 2, step 3: "it looks like the second object would be hit, but title stays to slide trajectory backward until it is not hit. So title and diagram do not seem to agree with each other. Also, the enclosed area here should include both objects as a keep-out zone." And: "unclear why the last-moment boundary does not extend entirely across front faces of both objects in the road."
Claude had calculated the outline only for places where the car fits in the lane, up to 0.5 m from the center line. It now runs across the whole front of the objects as grown by the car's size, in every panel that shows it; the zone is closed around all of them; and panel 2 shows swerves that start on the outline.
Affects: W159, T010b, script_demo_VD_severalObjects.

## D310 · 2026-12-23 22:35 ET · Sean Brennan  (the several-objects demo is approved, all 9 panels; ← T010b)
"Approved". The demo rule (D269) is met for the branch `claude/2026-12-23-several-objects`; Claude posts merge request MRG019. Q387 and Q388 stay open.
Affects: W159, MRG019.

## D311 · 2026-12-23 22:38 ET · Sean Brennan  (no demo for W164; 0.3 m stays; the first demo's outline is extended; ← Q389 A, Q387 A, Q388 A)
Q389 A: the speed fix of `fcn_VD_createTransformMatrix` (W164) may merge without a demo item. Q387 A: 0.3 m stays free beside the car on roads whose radius changes. Q388 A: the first last-moment demo gets the same longer outline, on a new branch after the merges; Sean looks at the changed panels.
Affects: MRG019, W164, W159, W165.

## D312 · 2026-12-23 20:19 to 21:48 ET · Sean Brennan  (card #2's answers, given in its own session; ← Q390 to Q395, T020)
Q390 "A, retire" (8:19 PM): the two load-stage Magic Formula functions go to Archive. Q391 "B, do all and RK4 also" (8:24 PM): all st5dof and dt7dof twins become one function each, the solvers included. Q394 "A, the RK4 demo" (9:10 PM): the RK4 against Simulink demo shows them. T020 "Approved" (9:46 PM). Q392 A and Q393 A (about 9:48 PM): six leftover files to Archive; two functions move to their own folders. Q395 A: st5dof's load floor, the retired tire functions and two moved Simulink models may merge without a demo item. Copied here from the change logs of `Documentation_VDClass_TwinFunctions.md` and `Documentation_VDClass_ComponentFolders.md`, where the questions stand in full.
Affects: W016, W017, W086, W170 to W174, B010, B011, B021, B022.

## D313 · 2026-12-23 22:59 ET · Sean Brennan  (both cards merged; a release follows)
"Both merged" (10:59 PM). Checked: main 85a4c53 (MRG019, 10:41 PM) and d5e574a (card #2, 10:56 PM; it went in as MRG021, in place of MRG020). Card #1's files on main are identical to the approved branch. 11:08 PM: "prepare a release once the tests pass". Claude prepares VDClass_2026_12_23b; W165 (the first demo's longer outline) stays out, since Sean has not seen it.
Affects: W159, card #1, card #2, W165.

## D314 · 2026-12-23 23:41 ET · Sean Brennan  (VDClass_2026_12_23b released)
"Released". Checked on GitHub: the latest release, not a pre-release; its tag is main db30152 (MRG022), identical to the prepared branch. The old branches are deleted.
Affects: W166.

## D315 · 2026-12-24 01:36 ET · Sean Brennan  (first last-moment demo approved; its merge request on hold)
"Approved" (T021: the longer outlines and zones of `script_demo_VD_lastMomentSwerve`, panels 10 to 13 and 15), then "HOLD on merge request". Claude posts no merge request for `claude/2026-12-23-first-demo-outline` until Sean says so. No reason given.
Affects: W165.

## D316 · 2026-12-24 01:45 ET · Sean Brennan  ← Q400, Q401, Q402, Q403 (clean-up before the evening's last merge)
Sean, 01:37: "Sean would like this last merge of the evening to clean out any remaining to-do items in this repo."
- Q400 A: the parked items stay parked: "if they are going onto a card, let's keep all on just one card as a holding area. But if they don't need to go onto a card, that's better for now since the card would be unorganized." So they stay in "Parked / Someday", with no card.
- Q401 A: finish lines for G5 and G6, in Claude's draft words (closes Q260 B).
- Q402 A: the two leftover worktrees of 2026-12-17 are removed.
- Q403 B: the README's look-ahead tuning GIF stays as it is, "with a Someday note to return back to tune the controller once the core chassis components are all finished ... we currently do not have any suspension dynamics and this will affect the normal forces and hence tire forces." Recorded as W176.
Affects: the work queue, G5, G6, W176.

## D317 · 2026-12-24 01:52 ET · Sean Brennan  ← Q404, Q358, Q405, Q406 (clean-up, second panel)
- Q404 A: Claude posts the merge request MRG023 after this clean-up (ends the hold of D315).
- Q358, another count: "The original four wheel model = 7 DOFs (LatVel, LongVel, YawRate, 4 tire speeds). Heave / roll / pitch are all captured by suspension behavior and so shouldn't be counted. Each suspension component added to a tire adds 2 DOF per tire (a tire's vertical position and velocity), 2*4 = 8 total DOFs to the current model. 7+8 = 15 total." Meaning, as Claude reads it: 15 counts states (7 speeds, and a position and a speed for each of 4 wheels). What the body's heave, roll and pitch follow from is Q407, asked when the work starts.
- Q405 A: the new demo-window parts of Templates_2026_12_22 are taken later, as parked work (W177).
- Q406 A: the naming request goes to Templates now (REQ_VDClass_W060).
Affects: MRG023, W156, W177, W060.

## D318 · 2026-12-27 21:33 ET · Sean Brennan (the suspension work starts with its animation; no Q)
Sean: "we want a simple animation of a spring damper that can be "attached" behind a wheel, with the ultimate goal that we can put these animations within the side, front, or rear views of our "stick figure" vehicles (either single-track or 4-wheel)".
- First a helper function "whose output is a set of points (2 columns)"; input the elongation relative to nominal, options for the nominal height, the coil width and the number of coils. Color and line width belong to the plotting tools that use it.
- Then one tire as the mass, base-excited: the road's height acts only at the tire's center, with "relatively smooth but somewhat random vertical inputs".
- "The damper can be added later (and we might neglect it entirely) after the spring animation is built out."
Affects: W178, W180, W155.

## D319 · 2026-12-27, answered between 21:38 and 22:06 ET · Sean Brennan  ← Q408 (A), Q409 (A), Q410 (A, in his words)
- Q408 A: the drawn spring has 3 coils and is 15 cm wide by default (half its nominal height).
- Q410: "the spring should be soft and matched to a 1.5 Hertz natural frequency with a damping ratio of about 0.45. And let's assume the unsprung mass, including all of the tire and hub assembly combined, is 20 kg."
- Q409 A: dependencies.json lists only the libraries the code uses, after a test install.
Affects: W178, W179, W180.

## D320 · 2026-12-28 07:31 ET · Sean Brennan  ← T022 ("Needs changes"), Q411 (answered in his own words)
"The animation is a good start. Now, let's switch up the mass formulation":
- "let's have the model explicitly follow a 1/4-car model type: the mass is a "box" held above the tire by the spring (and damper, not shown), and the mass of the box is 1/4 that of the sprung mass of the car which (assuming the 2013 Prius) is about 1225kg (context attached), making the 1/4-car mass weight about 306 kg."
- "Let's retune the spring and damper to again generate a 1.5Hz natural frequency, 0.45 damping ratio with this 306kg mass."
- "The tire is now considered rigid, and receives the road vertical profile as before: only through a single point of contact directly under its rotation point."
- "we will build soon a "family" of suspension models soon that check some of these assumptions - let's get the animation working first as this will be very useful to compare."
Source of the 1225 kg: a search summary Sean attached, itself an estimate (sprung 1215 to 1240 kg of 1380 kg curb; unsprung 38 to 42 kg per front corner, 32 to 40 kg per rear one; more of the sprung mass on the front). Toyota publishes no split.
Replaces the 20 kg mass of Q410 (D319). Claude's choice: the model, the demo and its explanation were renamed to say quarter-car (`fcn_VD_suspensionQuarterCarRigidTire`, `script_demo_VD_quarterCar`), since none had reached main.
Affects: W178, W180, W155, W037.

## D321 · 2026-12-28 08:03 ET · Sean Brennan  ← T022b, Q412 (answered in his own words)
- "Looks right." The quarter-car animation of commit a1224cf is approved (closes T022b, W178, W180).
- "Let's add panel 3 with more aggressive road profile; the goal is to ID situations where tire lifts off ground." It became panel 4, since the damper's looks come first. Claude's reading of "ID": the model finds the moments where the road would have to pull; it does not let the tire fly (W182).
- "let's now explicitly show the damper (aka the "shock") alongside the spring", from a helper function, in two styles: "a patch style: rectangle moving within another rectangle with the wider rectangle at top", and "a line style: a piston (drawn as a T shape) whose bottom is anchored to the tire, sliding up and down inside a 3-sided box". This replaces "we might neglect it entirely" (D318).
- "That shock's position should be another optional input and would consist of 3 locations": inside the spring, along its axis (default); right of the spring, the spring centered above the tire; spring and shock offset left and right, the pair centered above the tire.
- "Can first part of demo be used to show, via very short animations, the 2 drawing options? ... It will also help Sean decide on which default to use, for best appearance." The defaults are Q413 (style) and Q414 (position).
Affects: W181, W182, W155.

## D322 · 2026-12-28 08:40 ET · Sean Brennan  ← Q413 (A), Q414 (A)
"Sean likes the patch,inside as defaults. Very compact visually, and yet still clear enough. Plus, this is how most cars are built today anyway, so the realism is better also."
Affects: W181 (closed).

## D323 · 2026-12-28 08:48 ET · Sean Brennan  ← T023 (the lift-off panel)
- Panel 4: "the airborne segments are too small to see in panel 4 - the instances are quite short in time, which is OK, as it shows the user that this is happening, even if not quite visible."
- "Could we make panels 3 and 4 a bit shorter (the idea comes across very quickly), and add a panel 5 that has "extreme" airborne intervals, e.g. where the tire is visibly well above the road for a long period, that shows this more dramatically?"
- "we need to limit the range of travel both up and down. Attached are context that give a deviation range roughly 0.11 meters in the positive and negative directions (0.22m total)". Source: a search summary Sean attached: a replacement rear shock for the 2010 to 2015 Prius (KYB 349035), 0.385 m compressed and 0.606 m extended; Toyota publishes no wheel travel.
- Claude's choice: a second model (`fcn_VD_suspensionQuarterCarAirborne`) that flies, lands and has hard stops, beside the one that holds the tire down; panels 3 and 4 keep the first, where the spring stays inside the limits.
Affects: W182 (closed), W183, W155, W037.

## D324 · 2026-12-28 09:14 ET · Sean Brennan  ← T023b
"Looks right, go on": the jump panel, and the shorter panels 3 and 4, are approved (commit c20801a). Claude goes on with the spring and damper in the stick figure's side view.
Affects: W183 (closed), W184.

## D325 · 2026-12-28 09:33 ET · Sean Brennan (an image of the vehicle drawings for class; no Q)
"Can VDClass add an update to Demo 1 that shows, as the first panel, a side-by-side of all the stick-figure vehicle images? Sean is trying to get his students to use the helper functions here for vehicle plotting, and needs a single image that shows the different models next to each other. [...] If it makes sense to make a new demo (e.g. demo 0) that has this, outside of demo 1, that's fine too."
Claude's choice: a new demo, first in the menu (`script_demo_VD_vehicleDrawings`), so every other demo's number goes up by one; the image also goes into the README.
Affects: W185.

## D326 · 2026-12-28 09:53 ET · Sean Brennan  ← T024 (the whole car in panel 6)
- "panel 6 jumps ahead quite a bit and should not be in this demo. It's not a 1/4 car model being shown here [...] This is technically a half-car model, and those will be done (soon) and deserve their own demos, just not here."
- In its place, three panels "still within the 1/4 model framework":
  - "Include tire compressibility: Now, the suspension is 4th-order [...] Let's assume a value of 200 kN/m here (Prius tires are a bit "stiff"). For the damping, see attached context. Let's use a value of 0.04. For illustrating this behavior, let's introduce very sharp road features: square-edged potholes, triangular shapes, etc." The context is a search summary: vertical damping ratio 0.02 to 0.06.
  - Tire diameter: "This rolling through effect is usually ignored - and we'll ignore it hereafter - but it would be good to show that it exists, and that the model behavior with and without it is more/less the same at high speeds (15 m/s or more)."
  - "We'll include a pivot arm on the wheel's suspension, located in front of the wheel [...] The point of the pivot arm is to show that, including this arm does not significantly affect the vertical travel behavior". "Soon, after we finish the suspension work, we'll do a study that examines this suspension swing arm effect on vehicle behavior. That would be a good point to come back to the 1/2 car models".
- Measured by Claude: the arm changes wheel and body by less than 1 mm. The diameter hardly matters to the body at 15 m/s (4 mm on the demo's road), but the wheel still differs by 14 mm; the panel says both.
Affects: W184, W186, W155, W187.

## D327 · 2026-12-28 10:23 ET · Sean Brennan  ← T026
"For the last panel where the pivot arm is used, it's not clear that the pivot arm motion is being compared to the pure vertical motion. I think that's because a legend or annotation is missing on the bottom subplot. Otherwise, the animations look very good overall. And this edition, I think, would wrap up the edits on this demo." The legend is in; the quarter-car demo is approved with it.
Affects: W186 (closed).

## D328 · 2026-12-28 11:09 ET · Sean Brennan  ← T025
"Yes, use it": the vehicle-drawings image, and with it the first demo and the stick figure from the side, are approved. Claude runs the full suite and then posts the merge request (MRG024), so that students get them.
Affects: W184, W185 (closed), MRG024.

## D329 · 2026-12-28 11:35 ET · Sean Brennan  ← Q415 (A)
The shorter library list (W179) goes into the merge without a demo item: "A, but no need to do a demo of this. The student is waiting even now."
Affects: W179, MRG024.

## D330 · 2026-12-28 11:38 ET · Sean Brennan  (release VDClass_2026_12_28)
"I've merged it" (checked: MRG024 is main 2f08d8d, the same files as the tested branch), then "Please prep the release notes". Claude prepares VDClass_2026_12_28 (MRG025: notes and records only).
Affects: W179 (closed), W188.

## D331 · 2026-12-28 11:42 ET · Sean Brennan  ← Q416 (A)
"Yes, release now", then: "This is a one-time exception because a student is waiting." So VDClass_2026_12_28 is released although this repo is not on the current IVSG template (check of 11:39 AM: 879 failures, commit 89932c2, template v1.11). It covers this release only: no release is asked for again before the template check says PASS, or Sean gives a new yes for that release. Released 11:43 AM, main 4b4b859; checked: GitHub lists it as Latest.
Affects: W188 (closed), W189.

## D332 · 2026-12-28 22:36 ET · Sean Brennan  ← Q417 (A, in his words)
- 21:49: "Our next goal is to build out the suspension models more formally." So the suspension comes before the IVSG template.
- 22:36: "Our first goal is to improve the functionalization and usage generalization for the quarter car model. In particular, we're going to be needing the derivative calculation for the 2DOF and 4DOF forms so that, when we add suspension models to either the half-car form or the four-wheel form, we can reuse the same functions."
- "we need to generalize and externalize the fcn_INTERNAL_tireForce. [...] what we would typically want is the road profile to be a separate item, queried from an STH grid where the height term is stored based on the station-transverse coordinate of each tire. [...] the only real change to the model is to redefine the road's STH mesh that defines the road surface."
- "The goal is to get these done now, while the model is very simple and only affects one suspension, not 2 or 4 (or more, if we start doing multi-axle vehicles)."
Affects: W190 (new), W187 (waits for it), W189, W030 (road heights).

## D333 · 2026-12-28 23:24 ET · Sean Brennan  ← Q419 (A)
"A: all four": the road's heights are a rectangular grid in station-transverse coordinates whose lines may be unevenly spaced; height and friction each have their own grid; slopes are calculated from the heights; one function, `fcn_VD_roadSurface`, holds both layers. Before answering, Sean asked whether gentle grades and banks are captured by the ends of the slope alone; a test says yes (`claudeRun_W190_slopes.m`). The reasons: `Documentation_VDClass_RoadSurface.md`, "Review now".
Also from 22:48: "come up with a clear visualizer so that we can generate road surfaces that represent a range of situations and that can serve as test cases for this study."
Affects: W190, W030 (its heights and normals are built with it).

## D334 · 2026-12-29 00:07 ET · Sean Brennan  ← T027
"Yes, use them": the eight test roads and the four views of `fcn_VD_plotRoadSurface` are approved. Claude builds their menu demo (T028), which the merge needs (D269).
Affects: W190.

## D335 · 2026-12-29 14:10 ET · Sean Brennan  ← T028
"Approve the demo": the menu demo "Roads with shape" (`script_demo_VD_roadSurfaces`) is approved, so the road height grid, the test roads and the visualizer have their demo item (D269).
Affects: W190.

## D336 · 2026-12-29, shortly after 14:11 ET · Sean Brennan  ← Q418 (A, with an addition)
"A, but this leads to a question: can the quarter-car model also be parameterized to use the shared "forces" function also? This would allow the user to see more clearly, in a very simple case, how the "body equation" is very simple for the point-mass case that represents the quarter-car model."
So: suspension force, tire force, road contact and wheel motion are shared functions for any number of wheels; each model writes its own body equation; and the quarter-car calls the same functions, with its body equation in plain sight.
Affects: W190, W187.

## D337 · 2026-12-29, same time as D336 · Sean Brennan  ← Q420 (A)
"(A) Smoothed road": one contact point per tire, on a road that a tire-sized circle has rolled over once, when the road is made.
Affects: W190.

## D338 · 2026-12-29 17:12 ET · Sean Brennan  ← Q422 (A, with a change)
"Yes, let's try to speed it up. And a possible suggestion is to use a 1 millisecond [time step] because that might allow consistency between both the two dof and four dof models."
So: the quarter-cars are made faster, and both take steps of 1 ms inside. Tested first (`claudeRun_W190_oneMs1..3.m`): 1 ms is enough for both, once the 2-state car's solver uses the road's height instead of its speed. Exception kept by Claude: the quarter-car demo's runs stay at 0.25 ms, since they compare one contact point on square edges, and its approved panels then show the same numbers.
Affects: W190, W187.

## D339 · 2026-12-29 17:41 ET · Sean Brennan  ← Q421
"Yes, new panel": the smoothed road is shown in a new last panel of the quarter-car demo (panel 9), a pothole at 20 m/s with the tire contacts compared. Its approval is T029.
Affects: W190.

## D340 · 2026-12-29 18:17 ET · Sean Brennan  ← T029
"Approve panel 9": the quarter-car demo's panel 9 is approved, so the smoothed road and the quarter-cars' 1 ms step have their demo item (D269).
Affects: W190.

## D341 · 2026-12-29, between 19:44 and 19:51 ET · Sean Brennan  ← Q423 (B), Q424 (B)
- Q423: "B, because the half car model is wrong in acceleration and braking without including the pivot arm effects, and that work needs to wait until after the suspension behavior is working at steady speeds for both 1/2 car models (pitch and roll) and for the 4-wheel suspension model (the 15 dof model)".
- Q424: "No braking. For 4: Please include waves that are L, 1.5L, 2L, and 2.5L to show the in-sync and out-of-sync behaviors clearly and to show they repeat. Please add 5: show that if pitch inertia equals m*a*b where m is mass, a is distance from C.G. to front axle and b is distance from C.G. to rear axle, that this isolates the front response from the rear response - this can be shown by comparing to a pitch inertia of 2*m*a*b as that should show that front wheel suspension motion causes a rear axle vertical reaction while front is reacting."
- So the order is: pitch half-car, roll half-car (W191, new), four-wheel car at steady speed, then braking, accelerating and the pivot arms.
- Claude's reading of the waves, to be confirmed (Q425): 1, 1.5, 2 and 2.5 waves in one wheelbase. Wave lengths of 1.5 L and 2.5 L are neither in step nor out of step, and wave lengths above 2 L never repeat.
Affects: W187, W191, W156, W157.

## D342 · 2026-12-29 21:14, 21:53 and 22:12 ET · Sean Brennan  ← T030 (needs changes), Q425 (A), Q426 (by notes in the chat)
Q425: "(A) Waves per wheelbase": panel 4 keeps 1, 1.5, 2 and 2.5 waves between the wheels. The half-car's demo is not approved yet; Sean's notes on it, in short quotes:
- Which model: "Unclear even in Panel 1 whether the 2DOF or 4DOF model is being used. This should be stated very clearly."
- Pace: "The simulations are way too slow. Even speeding the animations up by 4x, they still do not come close to realtime". Things to highlight get their own short interval, with "zoom or an attention box around the area that should be the focus".
- Panel 3: "have a 3rd subplot showing the forces. Sean suspects that the forces will increase, with increasing speed"; "instead of plotting by time, please plot by station".
- Panel 4: four rows, the animation at left, pitch and heave in one plot at right; "The plots should be static except with the current points"; "at least 5 'waves'", "preferably in real time".
- Panel 5: "compare mass*a*b with 2*mass*a*b and 0.5*mass*a*b all on the same plot"; "Is it possible to overlay all 3?"
- Panel 6: "should only be mass*a*b versus purely separate quarter-car models. They will be almost the same, and that's the point." Measured pitch inertias of production vehicles, which another repo collects, show "a very clear and rather tight normal distribution about m*a*b"; "We may end up adding that detail, later" (W192).
- New panel 7 with the main points.
- Colors (22:12): "Green usually implies good [...] mass times A times B should be green. [...] The other colors can be variants on red, such as purple and bright red."
Claude's choices on the way: panel 4's car has its center of mass midway between the wheels, since the Prius' own keeps 0.8 cm of heave at half waves; panel 3 has no drawn cars any more, to give the three plots room.
Affects: W187, W191, W192 (new).

## D343 · 2026-12-29 22:27 ET · Sean Brennan  ← T030b
"Approve the demo": the reworked half-car demo (commit 45d2b1f) is approved, so the half-car that pitches, and the demo player's real-time panels, have their demo item (D269).
Affects: W187, W191.

## D344 · 2026-12-29, between 22:29 and 22:38 ET · Sean Brennan  ← Q427 (A), Q428 (A)
- Q427: "(A) Yes, off by default": the half-car that rolls gets an anti-roll bar as an option, one number, 0 unless given.
- Q428: "(A) Yes, build them": its demo has the six panels outlined: the model from the rear, a bump under the right wheel, bumps on both, alternating and one side, three roll inertias, the anti-roll bar, the main points.
Affects: W191, W156.

## D345 · 2026-12-29 23:27 ET · Sean Brennan  ← T031
"Approve the demo": the demo of the half-car that rolls (commit 00c354a) is approved, so that model, its anti-roll bar and the vehicle drawn from the rear have their demo item (D269).
Affects: W191, W156.

## D346 · 2026-12-30, by 09:44 ET · Sean Brennan  ← Q429 (B); Q407 is still open ("See comments in chat interface")
"B, with following:
1. Model with its motions
2. Bump at lower speeds on right side, showing suspension deflection on front, then rear, and associated body motion
3. Road patterns that isolate body motion in particular ways (pure heave, pure roll, pure pitch, etc.)
4. Rough ground from road grid, showing all tires activating together and causing body motion.
5. Steering inputs on flat road causing roll motion (have "camera" follow front view of car, so that steering of wheels is clearly visible). Steering inputs should be constant right for a segment, then constant left, then sine wave that excites roll dynamics at increasing amplitude - test is to see if we can get wheel lift due to steering reversal."
What follows, as Claude reads it: panel 5 needs steering and the tires' side forces, so the four-wheel suspension is joined to dt7dof's steering and tires now, not in a later part. This changes D341 for cornering; braking and accelerating still wait.
Affects: W156, W191.

## D347 · 2026-12-30 10:04 ET · Sean Brennan  ← Q407 (answered in his own words: B)
Sean's list of states for the four-wheel car: lateral, longitudinal and yaw velocity; 4 wheel speeds; tires 1 and 2 "compression velocity", tires 3 and 4 "suspension velocity"; 4 "tire mass position"; roll, pitch and z of the body, each with its velocity; "suspension velocities and positions at top of suspension are derivable from body states"; and from integration lateral and longitudinal position and yaw angle.
- "So Sean counts 24 states or degrees of freedom, 12 of these are from the rigid mass motion of the body [...], 4 are from tire velocities, and 8 are from the 4 suspensions' tire z displacements and velocities. Sean may have made a mistake, so please comment on this Claude. As well, free body diagrams of each suspension, and of the body, might help disambiguate."
- "These details would be good to have in a markdown documentation page about this model / demo. Let's record details there, which is better than in the chat."
Claude: 24 is right (states; 14 degrees of freedom); items 8 to 11 are all the wheels' own vertical velocity. The page: `Documents/Documentation_VDClass_FourWheelSuspension.md`. This replaces the count of 15 (D317).
Affects: W156.

## D348 · 2026-12-30, 10:22 and 10:32 ET · Sean Brennan  ← Q430 (A), Q431 (a question about the words)
- Q430: "A, and we should update the quarter and half-car simulations to match. As well, hop frequency of revised model more closely matches expectations". His source is a search summary: 10 to 16 Hz for a passenger car's wheel, most 11 to 14; unsprung mass 30 to 45 kg per corner. With 39 kg this model's wheels hop at 12 Hz (W193).
- Q431: "Sean's usage is as follows: the degrees of freedom correspond to the dimension of the state space, which in turn is equal to the size of the vector that is used in the Runga Kutta solver. [...] Sean has to teach students about differential equations, so prefers the state-space definition, and perhaps "order" is better to use than "degrees of freedom" to clarify? Can Claude weigh in on the convention used by Claude?" Claude's answer: `Documents/Documentation_VDClass_FourWheelSuspension.md`, section 1.1; the name is asked again as Q432.
- On the free body diagrams: the tire's damping "is missing. It's small, but it is still there (not zero)"; the diagram with the wheels attached is "confusing because the wheel mass is not associated with the body mass"; "The free body diagram of the tire's rotation is also missing." Redrawn.
- "perhaps we should restart after we clarify the documentation on states versus degrees of freedom, and once we have the free body diagrams and equations of motion clearly documented."
Affects: W156, W193 (new), W187, W191, W190.

## D349 · 2026-12-30 10:50 ET · Sean Brennan  ← Q432 (A)
"A: dt14dof": the four-wheel car on its suspension is `dt14dof`. Names keep counting degrees of freedom, and every text that names a model also gives its order (here 21, or 24 with the place on the map).
Affects: W156.

## D350 · 2026-12-30 10:52 ET · Sean Brennan (a correction; no Q)
On section 3 of the dt14dof page: "These do not match the body-fixed equation form in the st2dof, for example, which account for the non-Newtonian frame. Sean isn't seeing the non-Newtonian corrections in section 3." The terms `- r V` and `+ r U` are now written out there, in all four rows that need them, and checked against a derivation in the fixed map frame (section 3.1).
Affects: W156.

## D351 · 2026-12-30 14:57 ET · Sean Brennan  ← T033 ("Needs changes"; answers Q433, Q434)
- Panel 5: "the steering is hard to see. Perhaps we should exaggerate the steering a bit to make the angle more obvious in both the front view and top view? (maybe 2 times?) Sean had to watch several times to notice the angles." Done: 6 times in both views (it was 3 from above and true size from the front), also in panel 6; from the front a steered wheel now shows its rim.
- Panel 7, item 1: "24 with place on the map" is "not very clear. Please be more explicit, such as '24th order if including integration of from body-fixed velocities to global position coordinates.'" Item 4: "if CG is artificially raised, wheel lift can occur in this model."
- "Conclusions should not talk about 'what is missing' [...] demos - especially conclusions - should emphasize what they actually show, and avoid discussion of items that are not shown." (L042)
- Two of Claude's statements were wrong or unsupported: "a real car leans less" ("may not be true, for example if roll axis is lower than this one due to poor suspension setup") and "braking and accelerating wait for the arms too" ("this model can brake and accelerate, but we just didn't examine this here because arms add a different output effect that is studied later"). Corrected in the demo, its explanation, the model's page and the headers of two functions.
Affects: W156, L042.

## D352 · 2026-12-30 16:32 ET · Sean Brennan  ← Q435 (A)
"A: Take out all three": the last panels of the two half-car demos lose the sentences about things their panels do not show (damage; each suspension designed as a quarter-car; what an anti-roll bar is for in a corner). Sean sees both panels again before a merge (T032, T034).
Affects: W187, W191, L042.

## D353 · 2026-12-30 22:15 ET · Sean Brennan  ← T033b
"Approve the demo": the four-wheel car's demo, `script_demo_VD_dt14dofSuspension`, with the changes of D351, is approved. It covers dt14dof in MATLAB. Claude goes on with the same model in Simulink (L032), which gets a demo item of its own (T035).
Affects: W156.

## D354 · 2026-12-31 07:24 ET · Sean Brennan  ← T035
"Approve the demo": the four-wheel car in MATLAB and in Simulink, panels 7 and 10 of `script_demo_VD_rk4VsSimulink`, is approved. It covers dt14dof in Simulink; W156 has no demo item left.
Affects: W156.

## D355 · 2026-12-31 about 07:25 ET · Sean Brennan  ← Q436 (A), Q437 (A)
"Take both out" and "Take it out": three more sentences about things their panels do not show are gone: roll demo, panel 5; pitch demo, panel 6; MATLAB and Simulink demo, last panel.
Affects: L042.

## D356 · 2026-12-31 about 07:44 ET · Sean Brennan  ← T032
- "A": the pitch demo with the 39 kg wheels is approved.
- A later demo with dt14dof (W194): "striking a series of bumps - washboards, for example - at increasingly higher speeds results in less heave, higher instantaneous forces, and yet less maneuverability. Sean's guess is that more steering would be required for a turning maneuver atop washboarding at very high speeds because of the greatly increased amount of time that the tire is airborne. We could add this as an item to appear at the end of the 'Road shape and friction' list [...] This is not urgent, and something that can be done easily unattended, so let's wait to do this additional demo."
- The menu (W195): "for the demo list, we may want to have a scrollable panel due to the growing number of demos. We might also add this suggestion to Template."
- Demo numbers (L043): "when asking Sean to check demos, it would help to also list the demo number on the main demo list since Sean usually has this demo menu open."
Affects: W193, W194, W195.

## D357 · 2026-12-31 about 07:44 ET · Sean Brennan  ← T034
- "A": the roll demo is approved.
- An anti-roll bar demo (W196): "Now that we have the 14dof model, this would be a good time to make that roll-bar specific demo. We can then move this material in Panel 5 of the halfCarRoll into that new demo, for consistency. That way, the halfCarRoll demo contains the same model components throughout, without one panel effectively adding something suddenly."
Affects: W191, W196.

## D358 · 2026-12-31 about 08:20 ET · Sean Brennan  ← Q438 (A), Q439 (A)
- The anti-roll bar demo has six panels: what the bar is; a steady turn with no, half and full bar; steering from side to side; a bar only in front against only at the rear; the bump under one side; the main points.
- The scrolling menu: Claude builds it here first; once Sean approves it, the request goes to Templates with working code (this is the yes that L040 asks for).
Affects: W195, W196.

## D359 · 2026-12-31 09:42 ET · Sean Brennan
"Let's add the roll axis demo as a W item that would be done after we finish the swing arm work in the pitch direction to allow for anti-squat, anti-dive, and anti-pitch behavior." Said after Claude's 9:38 AM thoughts: a demo of its own, not a panel of the anti-roll bar demo.
Affects: W157 (first), W197 (after it).

## D360 · 2026-12-31 11:09 ET · Sean Brennan
"If Claude is okay with it, let's try to push all the demo item fixes into one review sequence. If yes, please go ahead and fix the demo scrolling issue now. And if Claude is comfortable with it, go ahead and mock up the anti-pitch, anti-dive, anti-squat demo, and then roll axis demo. Sean can review the mock ups before build." Claude: yes to both. The review page is `Documents/Documentation_VDClass_Review_SuspensionDemos.md`; neither demo is built before Sean's review.
Affects: W195, W196, W157, W197.

## D361 · 2026-12-31 11:34 ET · Sean Brennan  ← T039, Q440 (A)
On the arms mock-up: "keeping the anti-dive behavior that we're trying to illustrate as the green example and the 50% and 0% cases as other colors, perhaps orange and red respectively. Green generally indicates a good result. Red indicates bad". Also:
- Each panel's text starts with its topic ("1. Anti-dive: ...").
- The design lines are shown, "even perhaps as additional steps". Braking 2/3 front, 1/3 rear: "pretty typical for this type of design work". Four-wheel drive 50% front, 50% rear.
- Later panels: independent against solid axle, and the anti-squat lines of front, four-wheel and rear drive (this answers Q440 with yes). Many panels are expected: "moving from simple analysis to more complex analysis as the panels progress".
- 11:35: rear braking was already in the anti-pitch panel, which Sean had not seen when asking for it.
Affects: W157; the topic first also W197.

## D362 · 2026-12-31 11:40 ET · Sean Brennan  ← Q443 (A)
- Claude may list the lesson folder names in VDCore's `Documents` folder and read the lecture slides on anti-dive and anti-squat, read only. Read: lessons 34, 35, 36.
- 11:42, the short arm: "perhaps can be saved at the very end and initial analysis might indicate that short arms are better, but one thing that comes out from the Dynamics is that it significantly changes the Hop frequency and that might be very undesirable. It's an interesting case that Sean really hasn't been able to show in the lectures, but that can be pointed out perhaps in the simulation if that result falls out of the work here." It falls out for a solid axle that winds up its drive shaft, hardly for half-shafts (one-wheel model, assumed shaft stiffness).
Affects: W157.

## D363 · 2026-12-31 21:04 ET · Sean Brennan  ← T039b
"please separate the suspension demos related to pitch from those related to roll into two different documentation md files. It's difficult to review both from within the same file. Further, there should be one documentation md file for each demo, so two are needed anyway." Claude: the pages take the names of demo explanations (D114) from the start, `Documentation_VDClass_DemoExplanation_SuspensionPitch.md` and `..._SuspensionRollAxis.md`, so a mock-up's page becomes its demo's explanation.
Affects: W157, W197; the review page of D360.

## D364 · 2026-12-31 22:08 ET · Sean Brennan  ← T039b, Q444 (one demo), Q446 (A)
Comments on the pitch mock-up, panel by panel; the whole list with what was done is section 3 of `Documents/Documentation_VDClass_DemoExplanation_SuspensionPitch.md`. Those that hold for later work too:
- The demo's name: "something like how the suspension swing arm pivot affects pitch behavior. That way, each of the numbered sections can refer to braking or acceleration clearly". Claude reads this as one demo (Q444 B).
- "The wording of braking should always be called braking, and the wording of acceleration should be called acceleration. Let's not mix terms here". Front-wheel, rear-wheel, four-wheel drive by their common names. "Springs compress or elongate but they don't squash."
- Every term and symbol is defined before it is used; every axis is labeled; a small remainder (the tires' compression) is shown and named, not left to the reader.
- "it's likely we'll need to do a few more rounds of review".
- In-wheel motors and motors that brake through the drive shafts: "Perhaps a 'someday' item?" (W199).
Affects: W157, W199; the wording also W197.

## D365 · 2026-12-31 22:20 ET · Sean Brennan
"a demo appears to be missing demonstrating the functions used for parking-lot maneuvering. These are the ones that were in the Parking subfolder. We'll need to add these - another repo now needs them [...] Most likely, that demo should be in the steering controller example series as it's a type of low-speed steering control. We'll do this after we finish the pitch and roll suspension arm demos."
Affects: W198, after W157 and W197; W039 (the parking code was meant to move to a maneuver repo that does not exist yet).

## D366 · 2026-12-31 23:57 to 2027-01-01 00:07 ET · Sean Brennan  ← T039c
- On panel 11 of the third mock-up (23:57): "The middle plot seems to imply an anti-squat setup, but the right plot seems to imply an anti-pitch setup. Both cannot be true at the same time, yet there's one set of plots."
- On splitting it into 11a, the anti-squat car alone, 11b, the anti-pitch car alone, and 11c, both together, with the same colors as the other panels (00:00): "Yes, that would help and is a good idea for a fix."
- "Done reviewing, go ahead with the fourth version. Let's move this one into the demo library so Sean can see how it plays. It's pretty close to final version now, so expecting any further tweaks to be minor." (00:07)
- Q441, not answered by Sean: built on Claude's recommendation, A, the arms given as each axle's pivot place. Sean can still change it before a release.
Affects: W157, T039d.

## D367 · 2027-01-01 01:12 and 01:26 ET · Sean Brennan  ← T039e
"Approve the demo" (clicked, 01:26): the swing-arm pitch demo, `script_demo_VD_swingArmPitch`, with each sequence played once (L044).
On the other suspension demos (01:12): "please fix 12 and 14 now. For demos 11 and 13, Sean sees the repeats (5x). These can be reduced to 3x - some repetition here is fine. On Demo 11, Panel 3, please reduce the wait on this - it seems like forever." Done in commit `ead95c3`.
Affects: W157 (next: the arms in Simulink, then W197), L044.

## D368 · 2027-01-01 01:54 ET · Sean Brennan  ← Q447
How the demos show the swing arms in Simulink: "Add one panel" (A, clicked): in the MATLAB and Simulink demo, `script_demo_VD_rk4VsSimulink`, the car braking without and with arms.
Affects: W157, T041.

## D369 · 2027-01-01 02:26 ET · Sean Brennan  ← T041
"Approve the panel" (clicked): panel 8 of the MATLAB and Simulink demo, dt14dof braking without and with swing arms.
Affects: W157, which is done.

## D370 · 2027-01-01 02:51 ET · Sean Brennan  ← T036, T037, T038, T040b
"Demos 12 and 14 look good. Scrolling menu bar works fine. SuspensionRollAxis mock up looks good. Let's build it."
Meaning: the roll demo (T037), the anti-roll bar demo (T036) and the scrolling menu (T038) are approved; the menu's request to Templates goes out (Q439 A); the roll axis is built (W197).
Affects: W195, W196, W197.

## D371 · 2027-01-01 03:10 ET · Sean Brennan  ← T042
"Approve the roll axis demo": `script_demo_VD_rollAxis`. The roll axis in Demo 4 (panel 8, step 2), the other half of T042, was not named, so it stays open as T042b.
Affects: W197.

## D372 · 2027-01-01 03:13 ET · Sean Brennan  ← T042b
"Approve step 2 of Demo 4's panel 8. T042b is Pass." The roll axis in MATLAB and Simulink, `script_demo_VD_rk4VsSimulink`.
Affects: W197, which is done; the merge of the suspension work.

## D373 · 2027-01-01 03:30 ET · Sean Brennan
"Please continue Template work in unattended mode. Most of this seems like Claude-only material."
Claude's reading: W189 comes before the parking demo (W198). Alone, Claude fixes what breaks no one's calls: the layout of functions and test scripts, and the form of the demos. New names of functions, scripts or models people call are only listed for Sean, not made; neither are merges, releases, deletions or requests to other repos.
Affects: W189, W198.

## D374 · 2027-01-01 04:25 ET · Sean Brennan (Q448 A)
Rename only 14 of the 57 file names that do not fit the template. The S-functions (6), the `script_test_mdl_` scripts (21) and the `script_compare_` scripts (16) keep their names, each file with an approved exception in `Documents/Claude/style_exceptions.md`.
Affects: W189.

## D375 · 2027-01-01 04:27 ET · Sean Brennan
"Sean likes Claude's suggestion in note 1 to move script_test_dt7dofModel(etc) into either demos or test cases. The reason for keeping them separate was the lack of demos that showed the 7dof model behavior in closed loop, so if that's shown somehow, the scripts are no longer needed (which pushes these toward appearing in demos, which Sean is realizing while typing this)."
Claude's check: seven demos show dt7dof steered in closed loop (trackOneSetting, tuneLookAhead, steeringControllerWithDynamics, brakeAndSwerve, workZoneGravel, osmRouteDrive, rk4VsSimulink), three of them with the speed controlled too. None shows the speed controller alone. The three scripts are removed; two live on as checked cases in `script_test_fcn_VD_dt7dofModelForController`; the third was the same drive as `script_test_mdl_VD_dt7dofModelPathFollowing`. What is missing in the demos is Q451.
Affects: W189.

## D376 · 2027-01-01 10:09 ET · Sean Brennan (Q449 A)
The explanation pages and their pictures are named after the demo, as the template wants: `Documentation_VD_DemoExplanation_<topic>.md`, `Images/DemoExplanation_<topic>_<what>`, `<topic>` exactly as in the script's name.
Affects: W189; changes the name pattern of D114.

## D377 · 2027-01-01 10:09 ET · Sean Brennan (Q450 A)
The one list of demos stays in `fcn_VD_demoRunExample`, with a written exception. Claude's note: the template check honors exceptions to MUST rules only, and this is one of its release checks, so the exception cannot be entered there yet; that needs a request to the kit, which needs Sean's yes (L040).
Affects: W189.

## D378 · 2027-01-01 10:09 ET · Sean Brennan (Q451 A, and more)
"A, but a full demo. For example, it's unclear how to blend the kinematic and dynamic models at very low speed to avoid the singularity. When the speed is equal to zero, this blending can occur at very low speeds. For example below 2 m per second. The blending should smoothly transition the ode models to the kinematic model"
Claude's reading: a full demo of speed control, from standstill up, and with it a way to run the dynamic models down to zero speed: below about 2 m/s the rates of the dynamic model go over smoothly into those of the kinematic model. Mock-up first.
Affects: W200.

## D379 · 2027-01-01 11:55 ET · Sean Brennan (Q452 A)
The blending at low speed (kinematic below 1 m/s, dynamic above 2 m/s, a smooth mix between) is a new option of the solver of st5dof and dt7dof, off by default: runs without it give the same numbers as before.
Affects: W200.

## D380 · 2027-01-01 11:55 ET · Sean Brennan (Q453 A)
One demo for both topics, in this order: 1 why the models fail near zero speed; 2 the kinematic and dynamic models side by side; 3 the blending; 4 from rest to 25 m/s and back to rest; 5 the speed controllers compared; 6 main points. A mock-up of every panel first.
Affects: W200.

## D381 · 2027-01-01 11:55 ET · Sean Brennan (Q454)
"To keep the idea of one fact, one place, let's move the list for consistency with template. Otherwise, this is the only repo not following the template demo format."
The one list of demos is `demoList` in `script_demo_VD.m`; `fcn_VD_demoRunExample` reads it there. Supersedes D377; no request goes to the kit.
Affects: W189.

## D382 · 2027-01-01 14:43 ET · Sean Brennan
"Can Claude set up a test simulation that follows the paper so that we can evaluate whether to follow the paper, rather than the blending, in handling low speed dynamics? Let's wait before adding this to a demo until we test and prove it out." Time steps: "generally the simulation samples each period of the natural frequency at least 10 times."
Until Sean has chosen (Q456), the blending option (D379) is not built.
Affects: W200, W202.

## D383 · 2027-01-01 15:45 ET · Sean Brennan (Q456 A)
"Go with the adapted version, as a solver option. As well, the notes and verification steps as noted above are very useful and should be included in the documentation of both the demo markdown file and the readme for the repo."
The option is `TireSlipStates` of st5dof and dt7dof, off by default. Supersedes D379 (the blending), which is not built.
Affects: W200, W202.

## D384 · 2027-01-01 16:34 ET · Sean Brennan (Q457 A, Q458 A)
"Build the demo as shown, with the 0.5 s time constant"
The seven panels of the second mock-up, panel 6 (wheels that spin on ice) included.
Affects: W200.

## D385 · 2027-01-01 19:58 ET · Sean Brennan (T043 A)
"A: Approve the demo"
The speed control demo, `script_demo_VD_speedControl`, is approved. It shows the solver option `TireSlipStates`, so W202 has its demo check-off too (D269).
Affects: W200, W202.

## D386 · 2027-01-01 20:23 ET · Sean Brennan (T044 A)
"Demos 3 and 13 look good with the new player. Demo 3 zooms out well with all the dof variants."
The newer demo player (`fcn_VD_demoPanels`, as in template v1.11) is approved for all demos.
Affects: W189.

## D387 · 2027-01-01 21:31 ET · Sean Brennan (T045 A; Q442, Q445, Q459 to Q462)
- T045, the form of the last-chance demo (panel numbers, units in square brackets): "Looks good. Let's use it for all."
- Q442 A, the menu's keyboard: the number, then Enter. "And if this is a change to the Template, please message Template about this. Sean will be restarting that agent soon and it would be good to have all the changes in at once." Claude kept one digit at once for menus of up to 9 demos.
- Q445 A: Claude may read lesson 37's lecture slides, read only, to check the roll axis demo.
- Q459 A: the old review page of the suspension demos, its 20 pictures and `DemoExplanation_halfCarRoll_bar.png` are removed from the repo; they stay in git (last in commit 96f9db4).
- Q460 A: the two speed planner demonstrations become one menu demo, a mock-up first; Gao's figures become a case in the speed planner's test script.
- Q461 A: Demo 5 gets a few panels, the last of which opens the parameter window; Sean sees it before a merge.
- Q462 A: the parking demo (W198) comes before the next release; the three old parking scripts go into it.
- Q463 A (21:32): the demo player's four additions also go to Templates (W206).
- 21:32: "Sean wants to finish up this repo's work quickly. For items that can be run in the background, please do so."
- 21:39: "For the demo mock-ups, please do these first. Please include the mock up the washboard demo also. The goal is to have the next release represent everything as done, with no pending items." So the washboard demo (W194) is in the next release too.
Affects: W189, W194, W195, W197, W198, W203 to W206.

## D388 · 2027-01-01 22:28 ET · Sean Brennan (Q464 A, Q465 A, Q466; on the parking mock-up)
- Q465: the demo checks the area swept by the car's outline against the objects around it. "the method of Demo 34 probably won't work very well because the orientation is changing a lot for the parked vehicle ... So swept-area tests are a good approach."
- Q466: "Most vehicles can steer up to about 25 degrees of road wheel angle. The planned radii were kept at 20 degrees because, to track a trajectory, the steering system cannot be up against a limit stop. So the 5 degrees of 'extra' were to allow for trajectory tracking"; worth saying in the page, perhaps in the panels.
- Panel 5: "assuming no backing up"; more steps show what backing up on the approach or on the exit reaches. Panel 6: animated, for 90, 60 and 45 degrees, the swept area in purple, the closest distance labeled, beside the plot as it appears. A new panel before the last: the same maneuvers at a low-speed intersection, "for example, a T-intersection ... all the possible trajectories through the intersection as planned using this tool".
- Backing up: an optional input of the existing function allows negative approach or exit distances. "The existing function was written, intentionally, to allow backing up if needed. It was just protected (in an 'if' statement ...) to avoid confusing students".
Claude builds the demo with these changes, without a second mock-up, since most of them are animations.
Affects: W198, B023.

## D389 · 2027-01-01 22:30 ET · Sean Brennan (Q474 A)
"W205 - mock up looks great. Let's build it"
Demo 5 as its mock-up shows it, with the recommended answers to Q467, Q468 and Q469.
Affects: W205.

## D390 · 2027-01-01 22:32 ET · Sean Brennan (Q475 A)
"Mock-up: planning a safe speed (W204) ... Looks good. Let's build it."
The speed planner demo as its mock-up shows it, with the recommended answers to Q470, Q471 and Q472: the function's wrong braking place (B024) is corrected first.
Affects: W204, B024.

## D391 · 2027-01-01 22:41 ET · Sean Brennan (Q476 A, Q477 A, Q478 A; on the washboard mock-up)
- The suspension model gets the tire relaxation option first; waves of 2 cm up and down on gravel; panel 6 stays.
- "For panel naming, suggest leading each panel with a focus question", such as "What's a good strategy to drive on gravel roads with washboards? Let's define the problem here."
- Panel 4 "should clearly show a curved road underneath both vehicles, to illustrate that the cars must steer to stay on road."
- Panel 6 "seems to imply the vehicle is oversteer ... This situation is not typical of passenger vehicles, so please confirm!"
- 22:43, on the trial where the car slid off: "Sean's experience (quite a lot) with driving on washboards is that this is a very common problem and indeed limits the speed. Tires seem to loose steering capability in real life, when on washboards."
A second mock-up follows, since the turn panels get new numbers.
Affects: W194.

## D392 · 2027-01-01 22:55 ET · Sean Brennan (T049 A)
"Approve it", to the question whether the parking demo is approved after playing it.
The approval covers the demo and what it shows of the parking functions, backing up included (D269). The three old parking scripts are removed, as agreed (Q462 A); they stay in git (last in commit bb82082).
Affects: W198, B023.

## D393 · 2027-01-01 23:01 ET · Sean Brennan (T047 A)
"Approve Demo 27"
The speed planner demo is approved, and with it the corrected braking place (B024; D269). The three older speed planner scripts are removed, as agreed (Q460 A); they stay in git (last in commit d20da26).
Affects: W204, B024.

## D394 · 2027-01-01 23:05 ET · Sean Brennan (T048b A)
"Approve Demo 5"
The vehicle's parameters in panels, and the button that opens the window, are approved.
Affects: W205, B025.

## D395 · 2027-01-01 23:07 ET · Sean Brennan (T046 A)
"T046 approved, typing the demo number works fine"
The demo menu takes a number of two digits, then Enter.
Affects: W195, W203.

## D396 · 2027-01-01 23:21 ET · Sean Brennan (Q479 A, Q480 A)
"Build it": the washboard demo as its second mock-up shows it, with the four tires equally stiff up and down.
Affects: W194.

## D397 · 2027-01-01 23:28 ET · Sean Brennan (Q481 A)
"Yes, keep as ideas": the someday items stay in the queue when the release goes out. Claude had named with them: the MATLAB options that Simulink lacks, W037 (more vehicle parameters), W192 (measured pitch inertias) and T008 (a look at the tire anchor plots). The release request lists them under "Still open".
Affects: the next release.

## D398 · 2027-01-01 23:29 ET · Sean Brennan (Q482 A)
"Sean agrees. This should be moved to Archive": the old UDP friction code, `fcn_VD_udpReceiveFriction` with its stand-in test, its two S-functions and the wrapper for its old name. Two style exceptions go with them.
Affects: the next release.

## D399 · 2027-01-01 23:32 ET · Sean Brennan (T008 A)
"T008 approved, tire curves look fine." The differences look like real differences between models; the moment panel's scale is useful; of the thin gray lines at 0.0745 rad: "Mostly yes. They are a bit distracting, but overall are more helpful than distracting." They stay.
Affects: `Documents/Documentation_VDClass_TireAnchors.md`, goal G3.

## D400 · 2027-01-01 23:46 ET · Sean Brennan (Q483 C)
"After the release": the panel with NHTSA's measured pitch inertias in the half-car pitch demo (W192). Claude suggested correcting the Prius' pitch and yaw inertias, both low beside those data, at the same time (W208).
Affects: W192, W208; the release after the next one.

## D401 · 2027-01-02 00:05 ET · Sean Brennan (Q484 A)
"Remove them": the mock-up pages of the parking, speed control, speed planner and vehicle parameter demos with their 25 pictures, the look list of 2026-12-21 (`..._Review_Cards1and2.md`) and the unused `DemoExplanation_halfCarPitch_bump.png`. Last in commit 3c8676a. The washboard's page and 7 pictures follow once that demo is approved.
Affects: the next release.
