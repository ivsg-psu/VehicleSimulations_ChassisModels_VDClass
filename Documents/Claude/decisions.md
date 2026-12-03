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
