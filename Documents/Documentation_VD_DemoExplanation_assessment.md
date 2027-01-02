# Demo: assessment, judging one run with six pass/fail tests

*`DemoScripts/script_demo_VD_assessment.m` (menu: "Assessment: lateral error, arrival-time error, steering limits, pass/fail windows"); it shows `fcn_VD_errorAssessment`, `fcn_VD_inputAssessment` and `fcn_VD_driverAssessment`, whose headers give every option. A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design.*

**Status:** DRAFT, 2026-12-17, Sean Brennan (drafted with Claude, W109). Rewritten for the panel form of the demo (Templates v1.6): the panels below are the figure's panels.

## Review now
- **(Claude to user)** In the panel form each test gets the whole plot area (it had a quarter of the figure before), and the story lines wrap (D158). Nothing to decide.

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_assessment
```
To open it at a panel, for example all six tests at once:
```matlab
demoStartPanel = 6; script_demo_VD_assessment
```
The buttons along the bottom (or the arrow keys) step back and forward, pause, and change the speed.

## Panel by panel
The run: the look-ahead driver drives st2dof on the 60 m lane change at 20 m/s for 12.4 s (Workflow 2). Green areas are what each test allows. Units: distances in m, speeds in m/s, times in s, steering in rad and rad/s with degrees on the right axes.

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | The goal; the reference path | Each test is a limit on one signal inside a time window. |
| 2 of 7 | The run to judge: the path and where st2dof went | The same run as Workflow 2. |
| 3 of 7 | Where, `fcn_VD_errorAssessment`: the lateral error, three tests | Within 1 m over the whole run (largest 0.43 m: PASS); within a strict 0.25 m (FAIL, first at 3.6 s, circle); within 0.05 m over the last 2 s, "settled" (0.006 m: PASS). The same signal passes one test and fails another: the limit and the window are the test. |
| 4 of 7 | When: the same call with `Signal='arrivalTimeError'` | Largest 0.002 s, limit 0.1 s: PASS. At constant speed it arrives on time; a driver who slowed down would fail here and still pass the first test of panel 3. |
| 5 of 7 | How hard, `fcn_VD_inputAssessment`: steering angle (top) and rate (bottom), zoomed in | Up to 1.9° (limit 30°) and 3.6°/s (limit 30°/s): both PASS; the limits are far outside the plots. |
| 6 of 7 | All at once, `fcn_VD_driverAssessment`: each test's largest value as a share of its limit | Past 1 is a failure. The strict lateral test is at 172 % of its limit, so the run FAILS overall: every test must pass. |
| 7 of 7 | Summary | 5 of 6 tests pass; the run fails overall. |

## The idea
A run does not pass or fail; it passes or fails a *test*, and a test is a signal, a limit and a window. One test, and all of them at once, as a student would type them:
```matlab
[flagPass, timeFirstFail, maxValue] = fcn_VD_errorAssessment(referencePath, [t X Y], -inf, inf, 0.25, FigNum=-1);
tests = struct('AssessmentStartTime', {-inf, -inf}, 'AssessmentEndTime', {inf, inf}, ...
    'AssessmentThreshold', {1, 30*pi/180}, 'AssessmentSignal', {'lateralError', 'steeringAngle'});
results = fcn_VD_driverAssessment(referencePath, [t X Y], tests, SteeringHistory=[t steering], FigNum=-1);
```

## The last panel
![The assessment demo's last panel: each of the six tests' largest value as a share of its limit, one bar each, green for pass and red for fail, with 1 marking failure.](../Images/DemoExplanation_assessment_lastPanel.png)

**What to take away:** the bar chart shows not only which tests failed but how close each came.

## Design questions and choices
1. **Why a time window on every test?** Many requirements apply only part of the time: "settled in the last 2 s" is a different question from "never more than 1 m".
2. **Why include a failing strict test?** To show what failure looks like, where it is first found, and how the overall result follows.
3. **Why bars as a share of the limit?** Tests in meters, seconds and degrees become one scale, where 1 is the line between pass and fail.
4. **Why test arrival time?** Path error alone cannot see a driver who stays on the path but is late; arrival time can.
5. **Why one panel per kind of test?** Each test gets the whole plot area, so its band, its limit and the signal can be read; the bar chart then puts them side by side.

**Left out on purpose:**
- **Tuning on these tests:** Workflows 3a and 3b reduce a run to two numbers for tuning; this demo is about judging one run.
- **Tests on speed or acceleration:** the same calls take other signals (`Signal=...`); one example of each kind is enough here.

## Try this
- Set `tightLateralError = 0.35;` in the settings: every test passes, and the overall result turns to PASS.
- Set `settleSeconds = 8;`: the "settled" window now starts before the overshoot (at about 5.5 s), so the settled test fails.

## Where it is tested
The functions: `script_test_fcn_VD_errorAssessment`, `script_test_fcn_VD_inputAssessment`, `script_test_fcn_VD_driverAssessment`. The demo itself: Claude's hidden panel check, `scratch\claudeRun_W109_panelCheck.m` (plays every panel, steps back through every step, checks the plot box stays put).

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. ~~Wrap the story lines so they fit the figure.~~ Done by the panel form (W109, D158), 2026-12-17.
4. ~~Panel form (W109).~~ 2026-12-17.

## Tests for the user
(none: the look is judged in the W109 review file)

## Open questions

### Question list
- (none open)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the summary names the panel. The picture is redrawn; no result has changed.
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.
- 2026-12-17, Claude (W109, D157): rewritten for the panel form; one panel per kind of test; panel table, how to run it, the idea, try this; the picture is the new last panel, `..._lastPanel.png` (L024).
- 2026-12-23, Claude (W147): solid lines only (the reference path wide grey, the strict limit red); the picture redrawn, and the panels' numbers from the same run (they were from before the tire parameters changed).

## Sources
- `DemoScripts/script_demo_VD_assessment.m` and its panels (hidden run, 2026-12-17).
