# Demo explanation: assessment, pass/fail windows (menu item "assessment")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_assessment.m`. The functions it shows are `fcn_VD_errorAssessment`, `fcn_VD_inputAssessment` and `fcn_VD_driverAssessment`; their headers give every option.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** As in the workflow demos, the story lines run past the figure's right edge (noted under W082).

## 1. What it is for

**The question the demo answers:** how is a run judged good enough? Each test is a limit on one signal, inside a time window. The demo takes the run of Workflow 2 and judges it six ways, each with its own call, then all at once with one call.

## 2. What to notice, panel by panel

![The assessment demo's last frame: lateral error, arrival-time error, steering angle and steering rate against time, each with its allowed window in green (top four panels); and each of the six tests' largest value as a share of its limit, one bar each, with 1 marking failure (bottom).](../Images/DemoExplanation_Assessment_lastFrame.png)

The run: the look-ahead driver drives st2dof on the 60 m lane change at 20 m/s for 12.4 s (Workflow 2). Green areas are what each test allows.

1. **Where (top left), `fcn_VD_errorAssessment`.** The lateral error, tested three ways: within 1 m over the whole run (largest 0.31 m: PASS); within a strict 0.25 m (FAIL, first at 3.9 s, circle); and within 0.05 m over the last 2 s, "settled" (0.002 m: PASS). The same signal passes one test and fails another: the limit and the window are the test.
2. **When (top right).** The same call with `Signal='arrivalTimeError'`: does the car reach each point of the path on time? Largest 0.001 s, limit 0.1 s: PASS. At constant speed it arrives on time; a driver who slowed down would fail here and still pass test 1.
3. **How hard (middle), `fcn_VD_inputAssessment`.** The steering angle (up to 1.6°, limit 30°) and rate (up to 3.2°/s, limit 30°/s): both PASS.
4. **All at once (bottom), `fcn_VD_driverAssessment`.** All six tests in one call, each drawn as its largest value divided by its limit. Past 1 is a failure. The strict lateral test is at 124 % of its limit, so the run FAILS overall: every test must pass.

**What to take away:** a run does not pass or fail; it passes or fails a *test*, and a test is a signal, a limit and a window. The bar chart shows not only which tests failed but how close each came.

## 3. Design questions and choices

1. **Why a time window on every test?** Many requirements apply only part of the time: "settled in the last 2 s" is a different question from "never more than 1 m".
2. **Why include a failing strict test?** To show what failure looks like, where it is first found, and how the overall result follows.
3. **Why bars as a share of the limit?** Tests in meters, seconds and degrees become one scale, where 1 is the line between pass and fail.
4. **Why test arrival time?** Path error alone cannot see a driver who stays on the path but is late; arrival time can.

**Left out on purpose:**
- **Tuning on these tests:** Workflows 3a and 3b reduce a run to two numbers for tuning; this demo is about judging one run.
- **Tests on speed or acceleration:** the same calls take other signals (`Signal=...`); one example of each kind is enough here.

## Plan
1. ~~The demo.~~ Done.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. Wrap the story lines so they fit the figure (seen 2026-12-11; small).

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_assessment.m` and its printed story (run 2026-12-11).
