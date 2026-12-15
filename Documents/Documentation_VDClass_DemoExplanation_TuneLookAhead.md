# Demo explanation: Workflow 3b, tuning a look-ahead controller (menu item "tuneLookAhead")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_tuneLookAhead.m` (W055; titles in Sean's words, D078; the look D076, D077, D080, D081). It repeats the run explained in `Documentation_VDClass_DemoExplanation_TrackOneSetting.md` for many settings.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers:** which controller settings are best, and is there one best setting? The answer the demo shows: there is a set of best trade-offs (the Pareto front), and which point on it to use is a preference, not a calculation.

## 2. What to notice

![Workflow 3b's last frame: 65 runs on the trade-off plane (peak lateral error against peak steering rate), one line per look-ahead time, the failure zones shaded, and the Pareto front in green.](../Images/DemoExplanation_TuneLookAhead_lastFrame.png)

The case is Workflow 3a's: a 45 m lane change at 25 m/s, dt7dof, no ABS, friction 0.75, speed held. The search runs live: 5 look-ahead times (0.25 to 1.5 s) × 13 gains (0.01 to 10 rad/m, evenly on a log scale), 65 settings in about 40 s.

1. **Each dot is one run,** reduced to its two peaks as in Workflow 3a. Dots of the same look-ahead time are joined in order of gain, so each colored line shows what turning the gain knob does.
2. **The shaded zones fail:** red, the car leaves its lane (error over 1 m); blue, the steering is faster than the actuator allows (over 30°/s). Of the 63 runs that finish, 30 pass both limits.
3. **Each line has the same shape:** low gain gives a lazy driver (large error, gentle steering, bottom right); high gain a twitchy one (small error, fast steering, top left), until the loop goes unstable and the line shoots off the plot.
4. **The Pareto front (green)** is the set of runs that no other run beats in both numbers. It has 15 points, 12 of them passing. Every setting off the front is worse than some point on it; among the points on the front, moving one way trades error for steering rate.
5. **Short look-ahead (0.25 s)** reaches the smallest errors but only with fast steering; **long look-ahead (1.5 s)** steers gently but cuts the corner and errs by more than a meter. The middle times (0.5 to 1.0 s) fill most of the passing front.

**What to take away:** tuning is not finding *the* answer; it is finding the front, and then choosing on it. The demo's title says it: certain settings give the best trade-offs, but the exact setting to use depends on preference.

## 3. Design questions and choices

1. **Why a grid, not an optimizer?** A grid shows the whole landscape, including the failures and the unstable settings; an optimizer would show only its answer. 65 runs fit in under a minute.
2. **Why not look-ahead 0.10 s?** None of its settings pass (D078); it only cluttered the plane.
3. **Why lighten the line colors?** So the dots and the green front stand out (D077).
4. **Why "Instabilities and off-plot results not shown"?** Two runs do not finish (the loop goes unstable), and some leave the plot's range; the subtitle says so rather than hiding it.

**Left out on purpose:**
- **Animating where each front point came from** (parked, D078; the demo's TO-DO).
- **Other controllers** on the same plane: the plane is general, but this demo tunes one.

## Plan
1. ~~The demo (W055).~~ Done 2026-12-07.
2. ~~This explanation (W082).~~ Draft 2026-12-11.

## Tests for the user
(none: the demo runs hidden in Claude's checks, `scratch\claudeRun_W082_demos.m`)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), from the demo's own story lines and its last frame.

## Sources
- `DemoScripts/script_demo_VD_tuneLookAhead.m` and its printed summary (run 2026-12-11: 65 settings, 63 finished, 30 pass, front of 15 with 12 passing).
