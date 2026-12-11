# Demo explanation: a work zone shifts traffic onto a gravel shoulder (menu item "workZoneGravel")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_workZoneGravel.m` (W061). Its design doc, `Documents/Documentation_VDClass_DemoWorkZoneGravel.md`, already walks through every step with a picture (its sections 4 and 4.1) and lists every design choice (its section 7); this file is the short version and points there.*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). The figure below is the design doc's storyboard of the last step, not a new run (the demo takes about 5 minutes).

## Review now
- **(Claude to user)** Nothing to decide.

## 1. What it is for

**The question the demo answers** (Sean, 2026-12-08): "for a controller that is fairly well tuned on pavement, does it have difficulty due to the gravel transition (without retuning the gains, of course)?" A 45 mph work zone moves the right lane onto the shoulder; two steering drivers tuned on pavement, never retuned, drive it on a paved and on a gravel shoulder, as the taper gets shorter.

## 2. What to notice, step by step

![The work-zone demo's last step: the two cases that leave the lane, against taper length, with tapers shorter than 25 m shaded.](../Images/script_demo_VD_workZoneGravel_step10.png)

Each step's headline is a claim, and the figure under it is the evidence (assertion-evidence, design doc section 2). Every chart compares two lines. The road map is on top; under it, how far each car is from its path (signed: up toward the cones, down toward the shoulder edge) and how much of its grip it uses.

1. **Steps 1 to 3:** the work zone, the two drivers (a "tuned" one that looks 5 m ahead and a "gentle" one that looks 15 m ahead), and the standard (MUTCD) taper driven on gravel: both stay close to their path. Step 3 teaches how to read the stack.
2. **Steps 4 and 5:** shorter tapers. On a paved shoulder the tuned driver copes all the way down to 20.6 m; on gravel it reaches the friction limit near 30 m and leaves its lane at 20.6 m. The gentle driver, on the same gravel, stays in.
3. **Step 6:** the worst case driven: the tuned car's friction use passes the limit at the end of the first taper, and its error peaks a few meters later. Cause, then effect.
4. **Steps 7 and 8:** one 20 m gravel patch moved along a paved road. It pushes the tuned driver over the line only when it covers the end of a taper. The gentle driver crosses the same patch and stays in its lane: it had grip to spare, so the patch cost it grip, not path.
5. **Step 9:** if gravel also softens the tires (cornering stiffness scaled with friction, D090), even the gentle driver leaves its lane toward the shoulder on the shortest taper, while using less grip.
6. **Step 10 (above):** on standard tapers both drivers handle gravel; very short tapers push them out, toward the shoulder edge, never toward the cones. Which tire model is closer to real gravel needs tire data.

**What to take away:** a driver tuned on pavement can be fine on gravel, until the road asks for more grip than gravel has; then the driver that kept a margin (the gentle one) survives. How much margin is needed depends on the tire model, which is why VDClass's tire work matters (W092).

## 3. Design questions and choices

All in the design doc: assertion-evidence (section 2), the figure (section 3), the steps and their layouts (section 4), what Claude changed in Sean's outline (section 7). The main ones:
1. **Why signed error?** Leaving toward the shoulder is forgiving; a cone that is hit flies into the work zone, where people work (D100).
2. **Why two lines per chart?** A short claim needs a before-and-after (D097).
3. **Why are the numbers in the headlines computed?** So changing a setting can never leave a false headline on the figure.

**Left out on purpose:** retuning the drivers (the question is about drivers that are *not* retuned); traffic; speed changes.

## Plan
1. ~~The demo (W061).~~ Built 2026-12-08.
2. ~~This explanation (W082).~~ Draft 2026-12-11.
3. Later: replace the design doc's storyboard pictures with the built demo's own frames (the design doc says so; not done yet).

## Tests for the user
(none: the demo is tested by `script_test_fcn_VD_demoRunExample`, TEST 20017)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-11, Claude: first write (W082, D114), summarizing the design doc's steps.

## Sources
- `Documents/Documentation_VDClass_DemoWorkZoneGravel.md` (the design doc, sections 1–4).
- `DemoScripts/script_demo_VD_workZoneGravel.m`.
