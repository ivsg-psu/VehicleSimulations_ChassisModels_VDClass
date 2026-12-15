# Demo explanation: tires side by side (menu item "tires")

*A demo explanation (D114): what a person running the demo should notice, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VD_tires.m`. The tire models are explained in `Documents/Documentation_VDClass_TireCurves.md` and `Documentation_VDClass_TireModels.md`. The newer three-panel comparison of every tire model is a separate demo, planned in `Documentation_VDClass_DemoExplanation_TireCurves.md` (W076, D117).*

**Status:** DRAFT, 2026-12-11, Sean Brennan (drafted with Claude, W082). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** As in the workflow demos, the story lines run past the figure's right edge (noted under W082).

## 1. What it is for

**The question the demo answers:** where does the simple linear tire stop being right? The models in VDClass use two tire models: the linear tire (st2dof) and the brush tire (st5dof, dt7dof). The demo puts the same slips into both, on a dry and a wet road, and shows what happens when braking and turning share one tire.

## 2. What to notice, panel by panel

![The Tires demo's last frame: lateral force on the Prius front axle against slip angle for the linear tire and the brush tire at friction 1.0 and 0.5, with the range where the linear tire is within 10 % shaded (left); braking at 4 degrees of slip angle on the friction circle (right).](../Images/DemoExplanation_Tires_lastFrame.png)

The tire is the Prius front axle: load 8.2 kN, cornering stiffness 83 kN/rad (1.45 kN per degree).

1. **Linear tire (dashed, left).** Force = −(cornering stiffness) × (slip angle), a straight line. At 20° it asks for 29 kN, 3.6 times the axle's load: no road can push that hard.
2. **Brush tire (solid, left).** The same slope at small angles, then it levels off at friction × load: 8.2 kN on a dry road (friction 1.0), reached from about 16°; 4.1 kN on a wet one (0.5), from about 8°. On the wet road the curve bends away from the line much sooner.
3. **Braking while turning (right).** At a fixed 4° slip angle, the wheel slip grows from 0 to 30 %. The braking force grows to 8.0 kN, and the lateral force, 4.6 kN with no braking (dot), falls to 1.9 kN: only 41 % is kept. The total force stays inside the friction circle (dotted, radius friction × load): a tire's grip is shared between braking and turning.
4. **Where the linear tire is right (shaded).** It is within 10 % of the dry brush tire only below about 1.8° of slip angle.

**What to take away:** the linear tire is fine for gentle driving, and wrong near the limit, on a slippery road, or when braking and turning at once. Near the limit, use st5dof or dt7dof.

## 3. Design questions and choices

1. **Why ISO signs (a positive slip angle gives a negative force)?** Every VDClass model uses ISO body axes (README C1, C2; D105); the curves slope down for that reason.
2. **Why the front axle, per axle not per wheel?** st2dof treats each axle as one tire; dividing by the load would give per-wheel values too.
3. **Why 10 % for "right"?** A plain, round threshold, close to the error budget Sean uses for tire models (about 10 %, W092).
4. **Why 4° for the braking panel?** Large enough to make a clear lateral force, small enough that the tire is not already sliding.

**Left out on purpose:**
- **The aligning moment and the Magic Formula:** in the newer three-panel comparison demo (W076).
- **Load transfer:** the load is the static axle load; load-sensitive tires are W092's subject.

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
- `DemoScripts/script_demo_VD_tires.m` and its printed story (run 2026-12-11).
