# Demo explanation: tire models compared on one plot (W076)

*A demo explanation (D114): what a person running the demo should notice, panel by panel, and the questions and choices behind the demo's design (its parameters, and what it leaves out on purpose). The deep details, derivations and tests are in the technical document, `Documents/Documentation_VDClass_TireCurves.md`; this file points there instead of repeating them. Written for students who want to understand what the demo is trying to show, and as the plan for building it.*

**Status:** DESIGN, 2026-12-09 10:10 AM, Sean Brennan (drafted with Claude). The template plot it uses is built and tested; the menu demo is not built yet.

## Review now
- **(Claude to user)** Section 2 is the summary a user would read; section 3 the design choices; section 4 the build plan. Q126 answered: a new menu item (D117).

## 1. What it is for

**The question the demo answers:** when a simulation needs a tire model, which one, and what does each get wrong?

Sean (2026-12-09 12:06 AM): "we really haven't compared the different tire models yet." And (12:19 AM): "getting the plots of the models set up first is a good idea. That way we can visually tune the model behavior to match, for example, peak friction, sliding friction, cornering stiffness, etc. As well, we can establish sign conventions to make comparisons clearer."

So the demo puts every tire model the repo has on one three-panel plot, at the same load, the same friction and the same stiffness at zero slip, and lets the differences show. Models still to come (Dugoff, LuGre, the load-dependent Magic Formula) join it later as new curves or panels (D116).

## 2. What to notice, panel by panel

*The paragraph a user reads. The figure is the template plot of the technical doc, section 2, drawn for the Prius front axle at its static load, on a dry road (friction 1.0).*

![The template plot with three tire models: lateral force over load against slip angle (left), longitudinal force over load against percent slip (middle), aligning moment over load times patch length against slip angle (right).](../Images/TireCurves_threeModels.png)

1. **Lateral force (left).** Every model starts with the same slope: the cornering stiffness, the one number every tire model agrees on. They differ only in what happens next:
   - the **linear** tire keeps climbing forever and leaves the plot. No road can push that hard;
   - the **saturated linear** tire stops dead at the friction line, in a sharp corner (here at 0.1 rad, about 5.6°);
   - the **brush** tire bends over smoothly and reaches the line only when the whole contact patch slides (about 0.29 rad);
   - the **Magic Formula** (when added, section 4) rises to a peak, then falls to a lower sliding value, as a real tire does.

   Between 0.05 and 0.25 rad, where a hard-driven car lives, even the two models with a limit, saturated linear and brush, differ by up to 0.3 of the load.
2. **Longitudinal force (middle).** The same story in braking (left half) and traction (right half). The slip is in percent, with a different definition on each side, so −100 % is a locked wheel and +100 % a wheel spinning in place. The brush tire's longitudinal stiffness is high, so all the models reach the friction line within a few percent of slip. That stiffness is an estimate, to be checked against a published tire (technical doc, section 3 item 1).
3. **Aligning moment (right).** This panel shows how far the models really differ, because the moment depends on *where* in the contact patch the force acts:
   - the **brush** tire's moment rises, peaks at about a quarter of full sliding, and falls back to zero as the rear of the patch starts to slide;
   - the **saturated linear** tire's moment stays at its largest value, three times the brush peak, all the way out;
   - the **linear** tire's moment grows without end.

   The fall in the brush moment is what a driver feels as the steering going light near the limit. A model without that fall gives no such warning.

**What to take away:** at small slip, every model is right and the simplest will do. Near the friction limit, the force models disagree, and the moment models disagree even more. The saturated linear tire is popular in control design because it is easy to put in an optimization (D116), but it is the most wrong exactly where a controller near the limit needs it to be right.

## 3. Design questions and choices

1. **Why divide by the load?** All three panels are divided by the normal force, so curves at any load fall on one scale, and the friction limit is a horizontal line at ±μ (Sean, 12:19 AM). The moment is divided by the load *and* the patch length (D112 ← Q123 B), so it has no units either, and tires of different sizes compare directly.
2. **Why the same stiffness for every model?** So the panels show only what each model adds beyond the slope. Every model is matched to the brush tire's slope at zero slip and to its friction limit. For the Magic Formula that is D = μ and B·C·D = Cα/Fz, the tuning Sean teaches in Lesson 26 (technical doc, section 4).
3. **Why ISO signs, with a positive slip angle giving a negative force?** Every VDClass model uses ISO body axes (README C1, C2; D105). The panel titles say so, because most textbooks draw Fy positive for a positive slip angle, and students will meet both.
4. **Why the Prius front axle?** Every VDClass demo uses the 2013 Prius (Sean, 12:19 AM), and its front axle carries the most load. The single-track models treat the axle as one tire, so the curves are per axle; divided by the load, they are also per wheel.
5. **Why one friction value?** Dry road only (μ = 1.0). On these axes a wet road only moves the friction lines and shrinks every curve by the same factor, which adds clutter and nothing new. The existing "Tires" demo already shows dry against wet.
6. **Why is the linear moment cut off?** It is drawn only while its force is still on the plot (1.6 μ), so that a curve without a limit does not set the moment panel's scale.
7. **The trail used for the linear and saturated linear moments** is the brush tire's trail at zero slip, a/3 with a half the patch length (L/6). That is what makes all three moments start with the same slope. Why a/3: technical doc, section 6.1. The patch length itself is an estimate from the sidewall markings, load and pressure; W085 compares it with published data.

**Left out on purpose:**
- **Combined slip** (braking while turning, the friction circle): already the subject of the existing "Tires" demo. Here every curve is pure slip.
- **Magic Formula stage 0** (the plain sine): it turns back down and is there only to teach where the formula came from. It is in the technical doc's stage figure, not the demo.
- **Load sensitivity** (curves at several loads): a later panel, with the load-dependent Magic Formula (D116).
- **Dugoff and LuGre:** not built yet (W079). LuGre has internal states, so it needs a time history, not just a slip sweep.
- **Camber and the shifts Sh, Sv:** VDClass has no camber yet, and the shifts only move the curves off zero.

## 4. Plan

1. ~~The template plot, `fcn_VD_plotTireCurves`, with linear and brush tires.~~ Done 2026-12-09 (technical doc, section 2).
2. ~~The saturated linear tire on it (W083).~~ Done 2026-12-09 10:10 AM (technical doc, section 2.1).
3. ~~Q126: where the demo goes in the menu.~~ A new item, "Tire models compared", right after "Tires" (D117).
4. The demo script, following the Templates demo rules (one figure that narrates; goal, setup, one step per model, summary; at least 2 s per step):
   1. goal and setup: the Prius front axle, its load, its cornering stiffness, friction 1.0;
   2. the linear tire;
   3. the brush tire;
   4. the saturated linear tire;
   5. the Magic Formula, stage 3, matched to the brush tire (D = μ, B·C·D = Cα/Fz; C from Lesson 26);
   6. the summary of section 2, "What to take away".

   It calls `fcn_VD_plotTireCurves` once per step, with the curves built so far, into the demo's own figure (the plot function would need to take an axes or figure handle; to check).
5. Its menu entry in `fcn_VD_demoRunExample` (EDIT HERE block), re-timed.
6. A look by Sean (a T-step: the pace, the order, whether the take-away lands).
7. Later, as new panels or curves: the load-dependent Magic Formula, Dugoff and LuGre (W079).

## Tests for the user

(none yet: a T-step comes with the built demo, plan step 6)

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-09 10:15 AM, Sean (clickable): **Q126 → A (D117).** "Where does this demo go in the menu? There is already a "Tires" item (`script_demo_VD_tires`: linear and brush lateral force, dry and wet; the friction circle; where the linear tire stops being right). A (Recommended): a new item, "Tire models compared", right after "Tires". Each demo keeps one figure and one story; "Tires" stays as it is. B: rework "Tires" so that it opens with this three-panel plot, and drop its friction-circle step. C: merge both into one longer "Tires" demo, with a figure of four tiles." Plan step 3 done: a new item.
- 2026-12-09 10:10 AM, Claude: first write (D114; Sean 10:06 AM: "The first goal is to create the documentation file that explains the demonstration, and we'll use that documentation as the template to build out and finish W076. If you've already got notes elsewhere, on this task, please fold them into the demonstration document."). Folded in: the purpose quotes and design choices from the technical doc (its sections 1–3, 6) and decisions D105, D112, D114–D116. The technical details stay in the technical doc; this file points to them.

## Sources
- `Documents/Documentation_VDClass_TireCurves.md` (the technical document for this demo).
- The Templates repo's demo rules: `Documentation_Templates_DemoScripts.md`, section 3 (read 2026-12-09).
- Sean's Lesson 26 slides (Magic Formula), as cited in the technical doc.
