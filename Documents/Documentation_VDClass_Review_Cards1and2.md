# VDClass: Sean's itemized look at cards #1 and #2 (2026-12-21)

*Why this file (Sean, 2026-12-21 1:31 PM answer to Q286/Q287): "Please stage the 'look at' items one at a time, so Sean doesn't miss particular changes that need to be seen." Each item below is one change: what changed, where to look, and what to judge. Claude's own flags (things Claude noticed but did not fix) are marked **Flag**. Each item is one clickable question in the chat (Q290 to Q300). Labels LA1 to LA11 ("look at") belong to this file only.*

## Review now
- **(Claude to Sean, 2026-12-21 1:49 PM)** Cards #1 and #2 are waiting on these 11 looks. Card #1 is LA1 to LA5 (two demo docs and their last-panel pictures, rerun on 2026-12-19 with the D209 tires). Card #2 is LA6 to LA11 (the tire-anchors doc, T008). Nothing here has changed since PR #24 (merged 2026-12-19). What changed in each doc is from `git diff faa1556 5a070d2`.

## 1. Card #1: the demo documents say what the code does now (W132)

### LA1: the Tires demo doc's numbers, now 8 per rad (was 10.2)
**Where:** [Documentation_VDClass_DemoExplanation_Tires.md](Documentation_VDClass_DemoExplanation_Tires.md), "Panel by panel", lines 23 to 35.
**What changed:** the axle's cornering stiffness is 65 kN/rad (was 83). The linear tire at 20° is 22.8 kN, 2.8 times the load (was 29, 3.6 times). The dry brush tire slides fully at about 21° (was 16°), and the wet one at about 11° (was 8°). With braking at 4°, the lateral force goes 3.8 to 1.9 kN, so 49% is kept (was 41%). The linear tire stays within 10% below 2.3° (was 1.8°). The load rule goes 8.0 to 6.40 per rad (was 10.2 to 8.16).
**Judge:** do these still tell the story you want students to take from panels 3 to 9?
**Flag:** the dry brush tire's full slide is now at about 21°, just past the plot's 20° edge. On panel 4 the dry curve may no longer visibly level off at 8.2 kN inside the axes. Claude has not looked at panel 4 itself. If it doesn't level off, the axis could widen to 25°.

### LA2: the Tires demo's last-panel picture
![The Tires demo's last panel: five tire models, lateral force per newton of load (left) and aligning moment (right), with the anchors as black x's](../Images/DemoExplanation_Tires_lastPanel.png)
**Where:** the picture above, the same one the doc shows at its line 50.
**Judge:** on the left, all five curves start on the dotted slope and end near the gray sliding line, and only the Magic Formula (purple) passes through both x's. On the right, the Magic Formula's moment crosses zero at the x's and the brush tire's (green) crosses later. Does it read as "same anchors, different models"?
**Flag:** none from Claude.

### LA3: the Work Zone demo doc's numbers
**Where:** [Documentation_VDClass_DemoExplanation_WorkZoneGravel.md](Documentation_VDClass_DemoExplanation_WorkZoneGravel.md), lines 29 to 37 (panels 4, 5, 6, 10, 11).
**What changed:**
- Panel 4: the tuned driver now goes 0.05 m from its path (was about 0.04).
- Panel 5: the paved-shoulder case is now given as 0.55 m. The gravel case leaves the lane at 1.30 m with friction use 1.12. The old words "reaches the friction limit near 30 m" are gone.
- Panel 6: the gentle driver reaches 0.90 m (was about 0.91).
- Panel 10: the gentle driver reaches at most 0.91 m, with friction use 0.41 to 0.72.
- Panel 11: about 1.34 m.

**Judge:** are the numbers you would quote in class still right in the text?

### LA4: the new finding, a cone-side crossing beside the cones (panels 9 and 12)
**Where:** the same doc, line 34 (panel 9) and line 37 (panel 12).
**What changed:** panel 9 used to say the patch pushes the driver over the line only when the patch covers the end of a taper. It now says the driver crosses up to 1.40 m toward the shoulder and 1.38 m toward the cones. The cone-side crossings happen at a taper's corner (X 95 m, and 280 to 290 m). One of them, with the patch at the start of the first taper, passes beside the cones, about 0.20 m from one. The others are past the last cone. Panel 12 now says "never toward the cones" holds for the taper cases only, with the patch as the exception.
**Judge:** is a pass about 0.20 m from a cone worth calling out to students as a near-strike, or is it fine as a footnote?
**Flag:** the demo's own on-screen summary (panel 13, LA5's picture, top line) still says "never toward the cones" with no exception. Only the doc has the qualifier.

### LA5: the Work Zone demo's last-panel picture
![The work-zone demo's last panel: the 20.6 m taper drive on top; below, farthest distance from the path and peak friction use against taper length, tapers shorter than 30 m shaded](../Images/DemoExplanation_WorkZoneGravel_lastPanel.png)
**Where:** the picture above (the doc's line 55).
**What changed:** the shading now starts near 30 m (it was 25 m before D209's softer tires).
**Judge:** the look overall.
**Flags:**
- (a) The faint gray circles in the two charts (from earlier steps: tuned driver on a paved shoulder, gentle driver on gravel with the normal tires) are not in any legend.
- (b) The gentle driver's text in the info box is blue, but its line is purple.
- (c) The shading starts about 27 m (halfway between the 30 m and 25 m points), not at 30 m.
- (d) The summary's "never toward the cones" (LA4).

## 2. Card #2: the tire anchors (T008)

Doc: [Documentation_VDClass_TireAnchors.md](Documentation_VDClass_TireAnchors.md). Setup, if a rerun is wanted: from the repo root, `script_compare_tireModelsToAnchors` (about 12 s).

### LA6: the anchor table (section 1, lines 12 to 26)
**What changed:** the cornering coefficients are 8 front and 11 rear per rad (D209/D210), the peak is at 0.16 rad, and the rated load is 5690 N. Anchor 4, the longitudinal coefficient, is now 17.96 front and 35.48 rear, from Sean's patch rule (D217). Anchor 12 is new: the moment peaks at 0.0745 rad (0.04 until 2026-12-22, when Sean moved the moment's zero to 0.298 rad, D255).
**Judge:** does each value and source look right to you?
**Flag:** 35.5 for the rear's longitudinal coefficient is high for a passenger tire. It is high because the lightly loaded rear patch is short. Claude has not checked it against a published value (doc 6.2).

### LA7: the load rule's rounded corner (section 1, line 28 and the figure under it)
![The cornering coefficient against load, front (solid) and rear (dashed): flat at low load, rounding into a straight fall to 0.8 at 5690 N](../Images/TireAnchors_loadSensitivity.png)
**What changed:** the sharp corner at the static load is now rounded, at most 0.69% below the straight-line rule (D217).
**Judge:** does it match what you meant by "mostly linearly" (D197)?

### LA8: the three template plots, read together (section 4)
![Five tire models fitted to the anchors, front tire at half static load, 2043 N](../Images/TireAnchors_frontHalfLoad.png)
![Five tire models fitted to the anchors, front tire at static load, 4086 N](../Images/TireAnchors_frontStatic.png)
![Five tire models fitted to the anchors, front tire at rated load, 5690 N](../Images/TireAnchors_frontRated.png)
**Judge (T008's first question):** do the differences read as modeling differences: the same start, the same end, a different bend? At rated load the curves start shallower (6.4 per rad); is that visible?

### LA9: the moment panel's scale (the right panel of each plot above)
**Judge (T008's second question):** is Mz/(Fz Lp) with Lp = 0.18 m a useful scale, or would plain N·m per kN read better for students?

### LA10: the dotted lines at ±0.0745 rad (anchor 12)
**Judge (T008's third question):** do the thin dotted vertical lines on the moment panel help or clutter?

### LA11: the settled choices (section 6)
**Where:** 6.2 (longitudinal stiffness from the patch rule), 6.4 (the rounded corner), 6.5 (anchor 12 from brush theory: the peak at a quarter of the zero crossing), 6.8 and 6.9 (known limits kept: Dugoff can't reach the peak, and the brush tire peaks late).
**Judge:** do you accept these as Claude settled them unattended (Q262 B let Claude choose)?
**Flag (doc section 7):** a known bug is not fixed. In a tiled layout, the degree axes of `fcn_VD_plotTireCurves` can't be placed, and the comparison script works around it. Claude can turn it into a W-item if Sean wants it fixed.

## Plan
1. Sean answers Q290 to Q300, one per item.
2. Small fixes that Sean asks for go in as one batch. Then Q286 (close card #1) and Q287 (close card #2) are asked again with their same options.

## Tests for the user
- The items above are the tests: T008 is LA8 to LA10.

## Open questions
- Q290 to Q300, one per item (asked in the chat 2026-12-21).

## Change log
- 2026-12-21 1:49 PM, Claude: written from the W132 and D217 diffs (`git diff faa1556 5a070d2`) and Claude's look at the two last-panel pictures.
