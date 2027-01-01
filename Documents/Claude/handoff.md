# Handoff — 2027-01-01 00:27 ET
Newest (D366): the pitch demo is built, `script_demo_VD_swingArmPitch`, Demo 15 in the menu, 18 panels (25 with their steps), from the fourth version of the mock-up. Sean stopped the first look at panel 3, since it played too long; every sequence now plays once and a still panel stays 3 s (L044), ready for the next look (T039e). dt14dof has the swing arms as options that are off by default, `ArmPivots` and `AxleKinds` of `fcn_VD_dt14dofParameters`, in MATLAB only; `fcn_VD_dt14dofSimulink` stops for a car with arms. `fcn_VD_demoPanels` has a new optional panel field, `Name` ('11a'), to be reported to Templates with `InPlace` after Sean's yes (L040).
The model: `Documents/Documentation_VDClass_FourWheelSuspension.md` section 3.5. The demo's page: `Documents/Documentation_VDClass_DemoExplanation_SuspensionPitch.md`. Q441 was not answered: built on Claude's recommendation A (pivot places); Sean can still change it.
Not built: the roll axis (W197), a mock-up of 5 panels in `..._SuspensionRollAxis.md` (T040); its page says "squash" once, and its pictures have not been checked against the wording of D364. Its trial copy of dt14dof is in scratch (`claudeFcn_W157_derivatives.m`, with `RollCenters` and `Scrub`).
The old page `Documentation_VDClass_Review_SuspensionDemos.md` still shows the second mock-up's pictures: ask Sean whether it is closed, then cut it down to the menu part (T038, Q442) and remove `Images/DemoReview_Arms_panel*.png` with `git rm`. Sean's lessons 34 to 36 as text: scratch `W157_slides\slides.txt`, never commit it.
Waiting for Sean's look, built earlier: the scrolling menu (W195, T038), the anti-roll bar demo (T036), the roll demo without its bar panel (T037). Approved on the branch: T032, T035 and the demos before them (D353 to D357).
Files touched: see the last commit on `claude/2026-12-28-after-release`.
Running now: nothing.
Next step: Sean's look at the built demo (T039e) and small changes; then the arms in Simulink (`claudeRun_W156_buildSlx.m` builds the model; compare with `script_compare_dt14dof_MATvsSIM`), then the roll axis (W197), then the parking demo (W198). The menu's request to Templates once T038 is approved (Q439 A). After T036 to T039e: see whether a merge is asked for (skill `merge-and-release`). Alone, any time: W194 (washboard demo), W189 (template failures).
Open questions: Q442, Q445.
Not used any more: `Images/DemoExplanation_HalfCarRoll_bar.png`; it stays until Sean agrees to remove it.
Waiting on the user: T036 to T040; a review of `delete_ready.txt` (7 entries, all Claude's own copies).
Waiting on other repos: W104 (_Kit), W034 (VDCore, its W152), W004 (RepoCensus).
Requests: `REQ_RepoCensus_W042.md` is listed as new at start-up; it was not opened this session and has no receipt.
Releases: none is asked for before the kit's template check says PASS, or Sean gives a new yes for that release (D331). The check's list is too long for one tool output, so its verdict on the new files is not known; they were written to the same layout as the newest functions.
Found this session: the model's main assumption is that the suspension's arms push at the height of the ground, as if the roll axis lay there; a car with a higher axis leans less, one with a lower axis more (D351; W157 brings the arms). One simulated second takes 0.5 s. The demo player `fcn_VD_demoPanels` can move a drawing in place (field `InPlace`); Templates owns that player: ask Sean before reporting the change there (L040). A demo is for one model (D326).
The Simulink model is built by a script, `claudeRun_W156_buildSlx.m` in scratch: change that and run it again, or change the model by hand from now on, not both. `claudeRun_W156_demoRk4.m` computes the demo's runs after a change of its settings; the `Data` folder must be on the path for it.
Checks of W156, in scratch: `claudeRun_W156_menuTest10.m` (the MATLAB and Simulink demo); `claudeRun_W156_test('<test>',...)` prints where a test stops; `claudeRun_W156_menuTest.m`; `claudeRun_W156_pics([panels])` and `claudeRun_W156_images.m` for pictures; `claudeRun_W156_probe5.m`, `...probe6.m` for the wheel lift; `claudeRun_W156_st2.m`; before building: `...equations.m`, `...frame.m`, `...figures.m`.
Commit message ready: none pending.
Context not carried over: none.

## Rules that bite (CLAUDE.md has the words)
- No request to another repo before Sean says yes (L040). Demos open within a few seconds, from stored results (L041).
- No merge request before Sean has seen and approved a demo item for every change (D269, L036). Demos: solid lines only, one color per thing, settings shown in every step (L037). "Lag" only for a pure delay (L038).
- A mechanism changed in some models becomes a W-item for the others in the same turn (L035).

## How the checks run (all in `Project_VDClass\scratch`)
- Full suite in five MATLABs side by side: `claudeRun_suite_demos1..3.m`, `claudeRun_suite_others1..2.m` (logs `suite_*.txt`), 5 to 17 min; start them as five background commands. Menu case 14 fails alone, since it needs case 13: `claudeRun_cases13and14.m` runs both. The old test that always failed is archived (D303).
- Off means unchanged: `claudeRun_W131_fingerprint.m` (13 solver runs) and `claudeRun_W131_compareA/B.m` (five MATLAB vs Simulink comparisons).
- A demo's panels: `claudeRun_W109_panelCheck('<script>')`; its limit is 6 GB of memory, 8 GB for the Simulink demo.
- Fourteen demos load stored results (`Data/demoData_*.mat`); `demoRecompute = true` first computes them again, and the menu test does so for the newest and fails when a file no longer matches. A changed vehicle file rebuilds them, and they must then be committed.
- One or more tests by name: `claudeRun_batchTests('name',...)`. Seconds to a demo's first panel: `claudeRun_startTimes(part,parts)`. Pictures of Demo 3's steps: `claudeRun_rk4_steps.m`. Sean's shift rule for many boxes against brute force: `claudeRun_W159_shift.m`.
- The quarter-car demo (`claudeRun_W180_panels.m`; its menu cases `claudeRun_W180_menuTest.m`; pictures and GIFs of panels 6 to 8 `claudeRun_W186_gifs.m`). The shared suspension functions: `claudeRun_W190_sharedTests1..3.m`, `claudeRun_W190_quarterBaseline.m`. The half-cars: `claudeRun_W191_menuTest.m`, `claudeRun_W191_panelCheck.m`, `claudeRun_W191_pics.m`. A clean install in an empty folder: `claudeRun_W188_install.m`, then `claudeRun_W188_tests.m`.
- Every place that runs a Simulink model calls `fcn_VD_reloadIfStale`; its test finds any that forgets (B019).
- The kit's hook may rename a new commit-message file to `COMMITTED_...` before `git commit` runs; commit with the new name then.
- Edit scripts for records: stop when the result holds a dollar sign and a digit (L039). A MATLAB script that rewrites a file drops icons such as the one on the marker line of `CLAUDE.md` (2026-12-31): change `CLAUDE.md` only with Edit, and read `git diff` before the commit. The kit's guard refuses a script typed into a shell command: use Edit, or a `claudeRun_` file.
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here.

## Worth knowing
- Both quarter-cars take 1 ms steps inside (D338); the step is set by the road's edges, not the car's frequencies. The quarter-car demo's stored runs were made with 0.25 ms, so its approved numbers stay.
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error, the body's mass and its roll and pitch inertias. Nothing has been compared with measured tire or car data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- Small things seen, not fixed: the README's look-ahead tuning GIF shows results from before the tire change (left on purpose, W176); the seven demos sped up last (2, 8, 17, 18, 19, 22, 23 in the menu before VDClass_2026_12_28; since then up to three higher) were not run by Sean since.
