# Handoff — 2026-12-31 21:05 ET
Newest (D363): Sean wants one documentation page per demo. The two mock-ups now have their own: `Documents/Documentation_VDClass_DemoExplanation_SuspensionPitch.md` (14 panels; T039b: "Needs changes", Sean is adding comments on the panels) and `..._SuspensionRollAxis.md` (5 panels, T040). The old page `..._Review_SuspensionDemos.md` is left as it was, in case Sean is commenting in it. Once Sean's comments are in: move any from there, then cut it down to the menu part (T038, Q442). `claudeRun_reviewPage_html.m` in scratch makes one HTML file per page, pictures inside, for Sean's other device.
Since then (D361, D362): the arms mock-up is redrawn, 14 panels, after Sean's comments and his lessons 34 to 36 (read in VDCore, Q443 A; text in scratch `W157_slides\slides.txt`; never commit it). Scripts `claudeRun_W157_mock2Runs.m`, `claudeRun_W157_mock2Draw.m`, `claudeRun_W157_hop.m`.
Before that (D360): one review sequence for Sean, `Documents/Documentation_VDClass_Review_SuspensionDemos.md`. The menu scrolls (W195, built: `fcn_VD_demoMenu`, its 16 test cases pass). Two demos are mock-ups only, not built: the suspension's arms (W157) and the roll axis (W197). Their numbers come from a trial copy of dt14dof in scratch (`claudeRun_W157_mockRuns.m`, pictures `claudeRun_W157_mockDraw('arms'|'axis')`); the library's model is unchanged.
Before that: every demo on the branch is approved: the four-wheel car in Simulink (T035, D354), the pitch demo with 39 kg wheels (T032, D356), the roll demo (T034, D357). Three more sentences about things not shown are out of the demos (D355). The full suite passed on this code (2026-12-31 07:42: 232 other tests, 32 demo cases).
Was doing: W196 (card #1), built 08:36: `script_demo_VD_antiRollBar`, six panels (D357, D358), after `dt14dofSuspension` in the menu; the bar panel is out of `script_demo_VD_halfCarRoll`. Both wait for Sean's look (T036, T037). Passed since the full suite: the menu test's list and both demos' cases (20032, 20034), and both hidden panel checks; no library function changed. In scratch: `claudeRun_W196_menuTest(caseTitle, partName)`, `claudeRun_W196_pics`, `claudeRun_W196_slip.m` (why the paths of panel 4 differ).
Files touched: committed and pushed on `claude/2026-12-28-after-release`.
Running now: nothing.
Next step: Sean's comments on the pitch panels, then redraw those panels. Then: the menu's request to Templates once T038 is approved (Q439 A); the arms in dt14dof as options off by default, MATLAB then Simulink, then their demo (W157), then the roll axis (W197). After T036 to T038: the full suite, then see whether a merge is asked for (skill `merge-and-release`). Alone, any time: W194 (washboard demo), W189 (template failures).
Open questions: Q441, Q442, Q444, Q445.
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
