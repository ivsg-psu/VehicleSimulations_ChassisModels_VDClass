# Handoff — 2026-12-30 22:42 ET
Latest: Sean approved the four-wheel demo (T033b, D353), and dt14dof now runs in Simulink too: `fcn_VD_dt14dofSimulink` (called as `fcn_VD_dt14dofRK4`), `mdl_VD_dt14dofModel` and its road block `sfcn_VD_dt14dofRoad`, in `Functions/dt14dof_Simulink/`. In eight drives every state equals MATLAB's within 2E-13 (`script_compare_dt14dof_MATvsSIM`). It is the new panel 7 of `script_demo_VD_rk4VsSimulink`; waits for Sean's look (T035).
Was doing: W156 (card #1): the four-wheel car on its suspension, `dt14dof`, is built in MATLAB with its tests and its demo. Three functions in `Functions/dt14dof_MATLAB/`: `fcn_VD_dt14dofParameters` (the car), `fcn_VD_dt14dofDerivatives` (24 states, section 3.1 of `Documents/Documentation_VDClass_FourWheelSuspension.md`), `fcn_VD_dt14dofRK4` (called like `fcn_VD_dt7dofRK4`, but the place on the map comes FIRST in the states). Demo: `script_demo_VD_dt14dofSuspension`, seven panels: Sean's five, a car with a very high center of mass (Claude's addition), a summary. Sean's question "does a wheel lift?": no; the lightest tire keeps 1.2 kN.
Files touched: committed and pushed on `claude/2026-12-28-after-release`. The full suite passed on W193 (2026-12-30 11:11: 227 other tests, 31 demo cases). On W156: all 230 function tests passed (11:33), and for the new demo the menu test's list, text and own cases (20033) and the hidden panel check; the menu cases of the other 31 demos have not run since it was added. After the Simulink work (22:42): the tests of the four dt14dof functions and of the model, the comparison script, the stale-copy test, the menu test's list and case 20010, and the hidden panel check of the changed demo passed; the full suite has not run since. Not ready to merge: T032, T034, T035.
Running now: nothing.
Next step: Sean's answers to T032, T034, T035, Q436 and Q437. Once all three demos are approved: the full suite, then a merge request. Without Sean: W189 (the list of template failures by kind, read only).
Open questions: Q436 (two more such sentences, in earlier panels of the half-car demos), Q437 (one in the last panel of the MATLAB and Simulink demo).
Waiting on the user: T032, T034, T035, Q436, Q437; a review of `delete_ready.txt` (7 entries, all Claude's own copies).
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
- Edit scripts for records: stop when the result holds a dollar sign and a digit (L039). The kit's guard refuses a script typed into a shell command: use Edit, or a `claudeRun_` file.
- Models that read the base workspace run from a script's top level, not inside a function. Python is not installed here.

## Worth knowing
- Both quarter-cars take 1 ms steps inside (D338); the step is set by the road's edges, not the car's frequencies. The quarter-car demo's stored runs were made with 0.25 ms, so its approved numbers stay.
- Estimated, not from data: the brush friction's exponent and speed scale, the Magic Formula's q1, the friction peak 1.15, the ABS thresholds, the relaxation length, the friction map's sensor error, the body's mass and its roll and pitch inertias. Nothing has been compared with measured tire or car data.
- The thesis PDF in `LargeData/References/` is git-ignored; the repo is public: never commit it.
- Small things seen, not fixed: the README's look-ahead tuning GIF shows results from before the tire change (left on purpose, W176); the seven demos sped up last (2, 8, 17, 18, 19, 22, 23 in the menu before VDClass_2026_12_28; since then up to three higher) were not run by Sean since.
