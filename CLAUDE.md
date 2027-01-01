# VDClass   (project code VDCLS)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-03. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): creates branches, merges into main, approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker:  VDClass**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role:  VDClass·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)" and "Edit(/<path>)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). The deny rules stop Claude's file tools and common shell reads (cat, type); the rule in the global CLAUDE.md covers everything else (scripts, MATLAB). Delete this section only if the repo has no such files. -->
- <path from the repo root>: <why, in a few words: e.g. access codes; student data>

## Git
- **Git mode: branch mode** (D025, Sean 2026-12-03 11:14: "(A) for now")   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json; .claude/settings.owner-commits.json is the kit's copy of the "owner commits" version. add_kit_to_repo.ps1 -GitMode owner already used it; to switch to owner commits later, the repo owner copies it over settings.json. Details: skill git-workflow. -->
- **HARD RULE: no merge before the demo is approved** (L036, D269; Sean, 2026-12-22 8:51 PM: "there should be no merges until demo items of the code being merged have been completed and approved"; why: "Past demo results have shown that merge requests prior to demo check-offs have pushed incorrect code implementations"). Before Claude posts a merge request (or its link or its copy/paste box), every change of behavior in the branch has a demo item that shows its effect, Sean has been shown that item, and Sean has approved it in the chat; the merge request lists each change with its demo item and the approval (Q- or D-ID). Passing tests are not a demo check-off, and approval of an older demo does not cover new code. Until then: commit and push the `claude/` branch only, and say "not ready to merge: waiting for the demo". If a change seems to have nothing to show (records, a rename), Claude asks Sean, and does not decide it alone. The kit's merge checklist and the skill `git-workflow` do not override this.
- Commit requests (L002; Sean 2026-12-05 10:43: "commit requests should include a copy/paste box available within the chat interface, where the first line is the commit summary. Sean will cut/paste the first line into the commit details, so only one copy/paste is needed out of Claude"): every time Claude asks Sean to commit, the whole message goes in ONE code block in the chat, summary line first, then the description, ending with the Co-Authored-By line. The file list to tick goes outside the block. The file in the commits folder is kept as well.
- Releases: the demo's revision history is full notes until the release, one line after it. Claude cuts the entry into `Documents/Documentation_VDClass_ReleaseNotes.md` as the last commit before asking for the release (D135; `README.md` "Release notes"). The notes for GitHub are in Markdown, with an emoji at the start of each section heading (L023).
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) `LargeData/` is backed up by the repo owner, by hand, to OneDrive: `\\IVSG\GitHubMirror\VehicleSimulations\ChassisModels\VDClass` (Sean, 2026-12-22 6:23 AM); Claude reminds them after major data changes and weekly.

## Purpose
Vehicle chassis simulation library (MATLAB and Simulink, point mass to dt7dof), used mainly for research; 2026 is its first use for classwork (D022, full text in `README.md` "About The Project"). Guiding question: what makes it easier for people who need to simulate (and a little, automate) a vehicle? Controllers and their tuning stay simple, only enough to exercise the simulation tools; advanced steering control lives in other IVSG repos.
VDClass is the lowest level of vehicle simulation, and its signals run both ways: forward (inputs to motion) and backward (motion to inputs, capability, points of no return). Its core is maneuver envelopes, transforms, and a plainly exposed, vectorizable Runge-Kutta solver (D039, D040; `README.md` "Running the arrows backward").

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (handoff and queue are printed at session start by the hook in `.claude/settings.json`).
- Paths on this computer (where this repo is, Claude's work folder `Project_VDClass`, GitHub Desktop's git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_VDClass_<topic>.md`.
- Demo explanations (D114, D376): `Documents/Documentation_VD_DemoExplanation_<topic>.md` and pictures `Images/DemoExplanation_<topic>_<what>.png`, with `<topic>` exactly as in `script_demo_VD_<topic>.m`; one per menu demo: what to notice panel by panel, the design questions and choices, what is left out on purpose; it points to the technical doc for details (W082).
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- <how to run the demo>
- <how to run the full test suite>
- <any rebuild / batch command>

## Layout (only what differs from the profile's standard)
- `DemoScripts/`: every demo script except the main `script_demo_VD.m`, which stays at the root (Sean, 2026-12-09 4:06 PM). On the path through `ProjectFolders`; the menu runs them by name, from the root folder. The one list of demos is `demoList` in `script_demo_VD.m` (D381); `fcn_VD_demoRunExample` reads it there.

## Single sources ("one list in one place")
- <what list>: <the one function or file that holds it, and its EDIT HERE block>   <!-- Other files point to the list instead of copying it (example: "what never goes to the student repo: README.md, 'What stays in this repo'"). -->

## Conventions for this repo
- Units and coordinates: `README.md` guidelines C1 (ISO body axes, ENU map, SI units), C2 (signs), C9 (station-transverse: t positive left of the reference centerline, D070).
- `Images/` is for keeps (L024, Sean 2026-12-14): only images that a README or document uses, each named after that use (for example `DemoExplanation_tires_lastFrame.png`), never after a W-item, since W numbers may be reset. Images for review go in `Project_VDClass\scratch\` and are posted in the chat; one moves to `Images/`, under its use's name, only when a document keeps it.
- Demo figures: solid lines only, never dotted or dashed (L037, Sean 2026-12-22 9:38 PM: "Avoid dotted lines (this should be a general rule in demos)"). Why (Sean, 2026-12-23 4:39 AM): they confuse most beside other curves, and "are especially confusing in XY plotting as they look like lane markings". Approved exception: the planned route on the map in the campus drive demo, drawn by PlotRoad (D289). Curves differ by color, and by width where they lie on top of each other; one thing keeps one color through all panels of a demo. A setting being compared (a gain, a preview) is shown in every step, in the same place and format.
- A demo opens within a few seconds (L041, Sean 2026-12-23 5:27 AM: "The code needs to load pre-saved data - don't make user wait more than a few seconds to see a demo starting, if that can be helped"). Slow runs are done once and kept with `fcn_VD_demoStoredResults` in `Data/demoData_<topic>.mat`; the menu test sets `demoRecompute = true`, so the stored results are checked against the code.
- A demo speaks of what it shows (L042, Sean 2026-12-30 2:57 PM: "demos - especially conclusions - should emphasize what they actually show, and avoid discussion of items that are not shown"). Each point of a last panel names something an earlier panel showed, with its number. No "what is missing", and nothing about real cars that the demo did not compare. What a demo leaves out, and why, goes in its explanation page.
- A demo moves on by itself, quickly (L044, Sean 2027-01-01: "no need to play the sequence 5 times"; a still panel "should only be about 3 seconds. If the user wants to read in detail, they can pause"). Each sequence plays once, unless Sean asks for a repeat (the demos of halfCarPitch and dt14dofSuspension: at most three times); a still panel stays about 3 seconds.
- Asking Sean to look at a demo (L043, Sean 2026-12-31): give its number in the menu, read from `fcn_VD_demoRunExample('examples')` just then, beside its script's name ("Demo 11, `script_demo_VD_halfCarPitch`"), since Sean usually has the menu open. In files, only the name: the numbers change when a demo is added.
- Words: a "lag" is a pure delay; what an actuator or a tire adds is its "dynamics" (L038, Sean 2026-12-22 9:38 PM: "Technically, this is not steering lag - lag usually implies pure delays. This is steering dynamics.").
- Docs are GitHub-ready previews (L013, Sean 2026-12-08 12:09): a design or review `.md` embeds each figure where its text discusses it, `![what it shows](../Images/<name>.png)`, with the image committed in `Images/`. Results for review, above all image-heavy ones, are gathered in one such file and linked from the chat, instead of describing charts in words. Shown by both VS Code's preview and the Claude app's file pane (tested 2026-12-08).
- Simulink follows MATLAB (L032, Sean 2026-12-20 12:47 AM): at every Simulink choice (block contents, parameters, signal forms), pick what matches the MATLAB function's behavior, so the MATLAB vs Simulink (Runge-Kutta) comparisons keep testing both. Shared dt7dof subsystems are Subsystem References, one file each (D231): fix the file, never a copy.
- Paths vs trajectories (D018, full text in `README.md` guideline C8): a variable named `...Path` is `[X Y(Z)]` with no time; a variable named `...Trajectory` always has time as its first column, `[t X Y(Z)]`, strictly increasing. Never call a time-free series a trajectory.

## Related repos
- **HARD RULE: ask Sean before any request to another repo** (L040, Sean 2026-12-23 4:56 AM: "do not ask other repos for changes without checking with Sean first"). Claude shows Sean what would be asked, of which repo, and why; the request file (or a message to that repo's session) is written only after Sean's yes in the chat. The skill `change-requests` does not override this. A receipt answering another repo's request is not a request.
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- <repo>: <how this one depends on it>

## Glossary
- path: ordered points `[X Y(Z)]`; the order gives the direction, the values give positions; no time (README C8).
- trajectory: a time-space series `[t X Y(Z)]`, time first and strictly increasing (README C8).
- station: distance along a reference path from its start; always measured on a named reference path.

## Gotchas
- <one line each, with its L- or D-ID>
- Commits always `git commit -F <commit-message file>`, records too; never `git commit -m`, which is not pre-approved and stopped the 2026-12-11 overnight batch for 9 hours on a permission prompt (L021).
- `Installer/fcn_DebugTools_autoInstallRepos.m` changes whenever Sean runs the DebugTools install; that is normal, and it is committed with everything else (L011, Sean 2026-12-06 00:05).
- Test scripts load data as `fullfile(pwd,'Data',...)` (103 uses in 41 files, 2026-12-11), so they run from the repo root, as `script_demo_VD.m` and the release test do; `run('<path to a test>')` changes folder and fails to find the data. Closed B003 this way rather than changing 41 files.
- Time slips (L008, Sean 2026-12-05 09:32): a time written less than 5 minutes off the clock is fixed without reporting it. A slip of 5 minutes or more, or one that puts messages or entries out of order, is still reported. Why: the times let Sean see when messages were posted after a long absence and point back to a message; for that, being exact to the minute does not matter, as long as the order is right. The clock is still read before writing any time (L001).
