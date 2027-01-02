% script_test_fcn_VD_demoRunExample.m
% tests fcn_VD_demoRunExample: the list of demos the menu in
% script_demo_VD.m is built from; printing an example's commands; running
% them in the base workspace; demos not built yet run nothing (W033, D071,
% D072).
%
% Run it from the repo's root folder: the demos load files from Data.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * First write (W033 round 1)
%   % * Every demo is a script; the echo is short; new tests for the
%   %   closed-loop workflow demo and the controller demo's saved results
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * Tests for the built demos (20008 to 20013), including tires (20012)
%   %   and assessment (20013)
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * Workflow 3a and 3b (20014, 20015) replace the old controller demo's
%   %   saved-search test (20007), now off the menu
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * The plotting demo (20016, W051): 17 tiles, and the tire forces
%   %   found after the run agree with the run's lateral acceleration
%   % * 20004 allows every demo to be built (plotting was the last one)
%   % * The work-zone gravel demo (20017, W061): its runs agree with the
%   %   study's results (2026-12-08) and its claims follow them
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * The demo scripts now live in DemoScripts/: 20001 checks each one
%   %   is there, and 20002 reads them there
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * The map-to-drive demo (20018, W096); its three windows have names
%   %   and stay where they are when it runs again (W105, B014)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * The demos play as panels (W109): the maneuvers case checks the
%   %   paths and cases the demo keeps, not lines in axes it no longer
%   %   leaves; the plotting case walks the panels to find its 17 tiles
%   % * TEST 20002 allows a demo's own stored runs, one save to
%   %   Data/demoData_<topic>.mat, and nothing else (W128, MF16)
%   % * TEST 20010 checks all five models of the RK4-vs-Simulink demo (W069)
%   % * TEST 20018: the map-to-drive demo is now panels in one figure, the
%   %   navigator's, reused on a second run, not three windows (W110);
%   %   every map panel shows its map picture, the others none (Sean,
%   %   T006: "the maps are missing"; fcn_INTERNAL_mapDrawnShare)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20002: demo 9 hands its copy to fcn_VD_vehicleParameterWindow (W127)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * The plotting demo's check steers wheel slots 1 and 4 (FL, FR),
%   %   README C5's order (W018, D223)
%   % * TEST 20019: the brake-and-swerve and low-friction-patch demos
%   %   run, and their split friction acts on the side the narration says
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20012 reads the tires demo's new results (D244: one tire, per
%   %   newton of load; the g-g plot for every library model)
%   % * steeringActuatorDynamics is on the list and built; TEST 20020: the steering-actuator
%   %   demo runs and its numbers say what its narration says (W010)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20012: the brush meets the peak in braking; its cornering peak
%   %   is lower (friction falling with sliding speed, Q321)
%   % * TEST 20020: the steering-actuator demo's three panels (Q344)
%   % * TEST 20023: the friction-from-moment demo (W142)
%   % * TEST 20001: groups by topic; each explanation gives its demo's
%   %   menu title (W152)
%   % * TEST 20024: the tuning-with-dynamics demo (W149); 20010 and 20023:
%   %   the new Simulink panel (W150) and the map (D275)
%   % * TEST 20020, 20023, 20024: the stored results are computed again and
%   %   compared (fcn_VD_demoStoredResults)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%   % * Every demo's steps are looked at: no dotted or dashed line (W147)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * rk4VsSimulink: checks the new panel's runs (W135)

%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * Eight demos that now load stored results are computed again here,
%   %   and their files must still match (fcn_INTERNAL_runComputedAgain)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20026: the last-moment swerve demo (W159)
%   % * TEST 20027: the several-objects demo (W159)
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20028: the wheel-on-spring demo (W180)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20028: now the quarter-car demo (D320), with its lift-off
%   %   moments and the damper's stroke (D321), and the flights of its
%   %   extreme road (D323), and what panels 6 to 8 say about a flexible
%   %   and round tire and a pivot arm (D326)
%   % * TEST 20029: the vehicle-drawings demo (W185)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20030: the road-surfaces demo (W190)
%   % * TEST 20028: also the quarter-car demo's new panel 9 (W190, Q421)
%   % * TEST 20031: the half-car demo (W187)
%   % * TEST 20028: the quarter-car demo's stored runs are computed again
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20033: the four-wheel car on its suspension (W156)
%   % * TEST 20010: dt14dof is the sixth model (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST 20035: the swing-arm demo (W157)
%   % * TEST 20010: swing arms in both tools (W157, Q447), and the roll axis (W197)
%   % * TEST 20036: the roll axis demo (W197)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * TEST case 20037: the speed control demo (W200)
%   % * Every case runs on its own: the list of demos is made in the setup,
%   %   and 20015 loads 20014's numbers from Data/testData_trackOneSetting.mat
%   % * Every demo's panels are checked: each text starts with the panel's
%   %   number, and each axis label gives its unit in square brackets (W189)
%   % * The demos play without their waiting times (fcn_INTERNAL_playDemo)
%   % * TEST case 20038: the vehicle's parameters, now in panels (W205); TEST
%   %   case 20039: the speed planner demo (W204); TEST case 20040: parking (W198);
%   %   TEST case 20041: the washboard (W194)
%   % * BUG case 90001: a demo must not fill a variable that another demo left
%   %   in the workspace (B025)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
% Every case below runs on its own after this section: what several cases
% need is made here, and no case uses a variable of another case
close all
examples = fcn_VD_demoRunExample('examples');   % the list of demos
names = {examples.Name};                        % and their names

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1 (1XXXXXX: DEMO cases)
%% DEMO case: the list of demos, as the menu shows it
figNum = 10001;
titleString = sprintf('DEMO case: the list of demos, as the menu shows it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

examples = fcn_VD_demoRunExample('examples');
for ith_example = 1:numel(examples)
	fprintf(1, '   %2d  %-28s %-20s %s\n', ith_example, examples(ith_example).Group, ...
		examples(ith_example).Name, examples(ith_example).Title);
end
assert(isstruct(examples) && numel(examples) >= 1);

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: every demo has a unique name, a group, a title and a page
figNum = 20001;
titleString = sprintf('TEST case: every demo has a unique name, a group, a title and a page');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(numel(unique(names)) == numel(names));
assert(~any(ismember(names, {'examples', 'last'})));   % the reserved words
for ith_example = 1:numel(examples)
	thisExample = examples(ith_example);
	assert(strlength(thisExample.Group) > 0 && ~isempty(thisExample.Title));
	assert(islogical(thisExample.IsInteractive));
	assert(~isempty(thisExample.RunTime));   % the menu shows it
	% Every demo is one script, which exists; what users copy is its name
	assert(startsWith(thisExample.Script, 'script_demo_VD_'));
	assert(isfile(fullfile('DemoScripts', [thisExample.Script '.m'])), 'Missing script in DemoScripts: %s', thisExample.Script);
	assert(isequal(thisExample.Commands, {[thisExample.Script ';']}));
end
% Every demo script is on the list, and every row of it was read
demoFiles = erase({dir(fullfile('DemoScripts', 'script_demo_VD_*.m')).name}, '.m');
assert(isequal(sort(demoFiles), sort({examples.Script})));
% Each group's demos stand together (D273)
groupChanges = sum([examples(2:end).Group] ~= [examples(1:end-1).Group]);
assert(groupChanges == numel(unique([examples.Group])) - 1);
% Every demo's explanation gives the demo's title as the menu does
% and is named exactly after the demo's script (D376)
explanationFiles = string({dir(fullfile('Documents', 'Documentation_VD_DemoExplanation_*.md')).name});
for ith_example = 1:numel(examples)
	explanationName = [strrep(examples(ith_example).Script, 'script_demo_VD_', 'Documentation_VD_DemoExplanation_') '.md'];
	assert(any(explanationFiles == explanationName), 'No explanation found: %s', explanationName);
	explanationText = fileread(fullfile('Documents', explanationName));
	assert(contains(explanationText, ['`DemoScripts/' examples(ith_example).Script '.m`']));
	assert(contains(explanationText, ['(menu: "' examples(ith_example).Title '"']), ...
		'%s does not give its demo''s menu title: %s', explanationName, examples(ith_example).Title);
end
% These demos are on the list
for builtName = ["modelLadder" "workflowOpenLoop" "workflowClosedLoop" "rk4VsSimulink" "maneuvers" "tires" "assessment" "trackOneSetting" "tuneLookAhead" "brakeAndSwerve" ...
		"lowFrictionPatch" "maneuverEnvelopes" "lastChance" "vehicleParameters" "plotting" "workZoneGravel" "osmRouteDrive" ...
		"steeringActuatorDynamics" "tireRelaxation" "ABS" "frictionFromMoment" "steeringControllerWithDynamics" "lastMomentSwerve" "severalObjects" "quarterCar" "vehicleDrawings" "roadSurfaces" ...
		"halfCarPitch" "halfCarRoll" "dt14dofSuspension" "antiRollBar" "swingArmPitch" "rollAxis" "speedControl" "speedPlanner" "parking" "washboard"]
	assert(any(strcmp(names, builtName)));
end

%% TEST case: no demo writes to the committed vehicle file
figNum = 20002;
titleString = sprintf('TEST case: no demo writes to the committed vehicle file');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The vehicle-parameter demo opens its window on a copy in tempdir, and the
% copy is what it hands to fcn_VD_vehicleParameterWindow (whose Save writes it)
thisExample = examples(strcmp(names, 'vehicleParameters'));
allCommands = fileread(fullfile('DemoScripts', [thisExample.Script '.m']));
assert(contains(allCommands, 'tempdir') && contains(allCommands, 'copyfile'));
assert(contains(allCommands, 'fcn_VD_vehicleParameterWindow(demoVehicleFile'));
% No demo script saves anything, except the controller demo's save switch,
% which is off unless someone turns it on (for the repo owner), and a
% demo's own stored runs: one save to runsFile, which is
% Data/demoData_<topic>.mat (Sean, 2026-12-17, MF16: store the runs and
% load them, simulating only when the file is missing)
for ith_example = 1:numel(examples)
	scriptText = fileread(fullfile('DemoScripts', [examples(ith_example).Script '.m']));
	numSaves = numel(strfind(scriptText, 'save('));
	flagOwnRunsOnly = numSaves == 1 && contains(scriptText, 'save(runsFile,') ...
		&& ~isempty(regexp(scriptText, 'runsFile = fullfile\(''Data'', ''demoData_\w+\.mat''\)', 'once'));
	assert(numSaves == 0 || contains(scriptText, 'if flag_saveThisRun') || flagOwnRunsOnly, ...
		'Demo %s saves a file', examples(ith_example).Name);
end

%% TEST case: printing only shows the commands and runs nothing
figNum = 20003;
titleString = sprintf('TEST case: printing only shows the commands and runs nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'clear gapEither');
[~, echoText] = fcn_VD_demoRunExample('lastChance', Run=false);
assert(contains(echoText, 'script_demo_VD_lastChance;'));
assert(contains(echoText, examples(strcmp(names, 'lastChance')).Title));
assert(contains(echoText, examples(strcmp(names, 'lastChance')).RunTime));
assert(~evalin('base', 'exist(''gapEither'', ''var'')'));
% Short: the script's own code is not printed (Sean, 2026-12-05 23:45)
assert(~contains(echoText, 'fcn_VD_maneuverEnvelopesPointOfNoReturn'));
assert(numel(strfind(echoText, newline)) < 15);

% 'last' gives the same text again
[~, lastText] = fcn_VD_demoRunExample('last');
assert(isequal(lastText, echoText));

%% TEST case: the last-chance demo runs by itself and gives step 8's numbers
figNum = 20005;
titleString = sprintf('TEST case: the last-chance demo runs by itself (W042)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('lastChance');
fcn_INTERNAL_assertSolidLines('lastChance');
gapEither = evalin('base', 'gapEither');
gapBraking = evalin('base', 'gapBraking');
gapSteering = evalin('base', 'gapSteering');
assert(isequal(size(gapEither), [2 18]));
assert(all(isfinite(gapEither), 'all'));
% The last chance is the closer of the two ways out
assert(max(abs(gapEither - min(gapBraking, gapSteering)), [], 'all') < 1E-9);
% Wet needs more room than dry at every speed
assert(all(gapEither(2,:) >= gapEither(1,:) - 1E-9));
close(1);

%% TEST case: the closed-loop workflow demo runs and passes its assessment
figNum = 20006;
titleString = sprintf('TEST case: the closed-loop workflow demo runs and passes its assessment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');   % no waiting between its steps
fcn_INTERNAL_playDemo('workflowClosedLoop');
fcn_INTERNAL_assertSolidLines('workflowClosedLoop');
evalin('base', 'clear demoPauseSeconds');
errorSummary = evalin('base', 'errorSummary');
assert(evalin('base', 'flagPassAll'));
assert(errorSummary.MaxAbs > 0.05 && errorSummary.MaxAbs < 1);   % it tracks, not perfectly
% One figure only, the one the story is told on
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);

%% TEST case: the model ladder: point mass = kinematic bicycle; st2dof turns less
figNum = 20008;
titleString = sprintf('TEST case: the model-ladder demo runs; its first two rungs agree');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('modelLadder');
fcn_INTERNAL_assertSolidLines('modelLadder');
evalin('base', 'clear demoPauseSeconds');
assert(evalin('base', 'gapKinematic') < 1E-9);                 % rungs 1 and 2 are the same model
assert(abs(evalin('base', 'endGap')) > 1);                     % st2dof ends well apart at 20 m/s
assert(abs(evalin('base', 'endGapLow')) < 0.1);                % and nearly together at 5 m/s
assert(evalin('base', 'peakSt2dof') < evalin('base', 'peakKinematic'));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);

%% TEST case: the open-loop workflow: the plan lands short and stays there
figNum = 20009;
titleString = sprintf('TEST case: the open-loop workflow demo runs; st2dof lands off the plan');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('workflowOpenLoop');
fcn_INTERNAL_assertSolidLines('workflowOpenLoop');
evalin('base', 'clear demoPauseSeconds');
% The plan itself is the reference path: the kinematic bicycle under the
% planned steering ends exactly one lane over
replayKinematic = evalin('base', ['fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, [0 endTime], plannedSteering, ' ...
	'struct(''U'', speed, ''L'', vehicleParameters.DistancesWheelbase), -1);']);
assert(abs(replayKinematic(end,2) - evalin('base', 'laneWidth')) < 0.01);
% st2dof lands short, in the new lane, and is not corrected
offsetAtEndOfChange = evalin('base', 'offsetAtEndOfChange');
assert(offsetAtEndOfChange < -0.5 && offsetAtEndOfChange > -evalin('base', 'laneWidth')/2);
assert(abs(evalin('base', 'offsetAtEnd') - offsetAtEndOfChange) < 0.05);
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);

%% TEST case: RK4 and Simulink agree; the coarse step does not
figNum = 20010;
titleString = sprintf('TEST case: the RK4-vs-Simulink demo runs; the two tools agree');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_runComputedAgain('rk4VsSimulink');
fcn_INTERNAL_assertSolidLines('rk4VsSimulink');
evalin('base', 'clear demoPauseSeconds');
% All six models (W069, W156): every pair agrees within the tolerance
demoComparisons = evalin('base', 'comparisons');
assert(numel(demoComparisons) == 6);
assert(max(abs(demoComparisons(6).MATLAB(:,13))) > 0.01);     % dt14dof leans, so its suspension is in use
assert(all([demoComparisons.MaxDifference] < fcn_VD_getTestTolerances('MATLABvsSimulink')));
assert(evalin('base', 'maxDifferenceCoarse') > 1E-3);        % the coarse step really differs
% dt14dof braking, without and with swing arms: the arms take most of the pitch,
% in both tools (W157, Q447)
armRunsHere = evalin('base', 'armComparisons');
assert(all([armRunsHere.MaxDifference] < fcn_VD_getTestTolerances('MATLABvsSimulink')));
assert(armRunsHere(1).AngleSimulink(end) > 1.2 && armRunsHere(2).AngleSimulink(end) < 0.2);            % deg, pitch
axisRunsHere = evalin('base', 'axisComparisons');
assert(all([axisRunsHere.MaxDifference] < fcn_VD_getTestTolerances('MATLABvsSimulink')));
assert(axisRunsHere(2).AngleSimulink(end) < 0.75*axisRunsHere(1).AngleSimulink(end));               % roll
% With a steering actuator, three models, and it does change the steering (W150)
actuatorRuns = evalin('base', 'actuatorComparisons');
assert(numel(actuatorRuns) == 3);
assert(all([actuatorRuns.MaxDifference] < fcn_VD_getTestTolerances('MATLABvsSimulink')));
assert(all(arrayfun(@(run) max(abs(run.Command - run.SteeringSimulink)), actuatorRuns) > 1E-3));
% st5dof and dt7dof: the public solvers, inputs held per step, differ
% visibly but by less than 0.1 (W066 b)
heldDifferences = [demoComparisons(4:5).HeldMaxDifference];
assert(all(heldDifferences > 1E-3 & heldDifferences < 0.1));
% dt7dof with inputs from a table: the tools agree at every time step, a
% step of 0.02 s moves the car far more than the tool does, and the lower
% steering limit is reached in both tools (W135)
tableRuns = evalin('base', 'tableRuns');
assert(all([tableRuns.MaxDifference] < fcn_VD_getTestTolerances('MATLABvsSimulink')));
assert(tableRuns(3).YStepDifference > 0.1 && tableRuns(3).YStepDifference > 1E5*tableRuns(3).YToolDifference);
limitRun = evalin('base', 'limitRun');
assert(limitRun.MaxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
assert(max(abs(limitRun.SteeringMATLAB)) == limitRun.Limit && max(abs(limitRun.SteeringSimulink)) == limitRun.Limit);
assert(isempty(getenv('MATLABFLAG_VD_FLAG_CHECK_INPUTS')) || ~strcmp(getenv('MATLABFLAG_VD_FLAG_CHECK_INPUTS'), '0')); % the demo puts the input checks back
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);
bdclose('all');

%% TEST case: the maneuvers demo draws every standard path and test case
figNum = 20011;
titleString = sprintf('TEST case: the maneuvers demo draws every standard path and steering case');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('maneuvers');
fcn_INTERNAL_assertSolidLines('maneuvers');
evalin('base', 'clear demoPauseSeconds');
[~, ~, allPathNamesHere] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
[~, allCaseNamesHere] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
% One result per path and per case, each made by its own call (the demo
% plays them as panels, so it keeps the results, not axes, W109)
referencePathsHere = evalin('base', 'referencePaths');
testCasesHere = evalin('base', 'testCases');
assert(numel(referencePathsHere) == numel(allPathNamesHere));
assert(numel(testCasesHere) == numel(allCaseNamesHere));
assert(all(cellfun(@(p) size(p,2) == 2 && size(p,1) >= 2, referencePathsHere)));
assert(all(cellfun(@(c) isfield(c, 'SteeringInputsVsTime'), testCasesHere)));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the tires demo: same slope, brush saturates at friction x load
figNum = 20012;
titleString = sprintf('TEST case: the tires demo runs; the brush tire levels off at friction x load');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('tires');
fcn_INTERNAL_assertSolidLines('tires');
evalin('base', 'clear demoPauseSeconds');
% The runtime panel's claim, "most of a library call is the MATLAB code
% around" the equations: only the claim, since times change at every run
runtimesHere = evalin('base', 'runtimes');
assert(all(runtimesHere.EquationShares > 0 & runtimesHere.EquationShares < 0.5));
assert(all(runtimesHere.EquationsMany < runtimesHere.EquationsFour));   % "many tires at once take less time each"
% (Since 2026-12-21, D244: one tire, every force per newton of load)
frictionsHere = evalin('base', 'frictionCoefficients');
anglesHere = evalin('base', 'slipAngles');            % rad
linearHere = evalin('base', 'linearCurves.Lat');      % Fy/Fz
brushHere = evalin('base', 'brushCurves');            % one per friction
% The braking peak is 1.15 x friction x load (within 1 percent). The
% cornering peak is lower but still above friction x load, and past it the
% force falls (friction that falls with sliding speed, Svendenius 2003,
% eq. 4.14)
peakRatioHere = evalin('base', 'tireFront.PeakOverSliding');
for ith_friction = 1:numel(frictionsHere)
	lateralSizes = abs(brushHere{ith_friction}.Lat);
	assert(abs(max(abs(brushHere{ith_friction}.Lon)) - peakRatioHere*frictionsHere(ith_friction)) < 0.01*frictionsHere(ith_friction));
	assert(max(lateralSizes) > 1.02*frictionsHere(ith_friction) && max(lateralSizes) < peakRatioHere*frictionsHere(ith_friction));
	assert(lateralSizes(end) < max(lateralSizes));
end
% At small slip angles the two models agree (same cornering stiffness).
% The brush force is the linear force times (1 - Psi + Psi^2/3), Psi =
% Ca tan(alpha)/(3 mu Fz): about 0.6 percent low at 0.1 deg, 3 at 0.5 deg
smallAngles = abs(anglesHere) <= 0.1*pi/180 + 1E-12;
assert(max(abs(brushHere{1}.Lat(smallAngles) - linearHere(smallAngles))) < 0.01*max(abs(linearHere(smallAngles))) + 1E-12);
% Positive slip angle gives negative lateral force in both (README C2)
assert(all(sign(brushHere{1}.Lat(anglesHere > 0)) == -1) && all(sign(linearHere(anglesHere > 0)) == -1));
% Braking while turning: the brush tire never leaves the friction circle,
% and its lateral force falls; the linear tire leaves it
modelsHere = evalin('base', 'libraryModels');
combinedHere = evalin('base', 'combinedForces');
brushCombined = combinedHere{strcmp(modelsHere, 'brush')};
linearCombined = combinedHere{strcmp(modelsHere, 'linear')};
anchorFrictionHere = evalin('base', 'anchorFriction');
assert(all(vecnorm(brushCombined, 2, 2) <= peakRatioHere*anchorFrictionHere*(1 + 1E-9)));   % inside the peak circle
assert(abs(brushCombined(end,2)) < abs(brushCombined(1,2)));
assert(max(vecnorm(linearCombined, 2, 2)) > 1.5*anchorFrictionHere);
% The 10 percent angle is inside the sweep and below the dry peak's angle
tenPercentHere = evalin('base', 'tenPercentAngle');
assert(tenPercentHere > 0 && tenPercentHere < evalin('base', 'brushPeaks(2,1)'));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);

%% TEST case: the assessment demo: one call gives what the single calls gave
figNum = 20013;
titleString = sprintf('TEST case: the assessment demo runs; fcn_VD_driverAssessment agrees with the single calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('assessment');
fcn_INTERNAL_assertSolidLines('assessment');
evalin('base', 'clear demoPauseSeconds');
testResultsHere = evalin('base', 'testResults');
singlePasses = evalin('base', '[flagPassLateral flagPassTight flagPassSettled flagPassArrival flagPassAngle flagPassRate]');
singleMaxima = evalin('base', '[maxLateral NaN maxSettled maxArrival maxAngle maxRate]');
assert(numel(testResultsHere) == 6);
assert(isequal([testResultsHere.FlagPass], singlePasses));
judgedMaxima = [testResultsHere.MaxAbsValue];
compared = ~isnan(singleMaxima);
assert(max(abs(judgedMaxima(compared) - singleMaxima(compared))) < 1E-9);
% The strict test fails on purpose, the others pass, so the run fails
assert(isequal(singlePasses, [true false true true true true]));
assert(~evalin('base', 'flagPassAll'));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);

%% TEST case: Workflow 3a: one setting tracks the lane change at a held speed
figNum = 20014;
titleString = sprintf('TEST case: the one-setting demo runs; the speed holds; error and rate are inside the limits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('trackOneSetting');
fcn_INTERNAL_assertSolidLines('trackOneSetting');
evalin('base', 'clear demoPauseSeconds');
peakErrorA = evalin('base', 'peakError');
peakRateA = evalin('base', 'peakRate');
speedRangeA = evalin('base', 'speedRange');
assert(peakErrorA > 0.2 && peakErrorA < 1);         % tracks, not perfectly, inside the 1 m limit
assert(peakRateA > 1 && peakRateA < 30);            % inside the 30 deg/s limit
assert(speedRangeA(1) > 24.5 && speedRangeA(2) < 25.5);   % the drive torque holds 25 m/s
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close(1);
% The two numbers are kept in a file, so that the next case can run without
% this one (Sean, 2027-01-01). A file that no longer matches is rewritten,
% and this case fails once, so that the file cannot go stale unseen
oneSettingFile = fullfile('Data', 'testData_trackOneSetting.mat');
flagFileMatches = false;
if isfile(oneSettingFile)
	storedOneSetting = load(oneSettingFile, 'peakErrorA', 'peakRateA');
	flagFileMatches = abs(storedOneSetting.peakErrorA - peakErrorA) < 1E-6 && abs(storedOneSetting.peakRateA - peakRateA) < 1E-6;
end
if ~flagFileMatches
	save(oneSettingFile, 'peakErrorA', 'peakRateA');
end
assert(flagFileMatches, ['%s was missing or no longer matched the demo''s results, and was written again: ' ...
	'run this test again, then commit the file'], oneSettingFile);

%% TEST case: Workflow 3b: the search, its front, and 3a's setting on it
figNum = 20015;
titleString = sprintf('TEST case: the tuning demo runs; 3a''s run is one of its dots; the front passes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
startTime = tic;
fcn_INTERNAL_playDemo('tuneLookAhead');
fcn_INTERNAL_assertSolidLines('tuneLookAhead');
fprintf(1, '   tuneLookAhead took %.0f s\n', toc(startTime));
evalin('base', 'clear demoPauseSeconds');
searchTimesB = evalin('base', 'searchTimes');
searchGainsB = evalin('base', 'searchGains');
peakErrorsB = evalin('base', 'peakErrors');
peakRatesB = evalin('base', 'peakRates');
assert(numel(peakErrorsB) == 65);
assert(evalin('base', 'numPassing') >= 10);
assert(numel(evalin('base', 'passingFront')) >= 5);
% Workflow 3a's setting is a dot of 3b's grid, with the same two numbers.
% They are loaded; the case above checks the file against a new run
oneSetting = load(fullfile('Data', 'testData_trackOneSetting.mat'), 'peakErrorA', 'peakRateA');
[~, settingA] = min(abs(searchTimesB - 0.75) + abs(log10(searchGainsB) + 1.25));
assert(abs(peakErrorsB(settingA) - oneSetting.peakErrorA) < 1E-6);
assert(abs(peakRatesB(settingA) - oneSetting.peakRateA) < 1E-6);
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the plotting demo: 17 functions, each in its own tile
figNum = 20016;
titleString = sprintf('TEST case: the plotting demo: every plotting function draws into its own tile (W051)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('plotting');
fcn_INTERNAL_assertSolidLines('plotting');
evalin('base', 'clear demoPauseSeconds');
% One figure, the navigator's; the 17 functions are spread over its panels
% as tiles (W109), so each panel is shown in turn and every tile titled
% with a plotting function is collected; each holds at least one line
figureList = findall(groot, 'Type', 'figure');
assert(numel(figureList) == 1);
navigatorState = getappdata(figureList(1), 'demoPanelsState');
previousPanelButton = findall(figureList(1), 'Tag', 'demoPanels_previousPanel');
pressPreviousPanel = get(previousPanelButton, 'Callback');
tileTitles = {};
for ith_panel = numel(navigatorState.Panels):-1:1
	allAxes = findall(figureList(1), 'Type', 'axes');
	for ith_axes = 1:numel(allAxes)
		thisTitle = char(allAxes(ith_axes).Title.String);
		if startsWith(thisTitle, 'fcn_VD_plot')
			assert(~isempty(findall(allAxes(ith_axes), 'Type', 'line')), 'Tile %s is empty', thisTitle);
			tileTitles{end+1} = thisTitle; %#ok<SAGROW>
		end
	end
	pressPreviousPanel(previousPanelButton, []);
end
assert(numel(unique(tileTitles)) == 17);
% The tire forces found again after the run agree with the run itself: the
% sideways forces, turned into the body frame, give the lateral
% acceleration dt7dof reported (a check from outside the plotting)
longitudinalForcesHere = evalin('base', 'longitudinalTireForces');
lateralForcesHere = evalin('base', 'lateralTireForces');
steeringHere = evalin('base', 'inputsUsed(:,1)');
bodyAccelerationHere = evalin('base', 'bodyAcceleration');
vehicleMass = evalin('base', 'brushVehicle.m');
wheelSteering = steeringHere*[1 0 0 1];   % front wheels FL, FR: slots 1 and 4 (README C5, W018)
lateralFromTires = sum(longitudinalForcesHere.*sin(wheelSteering) + lateralForcesHere.*cos(wheelSteering), 2)/vehicleMass;
lateralMismatch = max(abs(lateralFromTires - bodyAccelerationHere(:,2)))/max(abs(bodyAccelerationHere(:,2)));
fprintf(1, '   lateral acceleration from the tires vs the run: largest difference %.2g of the peak\n', lateralMismatch);
assert(lateralMismatch < 0.05);
% Braking shows: the speed drops and the wheels slip backward
assert(evalin('base', 'min(states(:,1)) < states(1,1) - 0.5'));
assert(evalin('base', 'min(wheelSlips(:)) < -0.001'));
close all

%% TEST case: the work-zone gravel demo: its runs and its claims
figNum = 20017;
titleString = sprintf('TEST case: the work-zone gravel demo runs; its numbers match the study (W061)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'demoPauseSeconds = 0;');
startTime = tic;
fcn_INTERNAL_playDemo('workZoneGravel');
fcn_INTERNAL_assertSolidLines('workZoneGravel');
fprintf(1, '   workZoneGravel took %.0f s\n', toc(startTime));
evalin('base', 'clear demoPauseSeconds');
zoneHere = evalin('base', 'zone');
% The study's numbers (2026-12-08, Claude's W061 study; the demo reran them to 0.0002 m):
% 20.6 m taper, gravel shoulder: tuned 1.30 m, gentle 0.91 m, gentle with softer tires 1.34 m;
% the MUTCD taper: tuned 0.05 m, gentle 0.12 m. Rerun 2026-12-18 with the
% cornering coefficients of D209 (8 / 11); before: 1.31, 0.79, 1.12, 0.04, 0.10 m.
assert(abs(zoneHere.Sweep{end,1,2}.PeakError - 1.30) < 0.01);
assert(abs(zoneHere.Sweep{end,2,2}.PeakError - 0.905) < 0.01);
assert(abs(zoneHere.SweepSoft{end,2}.PeakError - 1.337) < 0.01);
assert(zoneHere.Sweep{1,1,2}.PeakError < 0.06 && zoneHere.Sweep{1,2,2}.PeakError < 0.13);
% Every case stays in its lane at 30 m and longer (25 m before D209's softer
% tires: the gentle driver with softer tires now leaves its lane at 25 m)
assert(abs(zoneHere.Tapers(zoneHere.SafeIndex) - 30) < 1E-9);
% Signed error: the tuned car's worst moment on gravel is toward the shoulder (negative)
assert(zoneHere.Sweep{end,1,2}.MaxRight < -zoneHere.LaneMargin);
% The patch pushes the tuned driver over both lines; the gentle driver over neither
tunedLefts = cellfun(@(run) run.MaxLeft, zoneHere.PatchRuns{1});
tunedRights = cellfun(@(run) run.MaxRight, zoneHere.PatchRuns{1});
gentlePeaks = cellfun(@(run) run.PeakError, zoneHere.PatchRuns{2});
assert(any(tunedLefts > zoneHere.LaneMargin) && any(tunedRights < -zoneHere.LaneMargin));
assert(all(gentlePeaks < zoneHere.LaneMargin));
% The claim on screen at the end is the one the runs support
headlineHere = evalin('base', 'headline');
assert(startsWith(headlineHere{1}, 'on standard tapers both drivers handle gravel; very short tapers push them out toward the shoulder edge'));
% ... and it names the exception, since a patch does push the tuned driver toward the cones (Q328)
assert(contains(headlineHere{1}, 'one gravel patch can: panel 9'));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: from a map to a drive: the route, the plan and the drive agree
figNum = 20018;
titleString = sprintf('TEST case: the map-to-drive demo runs; the drive keeps to the plan and to the tires'' grip (W096)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'clear gifFolder');   % no animation files
startTime = tic;
fcn_INTERNAL_runComputedAgain('osmRouteDrive');
fcn_INTERNAL_assertSolidLines('osmRouteDrive');
fprintf(1, '   osmRouteDrive took %.0f s\n', toc(startTime));
routeHere = evalin('base', 'route');
planHere = evalin('base', 'speedPlan');
driveHere = evalin('base', 'drive');
assert(abs(routeHere.Length - 1476) < 1);                        % Reber to the Creamery, in the saved map
assert(strcmp(evalin('base', 'results.EndReason'), 'stopped'));  % it arrives, and stops
assert(hypot(driveHere.X(end) - planHere.Path(end,1), driveHere.Y(end) - planHere.Path(end,2)) < 3);
% No faster than the plan's top speed, and later than the plan, which has no controller to trail it
assert(max(driveHere.U) < max(planHere.Speed));
assert(driveHere.Time(end) > planHere.PlanTime && driveHere.Time(end) < 1.3*planHere.PlanTime);
% Within 1.5 m of the path everywhere (its points are 1 m apart)
gapToPath = arrayfun(@(x, y) min(hypot(planHere.Path(:,1) - x, planHere.Path(:,2) - y)), driveHere.X, driveHere.Y);
assert(max(gapToPath) < 1.5);
% One figure, the panel navigator's, never the menu's own (MF12); the drive
% is drawn in it, its two maps and speed panel kept between steps (W110).
% Run again, the same figure is used, where the user put it (B014)
demoWindow = findall(groot, 'Type', 'figure');
assert(isscalar(demoWindow) && strcmp(get(demoWindow, 'Tag'), 'script_demo_VD_osmRouteDrive'));
assert(isappdata(demoWindow, 'demoPanelsState'));
assert(numel(findall(demoWindow, 'Type', 'geoaxes', 'Tag', 'fcn_VD_plotDriveOnMap_view')) == 2 && isscalar(findall(demoWindow, 'Type', 'axes', 'Tag', 'fcn_VD_plotDriveOnMap_view')));   % it ends on the drive's last moment
% Every map panel shows its map picture (Sean, T006, 2026-12-17: "the maps
% are missing"): panels 1 to 3 (the route on a street map) and 6 to 8 (the
% drive); the others have no map. A map counts as drawn when most of its
% plot box changes once its picture is taken away. Needs the internet.
panelState = getappdata(demoWindow, 'demoPanelsState');
previousPanelButton = findall(demoWindow, 'Tag', 'demoPanels_previousPanel');
nextPanelButton = findall(demoWindow, 'Tag', 'demoPanels_nextPanel');
pressPreviousPanel = get(previousPanelButton, 'Callback');
pressNextPanel = get(nextPanelButton, 'Callback');
for ith_press = 1:numel(panelState.Panels)
	pressPreviousPanel(previousPanelButton, []);
end
mapPanels = [1 2 3 6 7 8];
for ith_panel = 1:numel(panelState.Panels)
	if ith_panel > 1
		pressNextPanel(nextPanelButton, []);
	end
	assert(getappdata(demoWindow, 'demoPanelsState').Panel == ith_panel);
	mapAxes = findall(demoWindow, 'Type', 'geoaxes');
	if ismember(ith_panel, mapPanels)
		assert(~isempty(mapAxes), 'panel %d should show a map, and has none', ith_panel);
		for ith_map = 1:numel(mapAxes)
			changedShare = fcn_INTERNAL_mapDrawnShare(mapAxes(ith_map));
			fprintf(1, '   panel %d, map %d (%s): %.0f%% of its box is map picture\n', ith_panel, ith_map, ...
				string(mapAxes(ith_map).Basemap), 100*changedShare);
			assert(changedShare > 0.3, 'panel %d: the map picture is missing (%.0f%% of the box)', ith_panel, 100*changedShare);
		end
	else
		assert(isempty(mapAxes), 'panel %d should have no map', ith_panel);
	end
end
set(demoWindow, 'Position', [80 90 780 730]);
drawnow;
placeBefore = get(demoWindow, 'Position');
fcn_INTERNAL_playDemo('osmRouteDrive');
assert(isscalar(findall(groot, 'Type', 'figure')) && isequal(findall(groot, 'Type', 'figure'), demoWindow));
assert(isequal(get(demoWindow, 'Position'), placeBefore));
close all

%% TEST case: split friction acts on the side the demos say (wheel order)
figNum = 20019;
titleString = sprintf('TEST case: brake-and-swerve and low-friction-patch: each wheel''s friction is on its own side (W018)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% README C5's order FL RL RR FR (W018, D223): per-wheel values go left
% wheels first, then right. A wrong order would put a front-and-rear pair,
% not a side, on the ice, and the car would no longer turn as the
% narration says.
evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_runComputedAgain('brakeAndSwerve');
fcn_INTERNAL_assertSolidLines('brakeAndSwerve');
evalin('base', 'clear demoPauseSeconds');
% Step 4: left wheels dry, right on ice, so the car turns left by itself
splitMuHere = evalin('base', 'splitMu');
assert(isequal(splitMuHere, evalin('base', '[muDry; muDry; muIce; muIce]')));
assert(evalin('base', 'splitRun.Phi(end)') > 0.1, 'split mu: the car did not turn left');
close all
evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_runComputedAgain('lowFrictionPatch');
fcn_INTERNAL_assertSolidLines('lowFrictionPatch');
evalin('base', 'clear demoPauseSeconds');
% Step 2: on the ice patch the front left wheel (column 2 of iceFriction)
% reaches the ice before the rear left wheel (column 3)
iceFrictionHere = evalin('base', 'iceFriction');
lowestFriction = min(iceFrictionHere(:,2));
firstFrontOnIce = iceFrictionHere(find(iceFrictionHere(:,2) <= lowestFriction, 1), 1);
firstRearOnIce = iceFrictionHere(find(iceFrictionHere(:,3) <= lowestFriction, 1), 1);
assert(firstRearOnIce > firstFrontOnIce, 'ice patch: the rear left wheel reached the ice first');
% Step 4: left wheels on ice (the road's friction looked up under each
% wheel), so the car turns right by itself
assert(evalin('base', 'openRun.Phi(end)') < -0.1, 'split mu from the road: the car did not turn right');
close all

%% TEST case: the steering-actuator demo: what its narration says is what its runs show
figNum = 20020;
titleString = sprintf('TEST case: the steering-actuator demo runs; same steady turn, a little later (W010)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Computed again, not only loaded: a warning would mean that the stored
% results no longer match the library's code
lastwarn('', '');
evalin('base', 'demoRecompute = true;');
evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('steeringActuatorDynamics');
fcn_INTERNAL_assertSolidLines('steeringActuatorDynamics');
evalin('base', 'clear demoPauseSeconds');
[~, warningName] = lastwarn;
assert(~strcmp(warningName, 'fcn_VD_demoStoredResults:changed'));
results = evalin('base', 'sceneData');
actuatorAnglesHere = results.ActuatorAngles;
stepAngleHere = results.StepAngle;
assert(max(actuatorAnglesHere(:)) <= stepAngleHere*(1 + 1E-12));               % "no overshoot"
assert(abs(actuatorAnglesHere(end)/stepAngleHere - 1) < 1E-6);                  % "the same final angle"
% The bandwidth: at 3 Hz the actuator's response is 1/sqrt(2)
naturalFrequencyHere = results.NaturalFrequency;
frequencyRatio = results.Bandwidth/naturalFrequencyHere;
assert(abs(1/(1 + frequencyRatio^2) - 1/sqrt(2)) < 1E-12);
% Open loop: "the same overshoot and the same steady turn, later". A slow
% input is delayed by 2 zeta/wn; the yaw rate follows a step, so about that
openLoopHere = results.OpenLoop;
assert(abs(openLoopHere{2}.r(end) - openLoopHere{1}.r(end)) < 0.01*openLoopHere{1}.r(end));
assert(abs(diff(results.PeakYawRates)) < 0.01*max(results.PeakYawRates));
assert(abs(results.YawRateDelay - 2/(2*pi*naturalFrequencyHere)) < 0.03);
% Closed loop, rows: tuned, gentle; columns: without, with the actuator.
% The tuned driver settles without it and weaves with it, up to the
% steering limit; the gentle one is hardly changed
worstErrorsHere = results.WorstErrors;
endErrorsHere = results.EndErrors;
assert(worstErrorsHere(1,1) < 0.06 && endErrorsHere(1,1) < 0.005);
assert(endErrorsHere(1,2) > 0.08 && worstErrorsHere(1,2) > 2*worstErrorsHere(1,1));
assert(max(abs(results.ClosedLoop{1,2}.Steering)) > 0.9*results.MaxSteeringAngle);
assert(abs(diff(worstErrorsHere(2,:))) < 0.02 && all(endErrorsHere(2,:) < 0.005));
assert(worstErrorsHere(1,1) < worstErrorsHere(2,1));                            % the tuned one is the better one without it
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the tire relaxation demo's numbers support its narration
figNum = 20021;
titleString = sprintf('TEST case: the tire relaxation demo runs; the slow car changes the most (W131)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_playDemo('tireRelaxation');
fcn_INTERNAL_assertSolidLines('tireRelaxation');
tireRunsHere = evalin('base', 'tireRuns');
assert(max(abs(tireRunsHere(1).Forces - tireRunsHere(2).Forces)) < 1E-9*evalin('base', 'steadyForce'));   % "the curves on the left lie on each other"
overshootsHere = evalin('base', 'overshoots');       % percent; rows: no relaxation, relaxation; columns: 20, 5 m/s
halfwayTimesHere = evalin('base', 'halfwayTimes');
addedDelaysHere = diff(halfwayTimesHere);
assert(all(addedDelaysHere > 0) && addedDelaysHere(2) > addedDelaysHere(1));                     % later, and the slow car more so
assert(diff(overshootsHere(:,2)) > diff(overshootsHere(:,1)) && all(overshootsHere(2,:) < 10));
% "and settles" (B016): both cars within 2 percent of the steady value from 1 s after the step
timesHere = evalin('base', 'times');
lateRows = timesHere >= evalin('base', 'stepTime') + 1;
for ith_speed = 1:2
	yawRatesHere = evalin('base', sprintf('carRuns{2,%d}.r', ith_speed));
	assert(all(abs(yawRatesHere(lateRows)/evalin('base', sprintf('steadyYawRates(%d)', ith_speed)) - 1) < 0.02));
end
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the friction demo's numbers support its narration
figNum = 20023;
titleString = sprintf('TEST case: the friction-from-moment demo runs; only the slip-aware reading holds (W142)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Computed again, not only loaded: a warning would mean that the stored
% results no longer match the library's code
lastwarn('', '');
evalin('base', 'demoRecompute = true;');
evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('frictionFromMoment');
fcn_INTERNAL_assertSolidLines('frictionFromMoment');
evalin('base', 'clear demoPauseSeconds');
[~, warningName] = lastwarn;
assert(~strcmp(warningName, 'fcn_VD_demoStoredResults:changed'));
results = evalin('base', 'sceneData');
isCornering = results.Times > 1 & results.Times < results.BrakeTime;
assert(abs(results.ReadCorrectly - results.TrueFriction) < 1E-9);
assert(results.ReadIgnoring > 1.2);                                              % panel 1: "off the old curve"
assert(results.WorstAwareError < 1E-9);                                          % panel 2: "stays on the true friction"
assert(max(abs(results.Readings.Ignoring(isCornering,1) - results.TrueFriction)) < 1E-3);   % "right while cornering"
assert(results.IgnoringAtEnd > 2);                                               % "wrong once the car brakes"
assert(results.Readings.Low(end,1) < results.TrueFriction && results.Readings.High(end,1) > 1.5);   % the measuring error matters
% Panel 3, the map. Hardly any steering: unreadable on every road but ice
% and snow. On a dry road, more steering reads better, all the way
readingErrors = results.Map.ReadingErrors;
isRow = @(friction) abs(results.Map.Frictions - friction) < 1E-9;
assert(all(~(readingErrors(results.Map.Frictions > 0.4, 1) <= 0.5)));
assert(all(readingErrors(isRow(0.9), results.Map.SteeringAngles > 0.06) < 0.2));
% On ice, much steering: the whole patch slides, nothing to read
assert(all(results.Map.SlidingShares(isRow(0.1), end-5:end) == 1) && all(isnan(readingErrors(isRow(0.1), end-5:end))));
% Snow: a band in the middle works
assert(any(readingErrors(isRow(0.3),:) < 0.1) && ~(readingErrors(isRow(0.3),1) <= 0.5) && ~(readingErrors(isRow(0.3),end) <= 0.5));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the demo of tuning with the dynamics in the loop: its numbers support its narration
figNum = 20024;
titleString = sprintf('TEST case: the tuning-with-dynamics demo runs; only the driver tuned with them settles with them (W149)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Computed again, not only loaded: a warning would mean that the stored
% results no longer match the library's code
lastwarn('', '');
evalin('base', 'demoRecompute = true;');
evalin('base', 'demoPauseSeconds = 0;');
fcn_INTERNAL_playDemo('steeringControllerWithDynamics');
fcn_INTERNAL_assertSolidLines('steeringControllerWithDynamics');
evalin('base', 'clear demoPauseSeconds');
[~, warningName] = lastwarn;
assert(~strcmp(warningName, 'fcn_VD_demoStoredResults:changed'));
results = evalin('base', 'sceneData');
delaysHere = results.HalfForceDelays;
assert(issorted(delaysHere, 'strictascend') && delaysHere(3) - delaysHere(2) < delaysHere(2));   % "little next to the actuator"
passesHere = results.Passes;
driversHere = results.Drivers;
gainsHere = results.Gains;
assert(all(passesHere{1}(:)));                                                   % "every setting tried settles"
assert(~any(passesHere{2}(:, gainsHere >= 0.5), 'all'));                         % "the high gains no longer settle"
assert(driversHere(2).ProportionalGain < driversHere(1).ProportionalGain);       % "at a lower gain"
assert(driversHere(2).LookAheadTime > driversHere(1).LookAheadTime);             % "looking farther ahead"
assert(results.SearchErrors(2) < 1.1*results.SearchErrors(1));                          % "as good as before"
% Rows: st2dof, dt7dof; columns: without; with, tuned without; with, tuned with
endErrorsHere = results.DriveEndErrors;
assert(all(endErrorsHere(:,[1 3]) < 0.005, 'all') && all(endErrorsHere(:,2) > 0.1));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the ABS demo's numbers support its narration
figNum = 20022;
titleString = sprintf('TEST case: the ABS demo runs; ABS keeps the wheel rolling and the car steering (W138)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('ABS');
fcn_INTERNAL_assertSolidLines('ABS');
absRunsHere = evalin('base', 'carRuns');             % (1 no ABS, 2 ABS; 1 straight, 2 steering)
stopDistancesHere = evalin('base', 'stopDistances');
assert(max(absRunsHere{1,1}.SlipSize) > 0.98);       % "the wheel is locked"
isFast = absRunsHere{2,1}.U > 3;
assert(max(absRunsHere{2,1}.SlipSize(isFast)) < 0.3);   % "the wheel keeps rolling"
assert(stopDistancesHere(2,1) < 0.95*stopDistancesHere(1,1));
% "ABS runs back and forth over the peak": the slip passes the peak's slip
% many times, and every used point lies on the tire's own curve
isCyclingHere = evalin('base', 'isCycling');
usedSlipsHere = absRunsHere{2,1}.SlipSize(isCyclingHere);
usedForcesHere = absRunsHere{2,1}.ForcePerLoad(isCyclingHere);
assert(sum(diff(usedSlipsHere > evalin('base', 'peakSlip')) ~= 0) > 20);
curveAtUsed = interp1(evalin('base', 'curveSlips'), evalin('base', 'curveForces'), usedSlipsHere);
assert(max(abs(curveAtUsed - usedForcesHere)) < 0.01*evalin('base', 'peakForce'));
assert(isequal(evalin('base', 'flagHits'), [true false]));   % the locked car hits the stopped car, the other passes it
assert(max(abs(absRunsHere{1,2}.Y)) < 0.5 && absRunsHere{2,2}.Y(end) > 5);   % "goes straight", "turns", m
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

% (The vehicle parameter demo opens a window that waits for its user, so it
% is not run here; script_test_fcn_VD_vehicleParameterWindow checks it.)

%% TEST case: the demos that no other case runs also draw solid lines only
figNum = 20025;
titleString = sprintf('TEST case: the demos that no other case runs also draw solid lines only');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('maneuverEnvelopes');
fcn_INTERNAL_assertSolidLines('maneuverEnvelopes');
close all
fcn_INTERNAL_runComputedAgain('modelLadderAnimated');
fcn_INTERNAL_assertSolidLines('modelLadderAnimated');
close all

%% TEST case: the last-moment swerve demo's numbers support its narration
figNum = 20026;
titleString = sprintf('TEST case: the last-moment swerve demo runs; its outline is never late (W159)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('lastMomentSwerve');
fcn_INTERNAL_assertSolidLines('lastMomentSwerve');
swerveSceneHere = evalin('base', 'sceneData');
swerveChecksHere = swerveSceneHere.Checks;
assert(numel(swerveChecksHere.Early) == 150 && all(swerveChecksHere.Early > 0));   % "in 150 cases ... always on the safe side"
assert(~any(swerveChecksHere.FlagImpossible));
assert(swerveSceneHere.PathCheck.LargestShort < 0.1);                              % "agree within", for the swerves the outlines use
assert(swerveSceneHere.PathCheck.LargestError < 0.25);                             % and for the slowest in the table
inLaneHere = [vertcat(swerveSceneHere.CarZones.Transverse); vertcat(swerveSceneHere.BoxZones.Transverse)] >= -swerveSceneHere.LaneWidth + swerveSceneHere.SwerveTable.HalfWidth;
periodsHere = [vertcat(swerveSceneHere.CarZones.Periods); vertcat(swerveSceneHere.BoxZones.Periods)];
assert(max(periodsHere(inLaneHere)) < swerveSceneHere.PathCheck.ShortPeriod + 0.05);
carZoneHere = swerveSceneHere.CarZones(1);                                         % the outline runs across the whole front
assert(abs(carZoneHere.Transverse(1) - carZoneHere.GrownBox(3)) < 0.01 && abs(carZoneHere.Transverse(end) - carZoneHere.GrownBox(4)) < 0.01);
for roadHere = 1:3                                                                 % and the simulated car is never earlier than it, also on the shoulder
	lookedUpHere = interp1(swerveSceneHere.CarZones(roadHere).Transverse, swerveSceneHere.CarZones(roadHere).BumperDistances, swerveSceneHere.CirclePlaces);
	realHere = swerveSceneHere.CircleDistances(:,roadHere);
	assert(nnz(~isnan(realHere)) >= 7 && all(lookedUpHere(~isnan(realHere)) > realHere(~isnan(realHere))));
end
laterHere = [swerveSceneHere.CarZones([2 3]).BumperDistances] - swerveSceneHere.CarZones(1).BumperDistances;
assert(all(laterHere(~isnan(laterHere)) > 0));                                     % "on a curve it comes earlier", at every place in the lane
assert(max(swerveSceneHere.BoxMiddle.SwerveTransverse) < 0.01);                    % "no further left than the dashed center line"
assert(swerveSceneHere.HardShift > swerveSceneHere.BoxMiddle.BumperDistances);     % "it may even start a little later"
assert(swerveSceneHere.SimulationsBySearch > swerveSceneHere.SimulationsForTable); % the table costs less than one search
assert(swerveSceneHere.SecondsPerLookUp < 0.2*swerveSceneHere.SimulationsPerOutline*swerveSceneHere.SecondsPerSimulation);
close all

%% TEST case: the several-objects demo runs; the simulated car never touches
figNum = 20027;
titleString = sprintf('TEST case: the several-objects demo runs; the simulated car never touches (W159)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('severalObjects');
fcn_INTERNAL_assertSolidLines('severalObjects');
severalSceneHere = evalin('base', 'sceneData');
assert(numel(severalSceneHere.Checks.Gap) > 250 && all(severalSceneHere.Checks.Gap > 0));     % "never touches an object"
assert(all(severalSceneHere.Checks.Reserve(~isnan(severalSceneHere.Checks.Reserve)) > 0));    % the outline is never late
assert(all(severalSceneHere.DriveGaps > 0));                                                  % "it passes with ... to spare"
fromMiddleHere = severalSceneHere.FromMiddle;
assert(fromMiddleHere.WithVan.LastStations < fromMiddleHere.Alone.LastStations - 5);           % the van asks for an earlier start
assert(max(fromMiddleHere.WithQueue.SwerveTransverse) < max(fromMiddleHere.Alone.SwerveTransverse) - 0.5);   % "a smaller swerve fits"
outlineHere = severalSceneHere.Outline.WithVan;                                               % the outline runs across the whole front of both
assert(abs(outlineHere.Transverse(1) - min(outlineHere.GrownBox(:,3))) < 0.01 && abs(outlineHere.Transverse(end) - max(outlineHere.GrownBox(:,4))) < 0.01);
assert(~any(isnan(outlineHere.LastStations)) && size(outlineHere.Spans,1)==numel(outlineHere.Transverse));    % one closed zone, with no holes
assert(max(outlineHere.Spans(:,3)) > max(outlineHere.GrownBox(:,2)) - 0.01);                   % and it holds both objects
assert(fromMiddleHere.WithTruck.LastStations < fromMiddleHere.Alone.LastStations - 5);         % room to stop for the truck
assert(fromMiddleHere.ManyBoxes.LastStations > fromMiddleHere.OneBox.LastStations + 1);        % eight boxes follow the shape
laterHere = [severalSceneHere.VanOnRoads(1).LastStations] - [severalSceneHere.VanOnRoads([2 3]).LastStations];
assert(all(laterHere(~isnan(laterHere)) > 0));                                                % "comes earlier on a curve"
assert(all(severalSceneHere.ChangingGaps > 0.1));                                             % "the car never comes closer than"
changingHere = [severalSceneHere.ChangingZones.LastStations];
changingHere = changingHere(all(~isnan(changingHere), 2), :);
assert(all(changingHere(:,2) < changingHere(:,1) + 0.51) && all(changingHere(:,2) > changingHere(:,3) - 0.51));   % between the two roads
close all

%% TEST case: the quarter-car demo runs; its spring moves enough to see, and the tire lifts off only on the rougher road
figNum = 20028;
titleString = sprintf('TEST case: the quarter-car demo runs; its spring moves enough to see, and the tire lifts off only on the rougher road (W180 to W182)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('quarterCar');
fcn_INTERNAL_assertSolidLines('quarterCar');
springResultsHere = evalin('base', 'results');
assert(~any(springResultsHere.IsLiftOff));                                                    % panel 3: the tire stays down
% Panel 4, the rougher road: the tire does lift off, a few times; each time
% has a mark, and the frame it leads to shows it
roughResultsHere = evalin('base', 'roughResults');
liftOffFramesHere = evalin('base', 'liftOffFrames');
roughIndicesHere = evalin('base', 'roughFrameIndices');
samplesHere = evalin('base', 'roughSamplesPerFrame');
assert(sum(diff([0; roughResultsHere.IsLiftOff]) == 1) == numel(liftOffFramesHere));
assert(numel(liftOffFramesHere) >= 2 && numel(liftOffFramesHere) <= 9);
for thisFrameHere = liftOffFramesHere
	assert(any(roughResultsHere.IsLiftOff(max(1, roughIndicesHere(thisFrameHere) - samplesHere + 1):roughIndicesHere(thisFrameHere))));
end
% Panel 5, the extreme road: the tire is well above the road, and for long;
% each flight has a mark, whose frame shows it in the air
jumpResultsHere = evalin('base', 'jumpResults');
flightLengthsHere = evalin('base', 'deltaT*(flightEnds - flightStarts + 1)');
assert(max(jumpResultsHere.Clearances) > 0.5 && max(flightLengthsHere) > 0.5);
assert(numel(evalin('base', 'flightFrames')) == numel(flightLengthsHere));
assert(all(jumpResultsHere.IsAirborne(evalin('base', 'jumpFrameIndices(flightFrames)'))));
% The travel limits: reached both ways in panel 5. Panels 3 and 4 use the
% model without stops, so there the spring must stay inside them
travelLimitsHere = evalin('base', 'travelLimits');
assert(any(jumpResultsHere.StopSides == -1) && any(jumpResultsHere.StopSides == 1));
for elongationsHere = {jumpResultsHere.SpringElongations, roughResultsHere.SpringElongations, springResultsHere.SpringElongations}
	assert(min(elongationsHere{1}) > travelLimitsHere(1) - 1E-9 && max(elongationsHere{1}) < travelLimitsHere(2) + 1E-9);
end
% Panel 6: the tire is squeezed well past its compression at rest, and
% leaves the road
edgeRunHere = evalin('base', 'edgeRun');
assert(max(edgeRunHere.Results.TireCompressions) > 3*edgeRunHere.Results.RestCompression && any(edgeRunHere.Results.IsAirborne));
% Panel 7: "back, then forward", and the diameter matters less at speed
rollRunsHere = evalin('base', 'rollRuns');
assert(min(rollRunsHere(1).Results.TireForces(:,1)) < -1000 && max(rollRunsHere(1).Results.TireForces(:,1)) > 200);
rollBodyGapsHere = evalin('base', 'rollBodyGaps');
rollWheelGapsHere = evalin('base', 'rollWheelGaps');
assert(rollBodyGapsHere(2) < 0.5*rollBodyGapsHere(1) && rollBodyGapsHere(2) < 6);              % mm
assert(rollWheelGapsHere(2) < 0.5*rollWheelGapsHere(1));
% Panel 8: the arm changes the up and down motion by less than 1 mm
assert(evalin('base', 'armGap') < 1);
for elongationsHere = {edgeRunHere.Results.SpringElongations, rollRunsHere(1).Results.SpringElongations, evalin('base', 'armRun.Results.SpringElongations')}
	assert(min(elongationsHere{1}) > travelLimitsHere(1) && max(elongationsHere{1}) < travelLimitsHere(2));   % the stops are not reached
end
% Panel 9: one point on the smoothed road pushes as the round tire does, on the
% road as it is far harder; the bodies agree, and the rigid tire's, with results
% only every 10 ms, is the same as with results every 0.5 ms
holePushesHere = evalin('base', 'holePushes');                                                 % kN: round, smoothed, as it is
assert(abs(holePushesHere(2)/holePushesHere(1) - 1) < 0.03 && holePushesHere(3) > 2.5*holePushesHere(1));
holeBodyGapsHere = evalin('base', 'holeBodyGaps');                                             % mm: smoothed, as it is, rigid
assert(holeBodyGapsHere(1) < 0.2 && holeBodyGapsHere(2) < 3);
holeRunsHere = evalin('base', 'holeRuns');
holePathHere = holeRunsHere.Point.RoadPath;
holeGridHere = struct('Type', 'stGrid', 'Stations', holePathHere(:,1)', 'Transverse', [-1 1], 'Heights', repmat(holePathHere(:,2)', 2, 1));
fineRigidStatesHere = fcn_VD_suspensionQuarterCarRigidTire(@(t) fcn_VD_suspensionRoadMotion(holeGridHere, [20*t, zeros(size(t))], [20 0], FigNum=-1), ...
	(0:0.0005:1)', FigNum=-1);
assert(max(abs(fineRigidStatesHere(1:20:end,1) - holeRunsHere.Rigid.States(1:101,1))) < 2E-4);
% The damper is drawn within its stroke in every panel, in both styles
for elongationHere = [travelLimitsHere, evalin('base', 'looksElongation')*[-1 1]]
	damperShapesHere = fcn_VD_plotDamperPoints(elongationHere, NominalHeight=evalin('base', 'springHeightAtRest'));
	assert(damperShapesHere.IsWithinStroke);
end
assert(min(springResultsHere.SpringElongations) < -0.04 && max(springResultsHere.SpringElongations) > 0.04);   % visible, both ways
assert(abs(springResultsHere.SpringRate - 306*(2*pi*1.5)^2) < 1E-8 && abs(springResultsHere.DamperRate - 2*0.45*306*2*pi*1.5) < 1E-8);   % D320
% The body's box never touches the drawn tire: spring at rest minus its largest shortening is longer than the tire's radius
assert(evalin('base', 'springHeightAtRest') + travelLimitsHere(1) > evalin('base', 'tireRadius') + 0.03);
% The numbers in panel 3's text are those of the frames its marks lead to
shownHere = springResultsHere.SpringElongations(evalin('base', 'frameIndices'));
assert(min(shownHere) == evalin('base', 'shortestElongation') && max(shownHere) == evalin('base', 'longestElongation'));
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all

%% TEST case: the vehicle-drawings demo runs, and the lines it gives a student draw what it shows
figNum = 20029;
titleString = sprintf('TEST case: the vehicle-drawings demo runs, and the lines it gives a student draw what it shows (W185)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% It is first in the menu, before any demo that uses these drawings
assert(strcmp(names{1}, 'vehicleDrawings'));
fcn_INTERNAL_playDemo('vehicleDrawings');
fcn_INTERNAL_assertSolidLines('vehicleDrawings');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% One drawing per vehicle model, and every body type the functions know
topViewsHere = evalin('base', 'topViews');
assert(numel(topViewsHere) == 5);
bodyTypesHere = arrayfun(@(view) view.Details.BodyType, topViewsHere);
assert(isequal(unique(bodyTypesHere), ["doubleTrack" "pointMass" "singleTrack"]));
% The lines to copy, typed as they are, make two figures with a vehicle each
evalin('base', strjoin(evalin('base', 'codeLines'), newline));
assert(numel(findall(groot, 'Type', 'figure')) == 2);
for figureHere = findall(groot, 'Type', 'figure')'
	assert(~isempty(findobj(figureHere, 'Type', 'patch')));
end
evalin('base', 'clear myStates myLook');
close all

%% TEST case: the road-surfaces demo shows every road with shape, and its lines to copy work
figNum = 20030;
titleString = sprintf('TEST case: the road-surfaces demo shows every road with shape, and its lines to copy work (W190)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_playDemo('roadSurfaces');
fcn_INTERNAL_assertSolidLines('roadSurfaces');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Every standard road with shape has a panel
scenesHere = evalin('base', 'scenes');
shownNames = arrayfun(@(scene) string(scene.Road.Name), scenesHere);
for roadName = string(fcn_VD_fillStandardRoadSurface('list'))
	isShaped = strcmp(fcn_VD_fillStandardRoadSurface(roadName).Type, 'stGrid');
	assert(~isShaped || any(shownNames == roadName), 'The road %s has no panel', roadName);
end
% The lines to copy, typed as they are: two figures, and the ground under a wheel in the pothole
evalin('base', strjoin(evalin('base', 'codeLines'), newline));
assert(numel(findall(groot, 'Type', 'figure')) == 2);
assert(abs(evalin('base', 'height') + 0.10) < 1E-9);
evalin('base', 'clear road myRoad height normal friction');
close all

%% TEST case: the half-car demo runs, and shows what its texts say
figNum = 20031;
titleString = sprintf('TEST case: the half-car demo runs, and shows what its texts say (W187)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('halfCarPitch');
fcn_INTERNAL_assertSolidLines('halfCarPitch');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 3: faster, the body heaves less and the front tire is pushed harder; pitch
% is largest at the middle speed. Standing still, the tire carries its share of
% the weight
pitchesHere = evalin('base', 'largestPitches');
assert(all(diff(evalin('base', 'largestHeaves')) < 0) && pitchesHere(2) > pitchesHere(1) && pitchesHere(3) < pitchesHere(1));
assert(all(diff(evalin('base', 'largestForces')) > 0));
weightInFront = (612*1.63/2.7 + 39)*9.81/1000;                                                   % kN: body and wheel
assert(abs(evalin('base', 'restForce') - weightInFront) < 0.01);
% Panel 4: whole waves between the wheels only heave the car, half ones only
% pitch it, and it repeats. The tire's circle smooths short waves a little more
heaves = evalin('base', '100*waveAmplitudes(:,1)');                                               % cm
pitches = evalin('base', '180/pi*waveAmplitudes(:,2)');                                           % deg
assert(all(heaves([1 3]) > 3) && all(heaves([2 4]) < 0.1) && all(pitches([2 4]) > 1.3) && all(pitches([1 3]) < 0.01));
% Panel 5: before its own wheel is at the bump, the rear stands still with
% inertia mass*a*b. With half of that it first goes down, with twice that up
rearMoves = evalin('base', 'rearMoves');                                                          % mm, inertia 0.5, 1 and 2 times mass*a*b
assert(rearMoves(2) < 1E-3 && all(rearMoves([1 3]) > 10));
firstMoves = evalin('base', 'arrayfun(@(run) interp1(run.PastBump, run.BodyHeights(:,2), 0.7), inertiaRuns)');   % m
assert(firstMoves(1) < -0.005 && firstMoves(3) > 0.005);
% Panel 6: with that inertia, the car is two separate quarter-cars
assert(evalin('base', 'quarterGap') < 0.01);                                                      % mm

%% TEST case: the half-car that rolls runs, and shows what its texts say
figNum = 20032;
titleString = sprintf('TEST case: the half-car that rolls runs, and shows what its texts say (W191)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('halfCarRoll');
fcn_INTERNAL_assertSolidLines('halfCarRoll');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 2: at rest each tire carries half the weight; the right one is pushed
% harder on the bump, and then is in the air
assert(abs(evalin('base', 'restForce') - (612/2 + 39)*9.81/1000) < 0.01);                         % kN
assert(evalin('base', 'largestForce') > 2*evalin('base', 'restForce'));
assert(evalin('base', 'any(bumpRun.TireForces(:,2) == 0) && all(bumpRun.TireForces(:,1) > 0)'));
% Panel 3: alike on both sides only heave, alternating only roll, one side half
% of each. Heave in cm, roll in deg
heaves = evalin('base', '100*waveAmplitudes(:,1)');
rolls = evalin('base', '180/pi*waveAmplitudes(:,2)');
assert(heaves(1) > 3 && heaves(2) < 0.1 && rolls(1) < 0.01 && rolls(2) > 2);
assert(abs(heaves(3)/heaves(1) - 0.5) < 0.02 && abs(rolls(3)/rolls(2) - 0.5) < 0.02);
% Panel 4: with inertia mass*(half track)^2 the left side stands still. With half
% of that it first goes down, with twice that up
leftMoves = evalin('base', 'leftMoves');                                                          % mm
assert(leftMoves(2) < 1E-3 && all(leftMoves([1 3]) > 5));
firstMoves = evalin('base', 'arrayfun(@(run) interp1(run.PastBump, run.BodyHeights(:,1), 0.7), inertiaRuns)');   % m
assert(firstMoves(1) < -0.003 && firstMoves(3) > 0.003);

%% TEST case: the four-wheel car on its suspension runs, and shows what its texts say
figNum = 20033;
titleString = sprintf('TEST case: the four-wheel car on its suspension runs, and shows what its texts say (W156)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('dt14dofSuspension');
fcn_INTERNAL_assertSolidLines('dt14dofSuspension');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 2: the front right spring is shortest first, the rear one a wheelbase later
[~, frontShortest] = evalin('base', 'min(bumpRun.SpringElongations(:,4))');
[~, rearShortest] = evalin('base', 'min(bumpRun.SpringElongations(:,3))');
shortestTimes = evalin('base', sprintf('bumpRun.Times([%d %d])', frontShortest, rearShortest));   % s
assert(abs(diff(shortestTimes) - evalin('base', 'bumpDelay')) < 0.05);
% Panel 3: each road moves the body in one way only; warp moves only the springs.
% Columns heave, roll, pitch and a spring, in cm; rows heave, roll, pitch, warp
waveSizesHere = evalin('base', 'waveSizes');
bodyMotions = waveSizesHere(:,1:3);
assert(all(diag(bodyMotions) > 1.5) && max(bodyMotions.*~eye(4,3), [], 'all') < 0.1);
assert(all(waveSizesHere(:,4) > 1));
% Panel 4: no tire leaves the ground, as its text says
assert(evalin('base', 'all(roughRun.TireForces(:) > 0) && contains(roughText, ''None'')'));
% Panel 5: to the right the car leans to its left, to the left to its right; no
% wheel lifts. Panel 6: with the high center of mass, wheels lift enough to see
rolls = evalin('base', '[interp1(steerRuns(1).Times, steerRuns(1).States(:,13), [3.5 7.5])]');
assert(rolls(1) < -0.03 && abs(sum(rolls)) < 0.02*rolls(2));
loadsHere = evalin('base', 'smallestLoads');                                                      % kN
assert(loadsHere(1) > 1 && loadsHere(2) == 0 && evalin('base', 'liftHeight') > 3);
assert(evalin('base', 'steerRuns(2).Times(end)') == 18 && evalin('base', 'largestRolls(2)') < 20);   % the tall car does not roll over

%% TEST case: the anti-roll bar demo runs, and shows what its texts say
figNum = 20034;
titleString = sprintf('TEST case: the anti-roll bar demo runs, and shows what its texts say (W196)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('antiRollBar');
fcn_INTERNAL_assertSolidLines('antiRollBar');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 2: stiffer bars lean the car less; all three turn alike, all the time
assert(all(diff(evalin('base', 'turnRolls')) < -0.3));                                            % deg
assert(evalin('base', 'max(abs(turnRuns(1).Acceleration(:,2) - turnRuns(3).Acceleration(:,2)))/9.81') < 0.02);   % g
assert(max(abs(diff(evalin('base', 'turnSideways')))) < 0.005);                                   % g
% Panel 3: less lean; the lightest tire hardly notices
assert(all(diff(evalin('base', 'swingRolls')) < -0.5));
assert(max(abs(diff(evalin('base', 'smallestLoads')))) < 0.15 && min(evalin('base', 'smallestLoads')) > 1);     % kN
% Panel 4: a bar moves more load at its own axle and less at the other; in front
% the car then turns less, at the rear more
movedLoads = evalin('base', ['cell2mat(arrayfun(@(run) [run.TireForces(end,4) - run.TireForces(end,1), ' ...
	'run.TireForces(end,3) - run.TireForces(end,2)]/2000, axleRuns(:), ''UniformOutput'', false))']);         % kN, [front rear], one row per car
assert(all(diff(movedLoads([3 1 2],1)) > 0.1) && all(diff(movedLoads([2 1 3],2)) > 0.1));
assert(all(diff(evalin('base', 'axleYawRates([2 1 3])')) > 0.3));                                 % deg/s
% Panel 5: stiffer bars roll the car more over a bump at one side
assert(all(diff(evalin('base', 'bumpRolls')) > 0.05));                                            % deg

%% TEST case: the swing-arm demo runs, and shows what its texts say
figNum = 20035;
titleString = sprintf('TEST case: the swing-arm demo runs, and shows what its texts say (W157)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('swingArmPitch');
fcn_INTERNAL_assertSolidLines('swingArmPitch');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
armRuns = evalin('base', 'runs');
armCar = evalin('base', 'car');
armHop = evalin('base', 'hop');
% At the end of a run: the body above each axle, and the wheels, in cm; pitch in deg
frontEnd = @(run) 100*(run.Motion(end,1) - armCar.a*run.Motion(end,2));
rearEnd = @(run) 100*(run.Motion(end,1) + armCar.b*run.Motion(end,2));
pitchEnd = @(run) 180/pi*run.Motion(end,2);
tirePitchEnd = @(run) 180/pi*(run.Motion(end,4) - run.Motion(end,3))/armCar.L;
% Panels 4 to 6: at 100% only the tires' part is left, at each end and in the pitch;
% the weight transfer stays, and moves from the springs to the arms
assert(abs(frontEnd(armRuns.BrakeFront) - 100*armRuns.BrakeFront.Motion(end,3)) < 0.1 && frontEnd(armRuns.BrakeNone) < -2);
assert(abs(rearEnd(armRuns.BrakeRear) - 100*armRuns.BrakeRear.Motion(end,4)) < 0.15 && rearEnd(armRuns.BrakeNone) > 3);
assert(abs(pitchEnd(armRuns.BrakeBoth) - tirePitchEnd(armRuns.BrakeBoth)) < 0.02 && pitchEnd(armRuns.BrakeNone) > 1.2);
assert(abs(armRuns.BrakeBoth.FrontLoad(end) - armRuns.BrakeNone.FrontLoad(end)) < 0.1);                        % kN
assert(abs(armRuns.BrakeBoth.FrontSprings(end)) < 0.02 && abs(armRuns.BrakeNone.FrontArms(end)) < 1E-9);
% Panel 7: with other brakes the rear rises too much, or is pulled down
assert(rearEnd(armRuns.BrakeWeakFront) < -0.1 && rearEnd(armRuns.BrakeStrongFront) > 1.5 && rearEnd(armRuns.BrakeMatched) < 0.6);
% Panel 11: one car keeps its rear level and pitches, the other does not pitch and
% its rear rises. Panel 13: four-wheel drive does both
squatGap = @(run) abs(rearEnd(run) - 100*run.Motion(end,4));                                       % cm
pitchGap = @(run) abs(pitchEnd(run) - tirePitchEnd(run));                                          % deg
assert(squatGap(armRuns.GoSquat) < 0.05 && pitchGap(armRuns.GoSquat) > 0.2);
assert(pitchGap(armRuns.GoPitch) < 0.01 && squatGap(armRuns.GoPitch) > 0.9);
assert(squatGap(armRuns.GoFour) < 0.05 && pitchGap(armRuns.GoFour) < 0.01);
% Panel 12: the solid axle's pivot does not work for an independent suspension
assert(armCar.SamePivotPercent < 0 && rearEnd(armRuns.GoSamePivot) < rearEnd(armRuns.GoRearNone));
% Panel 15: only the pivot where both lines cross suits both
assert(max(abs(armCar.PivotPercents(3,:) - 100)) < 1E-9 && armCar.PivotPercents(1,2) > 150 && armCar.PivotPercents(2,1) < 80);
assert(rearEnd(armRuns.GoPivot(1)) > 1 && rearEnd(armRuns.BrakePivot(2)) > 1 && squatGap(armRuns.GoPivot(3)) < 0.05);
% Panel 16: a short arm takes the hop's damping on a solid axle, not on an
% independent one
assert(armHop.DampingRatios(1,2) < 0.06 && armHop.DampingRatios(end,2) > 0.38 && all(abs(armHop.DampingRatios(:,1) - 0.40) < 0.02));
assert(armHop.SettleTimes(2) < 0.4 && armHop.SettleTimes(3) > 1.2);                                % s
% A panel opens by its name, or by its number
openings = {'11b', '11b'; 11, '11a'; 18, '18'};                                                 % [what is asked for, what opens]
for ith_opening = 1:size(openings,1)
	assignin('base', 'demoStartPanel', openings{ith_opening,1});
	fcn_INTERNAL_playDemo('swingArmPitch', FigNum=-1);
	assert(strcmp(evalin('base', 'panels(startPanel).Name'), openings{ith_opening,2}));
end
close all

%% TEST case: the roll axis demo runs, and shows what its texts say
figNum = 20036;
titleString = sprintf('TEST case: the roll axis demo runs, and shows what its texts say (W197)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('rollAxis');
fcn_INTERNAL_assertSolidLines('rollAxis');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 2: the higher the axis, the less lean; the tires' part hardly changes, and
% all turn alike. The car with bars leans as the one with the highest axis does
turnRollsHere = evalin('base', 'turnRolls');                                                      % deg
assert(all(diff(turnRollsHere(1:3)) < -0.4) && abs(turnRollsHere(4) - turnRollsHere(3)) < 0.05);
tireRollsHere = evalin('base', 'tireRolls');
assert(all(tireRollsHere > 0.2 & tireRollsHere < 0.35) && max(tireRollsHere) - min(tireRollsHere) < 0.03);
assert(evalin('base', 'max(abs(turnRuns(1).Sideways - turnRuns(3).Sideways))') < 0.02);              % g
% Panel 3: raised in front the car turns less, at the rear more, and that axle moves
% more load
yawRatesHere = evalin('base', 'axleYawRates');                                                    % deg/s
assert(yawRatesHere(2) < yawRatesHere(1) - 0.1 && yawRatesHere(3) > yawRatesHere(1) + 0.3);
movedHere = evalin('base', 'cell2mat(arrayfun(@(run) run.TireForces(end,[4 3]) - run.TireForces(end,[1 2]), axleRuns(:), ''UniformOutput'', false))/2');   % kN, [front rear]
assert(all(diff(movedHere([3 1 2],1)) > 0.05) && all(diff(movedHere([2 1 3],2)) > 0.1));
% Panel 4: the bars roll the car more, the high axis does not, but pushes sideways
bumpRollsHere = evalin('base', 'bumpRolls');
assert(bumpRollsHere(2) > bumpRollsHere(1) + 0.05 && abs(bumpRollsHere(3) - bumpRollsHere(1)) < 0.03);
sideForcesHere = evalin('base', 'bumpSideForces');                                                % kN
assert(sideForcesHere(3) > 2*max(sideForcesHere(1:2)));

%% TEST case: the speed control demo runs, and shows what its texts say
figNum = 20037;
titleString = sprintf('TEST case: the speed control demo runs, and shows what its texts say (W200)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('speedControl');
fcn_INTERNAL_assertSolidLines('speedControl');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Panel 1: only the slowest step of steering runs away; shorter steps reach lower speeds
stepRunsHere = evalin('base', 'stepRuns');
assert(isequal(arrayfun(@(run) any(isnan(run.YawShare)), stepRunsHere), [false false true]));
crossingsHere = evalin('base', 'crossingSpeeds');                                                  % m/s
assert(crossingsHere(1) > 35 && crossingsHere(2) < 5);
% Panel 2: nearly alike at 2 m/s, far apart at the top speed
assert(evalin('base', 'turnDifference(2)') < 1 && evalin('base', 'turnDifference(topSpeed)') > 30);     % percent
% Panel 3: slip as a state stays below the limit for steps of 0.001 s, and the car
% turns like the kinematic one
assert(evalin('base', 'tireRates.SlipStates < tireRates.StepLimits(2)'));
assert(evalin('base', 'launchGap(1)') < 6 && evalin('base', 'launchGap(2)') < 4);                     % percent
% Panel 4: to the top speed, to rest soon after the target, and it stays there
driveHere = evalin('base', 'speedRuns(1)');
assert(abs(max(driveHere.Speed) - 25) < 1.2 && driveHere.RestTime > 29.9 && driveHere.RestTime < 30.3);
assert(max(abs(driveHere.Speed(driveHere.Times > 31))) < 1E-3);                                      % m/s
% Panel 5: P leaves an error, PI does not; a shorter time constant stays closer
errorsHere = evalin('base', 'errorsAtTop');                                                       % m/s: PI 0.5, 2, 0.25 s, then P
assert(errorsHere(4) < -0.1 && abs(errorsHere(1)) < 0.01);
behindHere = evalin('base', 'largestBehind');
assert(behindHere(3) < 0.6*behindHere(1) && behindHere(1) < 0.4*behindHere(2));
% Panel 6: below the grip the tread moves with the car, above it the wheels spin
iceHere = evalin('base', 'iceRuns');
assert(abs(iceHere(1).Tread(end)/iceHere(1).Speed(end) - 1) < 0.05 && iceHere(2).Tread(end) > 10*iceHere(2).Speed(end));
assert(iceHere(2).Speed(end)/iceHere(1).Speed(end) < 1.15);
close all


%% TEST case: the vehicle-parameter demo runs, and shows what its texts say
figNum = 20038;
titleString = sprintf('TEST case: the vehicle-parameter demo runs, and shows what its texts say (W205)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_playDemo('vehicleParameters');
fcn_INTERNAL_assertSolidLines('vehicleParameters');
assert(numel(findall(groot, 'Type', 'figure')) == 1);   % no parameter window in a hidden run
close all
assert(evalin('base', 'numValues') == 46 && evalin('base', 'sum([valueGroups.NumValues])') == 46);
loadsHere = [evalin('base', 'loadsInFile'); evalin('base', 'loadsFartherBack')];        % N, [front rear]
assert(max(abs(loadsHere - [8172.8 5365.0; 6668.6 6869.2]), [], 'all') < 0.1);
% One value hardly matters, the other changes the turn by 80%
yawRatesHere = evalin('base', 'settledYawRates');                                          % deg/s
assert(abs(yawRatesHere(2)/yawRatesHere(1) - 1) < 0.001 && abs(yawRatesHere(3)/yawRatesHere(1) - 1.80) < 0.01);

%% TEST case: the speed planner demo runs, and shows what its texts say
figNum = 20039;
titleString = sprintf('TEST case: the speed planner demo runs, and shows what its texts say (W204)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_playDemo('speedPlanner');
fcn_INTERNAL_assertSolidLines('speedPlanner');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% The bend: its speed is the limit by hand, and the plan keeps to it
assert(abs(evalin('base', 'bendSpeedLimit') - sqrt(0.9*0.6*9.81*50)) < 0.01);              % m/s
assert(abs(evalin('base', 'min(bendPlan.Speed) - bendSpeedLimit')) < 0.01);
assert(abs(evalin('base', 'bendBrakingDistance') - 42.5) < 0.2);                            % m
% The obstacle: braking distances by hand for friction 0.2, 0.4, 0.6, 0.8 and 1
byHand = 20^2./(2*0.9*(0.2:0.2:1)*9.81);                                                       % m
assert(max(abs(reshape(evalin('base', 'brakingDistances'), 1, []) - byHand)) < 0.2);
assert(abs(evalin('base', 'latePlan.HitSpeed') - 11.62) < 0.05);                            % m/s
% The test track: clockwise takes longer, since its turn takes more friction
assert(max(abs(reshape(evalin('base', 'trackDistances'), 1, []) - [38.9 43.7])) < 0.1);   % m
assert(max(abs(reshape(evalin('base', 'mostTurning'), 1, []) - [0.33 0.67])) < 0.01);

%% TEST case: the parking demo runs, and shows what its texts say
figNum = 20040;
titleString = sprintf('TEST case: the parking demo runs, and shows what its texts say (W198)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('parking');
fcn_INTERNAL_assertSolidLines('parking');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% One path: the turn's radius is wheelbase/tan(20 deg), and the corner lies 12 m
% ahead of the car and 10 m before the spot
radiusByHand = 2.70/tan(20*pi/180);                                                         % m
assert(abs(evalin('base', 'turnRadius') - radiusByHand) < 0.01);
assert(abs(evalin('base', 'approachDistance') - (12 - radiusByHand)) < 0.01);
assert(abs(evalin('base', 'exitDistance') - (10 - radiusByHand)) < 0.01);
% Backing up: before the turn for one spot, after it for the other
assert(evalin('base', 'reachPaths(1,2).ApproachDistance') < -3 && evalin('base', 'reachPaths(1,3).ExitDistance') < -3);
% The drive stays near its path, clear of the parked cars, and below 25 deg of steering
assert(evalin('base', 'largestOffset') < 0.04 && evalin('base', 'driveClosest') > 0.35);       % m
assert(evalin('base', 'largestSteering') < 25);                                             % deg
% Angled spots need less aisle, but never less than the car's width
aislesHere = evalin('base', 'aislesNeeded');                                                % m, 90, 60 and 45 deg
assert(all(diff(aislesHere) < 0) && all(aislesHere > 1.745));
assert(all(evalin('base', 'crossingMargins') > 0));   % every way through the intersection stays in its lanes

%% TEST case: the washboard demo runs, and shows what its texts say
figNum = 20041;
titleString = sprintf('TEST case: the washboard demo runs, and shows what its texts say (W194)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_runComputedAgain('washboard');
fcn_INTERNAL_assertSolidLines('washboard');
assert(numel(findall(groot, 'Type', 'figure')) == 1);
close all
% Straight ahead: faster, the body moves less, and the tires leave the road
rideHere = evalin('base', 'ride');
assert(all(diff(rideHere.BodyHalf) < 0.01) && rideHere.BodyHalf(1) > 1.5 && evalin('base', 'smoothRideFrom') == 8);      % cm, m/s
assert(max(abs(rideHere.Airborne(evalin('base', 'airborneRow'),:) - [24 40])) < 1);         % percent, [front rear], at 10 m/s
assert(abs(evalin('base', 'largestLoad') - 8.65) < 0.1);                                   % kN
% The curve: the smooth road allows 20 m/s, the washboard 14 m/s
assert(isequal(evalin('base', 'topSpeeds'), [20 14]));
assert(abs(evalin('base', 'leaveTime') - 2.9) < 0.1);                                      % s, at 16 m/s
% The hardest turn by hand on the smooth road: a little under friction times g,
% since the front tires slide first. On the washboard about half of it
turnsHere = evalin('base', 'hardestTurns');                                                % m/s^2, [smooth washboard]
assert(all(turnsHere(:,1) < 0.5*9.81) && all(turnsHere(:,1) > 0.9*0.5*9.81));
assert(all(abs(evalin('base', 'turnShares') - 51.5) < 2));                                 % percent
% The front tires slip more than the rear ones on both roads: understeer
assert(all(evalin('base', 'smallestUndersteer') > 0));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8 (8XXXXXX: FAST cases)
%% FAST mode: FigNum=-1 gives the same list and the same text, printed nowhere
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
assert(isequal(fcn_VD_demoRunExample('examples'), fcn_VD_demoRunExample('examples', FigNum=-1)));
[~, slowText] = fcn_VD_demoRunExample('maneuvers', Run=false);
[~, fastText] = fcn_VD_demoRunExample('maneuvers', Run=false, FigNum=-1);
assert(isequal(slowText, fastText));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 9 (9XXXXXX: BUG cases)
%% BUG case: no demo fills a variable that it has not made itself (B025)
% The menu runs every demo in one workspace. A demo that writes x(k) = ... or
% x{k} = ... before making or clearing x writes into the x that another demo
% left there, and may stop with "Subscripted assignment between dissimilar
% structures" (Sean, 2027-01-01: Demo 5 after the roll axis demo). This reads
% the scripts and runs nothing
figNum = 90001;
fprintf(1,'Figure %.0f: BUG case: no demo fills a variable that it has not made itself\n',figNum);
for thisFile = dir(fullfile('DemoScripts', 'script_demo_VD_*.m'))'
	scriptLines = regexprep(splitlines(string(fileread(fullfile('DemoScripts', thisFile.name)))), '^\s*%.*', '');
	isLocalFunction = cumsum(startsWith(scriptLines, 'function ')) > 0;
	scriptLines = scriptLines(~isLocalFunction);
	madeNames = strings(1, 0);
	for ith_line = 1:numel(scriptLines)
		thisLine = scriptLines(ith_line);
		filledName = regexp(thisLine, '^\s*([A-Za-z]\w*)[({][^=]*[)}](\.\w+)*\s*=(?!=)', 'tokens', 'once');
		if ~isempty(filledName)
			assert(ismember(filledName(1), madeNames), '%s fills "%s" without making it first: clear it, or give it a size', ...
				thisFile.name, filledName(1));
		end
		% Names made here: x = ..., [x, y] = ..., or clear x y
		wholeNames = regexp(thisLine, '(?:^|[;,])\s*([A-Za-z]\w*)\s*=(?!=)', 'tokens');
		listedText = [regexp(thisLine, '(?<=^\s*\[)[^=]+(?=\]\s*=)', 'match', 'once') regexp(thisLine, '(?<=^\s*clear )[^%]+', 'match', 'once')];
		listedNames = regexp(strjoin(listedText(~ismissing(listedText))), '[A-Za-z]\w*', 'match');
		madeNames = [madeNames, wholeNames{:}, listedNames]; %#ok<AGROW>
	end
end

%% Fail conditions
if 1==0
	%% An unknown demo
	fcn_VD_demoRunExample('noSuchDemo');
	%% Not text
	fcn_VD_demoRunExample(3);
end

%% Functions follow

%% fcn_INTERNAL_playDemo
function fcn_INTERNAL_playDemo(demoName, varargin)
% Runs a demo as the menu does, but without its waiting times: the demo
% player reads the speed of a menu session, here 1000 times, which is taken
% away again however the demo ends. Every step is still drawn
setappdata(groot, 'demoPanelsSessionSpeed', 1000);
removeSpeed = onCleanup(@() rmappdata(groot, 'demoPanelsSessionSpeed')); %#ok<NASGU>
fcn_VD_demoRunExample(demoName, varargin{:});
end % Ends fcn_INTERNAL_playDemo

%% fcn_INTERNAL_assertSolidLines
function fcn_INTERNAL_assertSolidLines(demoName)
% No demo figure shows a dotted or dashed line (Sean, 2026-12-22, L037).
% Goes through the open demo's steps (all of them in a panel of up to 8
% steps; the first, middle and last of a longer one) and stops at the
% first line, constant line, patch or rectangle that is dotted or dashed.
% Grid lines are not curves: MATLAB draws them inside the axes, with their
% own property (GridLineStyle), so they are not looked at.
demoFigure = findall(groot, 'Type', 'figure', '-function', @(thisFigure) isappdata(thisFigure, 'demoPanelsState'));
assert(isscalar(demoFigure), '%s: expected one demo window, found %d', demoName, numel(demoFigure));
progressAxes = findall(demoFigure, 'Tag', 'demoPanels_progress');
goToStep = get(progressAxes, 'ButtonDownFcn');
demoState = getappdata(demoFigure, 'demoPanelsState');
stepCounts = [demoState.Panels.Nsteps];
lastSteps = cumsum(stepCounts);
for ith_panel = 1:numel(stepCounts)
	stepsToSee = 1:stepCounts(ith_panel);
	if numel(stepsToSee) > 8
		stepsToSee = [1 round(numel(stepsToSee)/2) numel(stepsToSee)];
	end
	for thisStep = stepsToSee
		% A click on the progress bar, at this step
		goToStep(progressAxes, struct('IntersectionPoint', [lastSteps(ith_panel) - stepCounts(ith_panel) + thisStep - 0.5, 0.5, 0]));
		drawnParts = findall(demoFigure, '-property', 'LineStyle');
		lineStyles = get(drawnParts, {'LineStyle'});
		isBroken = ismember(lineStyles, {'--', ':', '-.'});
		% One line may be dotted (D289, Sean, 2026-12-23): the planned route
		% under Demo 18's camera, drawn by PlotRoad on a satellite picture,
		% not beside other curves. Only that one: dotted, white, on a map
		% that fcn_VD_plotDriveOnMap made
		isPlannedRoute = arrayfun(@(part) strcmp(demoName, 'osmRouteDrive') && isgraphics(part, 'line') && ...
			strcmp(part.LineStyle, ':') && isequal(part.Color, [1 1 1]) && isgraphics(part.Parent, 'geoaxes') && ...
			strcmp(part.Parent.Tag, 'fcn_VD_plotDriveOnMap_view'), drawnParts);
		assert(sum(isPlannedRoute) <= 1, '%s: %d dotted route lines, expected at most one', demoName, sum(isPlannedRoute));
		isBroken = isBroken & ~isPlannedRoute;
		assert(~any(isBroken), '%s, panel %d, step %d: %d line(s) dotted or dashed; use a color and a width instead', ...
			demoName, ith_panel, thisStep, sum(isBroken));
	end
end
fcn_INTERNAL_assertPanelTexts(demoName);
end % Ends fcn_INTERNAL_assertSolidLines

%% fcn_INTERNAL_assertPanelTexts
function fcn_INTERNAL_assertPanelTexts(demoName)
% Each panel's text starts with the number the figure shows for it, such as
% "Panel 2 (setup):" or "Panel 3:", and each axis label gives its unit in
% square brackets, such as "Speed [mph]" (template v1.11, the demo guide's
% rules 4 and 14). Looks at the first step of every panel. Counts, fractions
% and ratios have no unit: EDIT HERE, the labels of those, by demo
labelsWithoutUnit = {
	'assessment', "Largest |value| / limit   (past 1 = FAIL; green pass, red fail)"
	'tires', ["F_x / F_z" "F_x / F_z  (braking < 0)" "F_y / F_z" "M_z / (F_z L_p)"]
	'ABS', ["Braking force / load on the wheel" "Slip (0: rolling freely, 1: locked)" "Slip (1: locked)"]
	'speedControl', "Yaw rate / kinematic yaw rate"
	'swingArmPitch', ["Anti-dive 0.30, anti-lift 0.60; together anti-pitch" "Anti-lift 0.20, anti-pitch 0.50" ...
		"Anti-lift, anti-squat 0.40; together anti-pitch" "Anti-squat 0.20, anti-pitch 0.33" "Damping ratio of the hop"]
	'lowFrictionPatch', "Friction \mu, or locked"
	'maneuverEnvelopes', "Number of maneuvers"
	'frictionFromMoment', ["Friction coefficient" "Friction of the road"]
	'workZoneGravel', ["Friction use" "Peak use"]
	'speedPlanner', ["Friction coefficient" "Share for braking" "Share for turning" "Share of the friction"]
};
allowedLabels = [strings(1,0) labelsWithoutUnit{strcmp(labelsWithoutUnit(:,1), demoName), 2}];
demoFigure = findall(groot, 'Type', 'figure', '-function', @(thisFigure) isappdata(thisFigure, 'demoPanelsState'));
assert(isscalar(demoFigure), '%s: expected one demo window, found %d', demoName, numel(demoFigure));
progressAxes = findall(demoFigure, 'Tag', 'demoPanels_progress');
goToStep = get(progressAxes, 'ButtonDownFcn');
demoState = getappdata(demoFigure, 'demoPanelsState');
stepsBefore = [0 cumsum([demoState.Panels.Nsteps])];
for ith_panel = 1:numel(demoState.Panels)
	firstLine = char(demoState.Panels(ith_panel).Lines{1});
	panelName = sprintf('%d', ith_panel);
	if isfield(demoState.Panels, 'Name') && ~isempty(demoState.Panels(ith_panel).Name)
		panelName = char(demoState.Panels(ith_panel).Name); % such as 11a
	end
	assert(~isempty(regexp(firstLine, ['^Panel ' panelName '( \([^)]+\))?: '], 'once')), ...
		'%s: the text of panel %d starts with "%s"', demoName, ith_panel, firstLine(1:min(end, 30)));
	goToStep(progressAxes, struct('IntersectionPoint', [stepsBefore(ith_panel) + 0.5, 0.5, 0]));
	for thisAxes = findobj(demoFigure, 'Type', 'axes', 'Visible', 'on')'
		for thisLabel = {thisAxes.XLabel.String, thisAxes.YLabel.String}
			labelText = strjoin(cellstr(thisLabel{1}), ' ');
			assert(isempty(labelText) || any(string(labelText) == allowedLabels) || ~isempty(regexp(labelText, '\[[^\]]+\]', 'once')), ...
				'%s, panel %d: the axis label "%s" has no unit in square brackets', demoName, ith_panel, labelText);
		end
	end
end
end % Ends fcn_INTERNAL_assertPanelTexts

%% fcn_INTERNAL_runComputedAgain
function fcn_INTERNAL_runComputedAgain(demoName)
% Runs a demo that loads stored results (fcn_VD_demoStoredResults), with
% everything computed again, so that the test runs the library's code and
% not only the stored numbers. When the new results are the same, the
% function leaves the file alone; a rewritten file means that the code
% gives other results now: look at the demo, then commit the new file.
runsFile = fullfile('Data', ['demoData_' demoName '.mat']);
assert(isfile(runsFile), '%s has no stored results: %s is missing', demoName, runsFile);
fileBefore = dir(runsFile);
evalin('base', 'demoRecompute = true;');
fcn_INTERNAL_playDemo(demoName);
fileAfter = dir(runsFile);
assert(isequal(fileBefore.datenum, fileAfter.datenum), ...
	'%s: the stored results no longer match the code; %s was rewritten', demoName, runsFile);
end % Ends fcn_INTERNAL_runComputedAgain

%% fcn_INTERNAL_mapDrawnShare
function changedShare = fcn_INTERNAL_mapDrawnShare(mapAxes)
% The share of a map's plot box that is map picture: a copy of the map is
% printed in a hidden figure, then printed again with its picture taken
% away (basemap "none"); the pixels that change are the picture. Near 1
% for a satellite or street map, near 0 when the picture is missing.
% (MATLAB shows no image objects for the map's tiles, so the pixels are
% what can be checked; measured 2026-12-17, W110.)
sourceFigure = ancestor(mapAxes, 'figure');
copyFigure = figure('Visible', 'off', 'Units', 'pixels', 'Position', getpixelposition(sourceFigure), 'Color', [1 1 1]);
cleanCopy = onCleanup(@() delete(copyFigure)); %#ok<NASGU>
mapCopy = copyobj(mapAxes, copyFigure);
drawnow; pause(2); drawnow;   % time for the map's tiles to arrive
withPicture = print(copyFigure, '-RGBImage', '-r0');
geobasemap(mapCopy, 'none');
drawnow;
withoutPicture = print(copyFigure, '-RGBImage', '-r0');
set(mapCopy, 'Units', 'pixels');
boxPixels = get(mapCopy, 'InnerPosition');
imageHeight = size(withPicture, 1);
rows = max(round(imageHeight - (boxPixels(2) + boxPixels(4))) + 3, 1) : min(round(imageHeight - boxPixels(2)) - 3, imageHeight);
columns = max(round(boxPixels(1)) + 3, 1) : min(round(boxPixels(1) + boxPixels(3)) - 3, size(withPicture, 2));
pixelChange = abs(double(withPicture(rows, columns, :)) - double(withoutPicture(rows, columns, :)));
changedShare = mean(any(pixelChange > 3, 3), 'all');
end % Ends fcn_INTERNAL_mapDrawnShare
