function [examples, echoText] = fcn_VD_demoRunExample(exampleName, options)
%% fcn_VD_demoRunExample
% Runs a VDClass demo by its name, and gives the list of demos to code. The
% list itself is demoList in script_demo_VD.m, whose menu shows it: this
% function reads it there (D381).
% Every demo is a script, script_demo_VD_<name>.m. Running an example
% first prints its title, about how long it takes, which page explains it,
% and the line that runs it, so it can be copied and pasted; then it runs
% that line in the base workspace, so the results are there afterward. The
% script's own code is never printed: open it with edit <script name>
% (Sean, 2026-12-05 23:45).
%
% FORMAT:
%
%      [examples, echoText] = fcn_VD_demoRunExample(exampleName, (Name=Value...))
%
% INPUTS:
%
%      exampleName: one of
%           'examples'    return the list of examples (for building a menu)
%           'last'        print the last example's commands again
%           <a Name>      print and run that example (names: call with
%                         'examples' and look at the Name field)
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Run: true (default) prints the example, then runs its commands;
%      false only prints them.
%
%      FigNum: if -1, skips input checks and printing (fast mode). The
%      demos make their own figures; this function draws none. Default [].
%
% OUTPUTS:
%
%      examples: the list, one element per example, with fields
%           Name           short name, used to run it
%           Group          its topic group, as the menu shows it
%           Title          one line for the menu
%           RunTime        about how long it takes, as text for the menu
%           Script         the demo script's name
%           Commands       the line that runs it, in a cell
%           IsInteractive  true: it asks questions, and does not play as panels
%                          (so code tests print it but do not run it)
%
%      echoText: the text printed for the example ('' for 'examples').
%
% DEPENDENCIES:
%
%      script_demo_VD.m, for the list (the demos themselves call the library)
%
% EXAMPLES:
%
%      examples = fcn_VD_demoRunExample('examples');
%      fcn_VD_demoRunExample('lastChance');
%      fcn_VD_demoRunExample('lowFrictionPatch', Run=false);   % print only
%
%     See the script: script_test_fcn_VD_demoRunExample
%     for a full test suite.
%
% This function was written on 2026_12_05 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * First write (W033 round 1, D071, D072; the CarMesh3D pattern)
%   % * The vehicle-parameters example works on a temporary copy, so no
%   %   demo writes over Data/vehicleParameters_2013ToyotaPriusFour.mat
%   % * The "last chance" example (W042, D059), the same calls as step 8
%   %   of script_demo_VD_maneuverEnvelopes
%   % * Every demo is now a script: fields Setup, Script and RunTime; the
%   %   echo shows only the setup lines and the script's name, never pages
%   %   of code (Sean, 2026-12-05 23:45). lastChance and vehicleParameters
%   %   moved into script_demo_VD_lastChance and
%   %   script_demo_VD_vehicleParameters. New: workflowClosedLoop (built),
%   %   steeringControllersSearch (the same demo, searching again).
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * modelLadder built (script_demo_VD_modelLadder)
%   % * workflowOpenLoop built (script_demo_VD_workflowOpenLoop)
%   % * rk4VsSimulink built (script_demo_VD_rk4VsSimulink)
%   % * maneuvers built (script_demo_VD_maneuvers)
%   % * tires built (script_demo_VD_tires)
%   % * assessment built (script_demo_VD_assessment)
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * Menu items 4 and 5 are now Workflow 3a and 3b (D073):
%   %   trackOneSetting (script_demo_VD_trackOneSetting) and tuneLookAhead
%   %   (script_demo_VD_tuneLookAhead). They replace steeringControllers
%   %   and steeringControllersSearch; script_demo_VD_steeringControllers
%   %   stays in the repo, off the menu
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * plotting built (script_demo_VD_plotting, W051): every menu item
%   %   is now built
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * osmRouteDrive added, the last of the new users' demos
%   %   (script_demo_VD_osmRouteDrive, W096, D132); later the same day its
%   %   text and run time changed, as the drive is now played live (W105)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * The list now feeds the figure menu, fcn_VD_demoMenu (W109, D157);
%   %   run times updated as each demo moved to the panel form
%   % * Run times re-measured: each demo played hidden at speed 1, its
%   %   computing and its steps' Seconds together (MF2, W128); demo 2's
%   %   and the work zone's texts follow their changes; rk4VsSimulink
%   %   now covers all five models (W069)
%   % * Steering controller example 4 (tuneLookAhead) loads its stored
%   %   search: about 35 s of play, no wait before it (MF27, W128)
%   % * osmRouteDrive in the panel form: its text, and its run time
%   %   re-timed (about 1 min of work, measured hidden, then about 70 s
%   %   of panels at speed 1) (W110)
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * Tires: its text names the tire library's panels (the five models
%   %   held to the anchors, their aligning moments, the load rule) and
%   %   its run time is about 45 s (card #2)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * vehicleParameters: its text names the stepped window (W127)
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * Tires: its text follows the demo's new story (D244); the load-rule
%   %   panel is gone
%   % * steeringActuatorDynamics added at the end of the list (script_demo_VD_steeringActuatorDynamics,
%   %   W010): a step of the steering through an actuator, then into st2dof
%   % * tireRelaxation added after it (script_demo_VD_tireRelaxation, W131)
%   % * ABS added after that (script_demo_VD_ABS, W138)
%   % * frictionFromMoment added after that (W142); steeringActuatorDynamics's text
%   %   follows its three new panels (Q344)
%   % * The menu in six groups by topic, in place of "newUsers" and
%   %   "programmers"; new field GroupTitle; steeringControllerWithDynamics
%   %   added (Q350, W152, W149)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * rk4VsSimulink's text and run time follow its new panel (W135)

%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * RunTime of the eight demos that now open at once from stored results

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * lastMomentSwerve added (script_demo_VD_lastMomentSwerve, W159)
%   % * its description and RunTime after Sean's look (D302)
%   % * severalObjects added (script_demo_VD_severalObjects, W159, D307)
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * wheelOnSpring added (script_demo_VD_wheelOnSpring, W180)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * wheelOnSpring became quarterCar (script_demo_VD_quarterCar, D320),
%   %   with six more panels (D321, D323, D326)
%   % * vehicleDrawings added, first in the menu (W185, D325); every later
%   %   demo's number goes up by one
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * roadSurfaces added, first of the road group, now called "Road shape
%   %   and friction" (W190, T027)
%   % * quarterCar has one more panel, a pothole at speed (W190, Q421)
%   % * halfCarPitch added after it (W187); every later demo's number goes up
%   %   by one. Its title says 4 degrees of freedom (Sean, T030)
%   % * halfCarRoll added after that (W191); later numbers go up by one again
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * dt14dofSuspension added after that (W156); later numbers go up by one
%   % * rk4VsSimulink also runs dt14dof (W156)
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * antiRollBar added after dt14dofSuspension (W196); later numbers go up by
%   %   one. halfCarRoll has one panel less, which moved there
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoRunExample
%   % * swingArmPitch added after antiRollBar (W157); later numbers go up by one
%   % * rk4VsSimulink also runs dt14dof with swing arms (W157, Q447), and with a
%   %   higher roll axis (W197)
%   % * rollAxis added after swingArmPitch (W197); later numbers go up by one
%   % * The list of demos moved to script_demo_VD.m, as in the IVSG template
%   %   (W189, D381). Gone: the fields Description, GroupTitle, Setup, IsBuilt

% TO-DO:
%
% (none)

arguments
	exampleName {mustBeTextScalar}
	options.Run (1,1) logical = true
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

exampleName = char(exampleName);
examples = fcn_INTERNAL_examples;

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs
	knownNames = [{examples.Name}, {'examples', 'last'}];
	if ~any(strcmp(exampleName, knownNames))
		error('fcn_VD_demoRunExample:unknownExample', ...
			'Unknown example "%s". Known: %s', exampleName, strjoin(knownNames, ', '));
	end
end

flag_do_plots = 0; %#ok<NASGU> (the demos draw their own figures)

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The last example's text is kept between calls, for 'last'
persistent lastEchoText
if isempty(lastEchoText)
	lastEchoText = '';
end

echoText = '';
switch exampleName
	case 'examples'
		% Only the list is wanted
	case 'last'
		echoText = lastEchoText;
		if ~flag_max_speed && ~isempty(echoText)
			fprintf(1, '%s', echoText);
		end
	otherwise
		thisExample = examples(strcmp({examples.Name}, exampleName));
		echoText = fcn_INTERNAL_echoText(thisExample);
		lastEchoText = echoText;
		if ~flag_max_speed
			fprintf(1, '%s', echoText);
		end
		if options.Run
			% In the base workspace, as if typed there: the results stay
			evalin('base', thisExample.Commands{1});
		end
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing more is plotted here

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_examples
function examples = fcn_INTERNAL_examples
% Reads demoList from script_demo_VD.m, the only list of demos: a row is
% {script's name, 'group: title', about how long it takes}
repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
mainDemoText = strrep(fileread(fullfile(repoRoot, 'script_demo_VD.m')), char(13), '');
listText = regexp(mainDemoText, '(?m)^demoList = \{\n([\s\S]*?)\n\s*\};', 'tokens', 'once');
if isempty(listText)
	error('fcn_VD_demoRunExample:noList', 'No demoList was found in script_demo_VD.m.');
end
rows = regexp(listText{1}, '(?m)^\s*''(script_demo_\w+)'',\s*''((?:[^'']|'''')*)'',\s*''((?:[^'']|'''')*)'';', 'tokens');
examples = struct('Name', {}, 'Group', {}, 'Title', {}, 'RunTime', {}, 'Script', {}, 'Commands', {}, 'IsInteractive', {});
for ith_row = 1:numel(rows)
	thisRow = strrep(rows{ith_row}, '''''', '''');   % a doubled quote is one quote
	titleParts = regexp(thisRow{2}, '^(.*?): (.*)$', 'tokens', 'once');
	if isempty(titleParts)
		error('fcn_VD_demoRunExample:noGroup', 'The title of %s in script_demo_VD.m must start with its group: ''group: title''.', thisRow{1});
	end
	demoText = fileread(fullfile(repoRoot, 'DemoScripts', [thisRow{1} '.m']));
	examples(ith_row) = struct('Name', strrep(thisRow{1}, 'script_demo_VD_', ''), 'Group', string(titleParts{1}), 'Title', titleParts{2}, ...
		'RunTime', thisRow{3}, 'Script', thisRow{1}, 'Commands', {{[thisRow{1} ';']}}, 'IsInteractive', ~contains(demoText, 'fcn_VD_demoPanels('));
end
end % Ends fcn_INTERNAL_examples

%% fcn_INTERNAL_echoText
function echoText = fcn_INTERNAL_echoText(thisExample)
% The text printed before an example runs: title, time, where it is explained,
% and the few lines that run it; never the script's own code
rule = repmat('=', 1, 78);
lines = [{'', rule, sprintf('%% %s (%s)', thisExample.Title, thisExample.RunTime), ...
	sprintf('%% What it shows: Documents/Documentation_VD_DemoExplanation_%s.md', thisExample.Name), ...
	'% ----- To run it again, copy and paste: -----'}, thisExample.Commands, ...
	{sprintf('%% ----- To read or change it: edit %s -----', thisExample.Script)}, {rule, ''}];
echoText = sprintf('%s\n', lines{:});
end % Ends fcn_INTERNAL_echoText
