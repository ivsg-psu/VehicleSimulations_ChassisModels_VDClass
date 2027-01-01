function [examples, echoText] = fcn_VD_demoRunExample(exampleName, options)
%% fcn_VD_demoRunExample
% The list of VDClass demos, and how to run one: the menu in
% script_demo_VD.m is built from this list (W033, D029, D071, D072).
% Every demo is a script, script_demo_VD_<topic>.m. Running an example
% first prints its title, about how long it takes, what it shows, and the
% few lines that run it (any setup, then the script's name), so they can
% be copied and pasted; then it runs those lines in the base workspace,
% so the results are there afterward. The script's own code is never
% printed: open it with edit <script name> (Sean, 2026-12-05 23:45).
% A demo that is not built yet prints that it is coming and runs nothing.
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
%           Name        short name, used to run it
%           Group       short name of its topic group (see groupTitles)
%           GroupTitle  the group's title, as the menu shows it
%           Title       one line for the menu
%           Description what it shows, in a few sentences
%           RunTime     about how long it takes, as text for the menu
%           Setup       cell column of lines run before the script ({} if
%                       none), for example a flag the script reads
%           Script      the demo script's name ('' if not built)
%           Commands    Setup, then the script's name: the lines it runs
%           IsBuilt     false: the menu says "coming", nothing runs
%           IsInteractive  true: it asks questions in the Command Window
%                       (so code tests print it but do not run it)
%
%      echoText: the text printed for the example ('' for 'examples').
%
% DEPENDENCIES:
%
%      (none; the demos themselves call the library)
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

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - Build the demos marked "coming", one at a time (D071)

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
		if options.Run && thisExample.IsBuilt
			% In the base workspace, as if typed there: the results stay
			evalin('base', strjoin(thisExample.Commands, newline));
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
% ---- EDIT HERE: the demos ----
% One block per demo. Script is the demo script's name; Setup holds any
% lines run before it (keep it to a line or two: this is what users copy).
% A demo not built yet has Script = '' and the menu shows it as "coming".
% RunTime is what the menu shows: re-time a demo after changing it.
% Everything runs in the base workspace, from the repo's root folder.
examples = struct('Name', {}, 'Group', {}, 'GroupTitle', {}, 'Title', {}, 'Description', {}, 'RunTime', {}, ...
	'Setup', {}, 'Script', {}, 'Commands', {}, 'IsBuilt', {}, 'IsInteractive', {});

% The groups, in the menu's order (Sean, 2026-12-22, Q350 A, D273): by topic,
% so that each demo uses only what an earlier one showed. A demo's Group is
% the short name; the menu shows the title. Refer to a demo by its name or
% title, never by its number: the numbers change when a demo is added.
groupTitles = { ...
	'models', 'Models'; ...
	'parts', 'Vehicle and its parts'; ...
	'maneuvers', 'Maneuvers, scoring, plotting'; ...
	'drivers', 'Drivers'; ...
	'roadFriction', 'Road shape and friction'; ...
	'backward', 'Working backward'};

% ---- Models ----
examples(end+1).Name = 'vehicleDrawings';
examples(end).Group = "models";
examples(end).Title = 'The vehicle drawings side by side, and the functions that draw them';
examples(end).Description = ['One image with the stick-figure vehicles next to each other: the five models from above, the vehicle from the side, and the spring ' ...
	'and damper, each with the function and option that draws it; then how to read a drawing, and five lines that draw your own (W185).'];
examples(end).RunTime = 'about 25 s';
examples(end).Script = 'script_demo_VD_vehicleDrawings';

examples(end+1).Name = 'modelLadder';
examples(end).Group = "models";
examples(end).Title = 'Models from simple to detailed: the same steering into point mass, kinematic bicycle, st2dof';
examples(end).Description = ['The same open-loop steering and speed go into three models of growing detail ' ...
	'(D030), one at a time, on one figure: the point mass and the kinematic bicycle lie on top of each other; ' ...
	'st2dof, whose tires must slip, turns later and less.'];
examples(end).RunTime = 'about 25 s';
examples(end).Script = 'script_demo_VD_modelLadder';

examples(end+1).Name = 'modelLadderAnimated';
examples(end).Group = "models";
examples(end).Title = 'The model ladder animated: all five models on one winding road, side by side';
examples(end).Description = ['Point mass, kinematic bicycle, st2dof, st5dof and dt7dof drive the same winding road ' ...
	'at 20 m/s, each on its own road, steered by the same driver; the camera climbs from the simplest model to ' ...
	'the most detailed; buttons under the drive jump the camera to any two neighboring models. Each is drawn as a ' ...
	'stick figure: wheels, slip and tire forces where the model has them. A summary, then one panel per zone of ' ...
	'the road (W070, W095, W128).'];
examples(end).RunTime = 'about 1 min 10 s';
examples(end).Script = 'script_demo_VD_modelLadderAnimated';

examples(end+1).Name = 'rk4VsSimulink';
examples(end).Group = "models";
examples(end).Title = 'Every model run by RK4 in MATLAB and by Simulink, and their difference';
examples(end).Description = ['All six models, each on one simple maneuver, run by RK4 in MATLAB and by Simulink: ' ...
	'they agree to round-off, while a coarser time step, or holding an input for each step, changes the answer ' ...
	'far more; then runs with swing arms, a higher roll axis, a steering actuator, other inputs, time steps and limits (W069, W150, W135, W156, W157). Needs Simulink.'];
examples(end).RunTime = 'about 1 min';
examples(end).Script = 'script_demo_VD_rk4VsSimulink';


% ---- Vehicle and its parts ----
examples(end+1).Name = 'vehicleParameters';
examples(end).Group = "parts";
examples(end).Title = 'Vehicle parameters: view and edit them in a stepped window (fcn_VD_vehicleParameterWindow), on a COPY';
examples(end).Description = ['Opens a window on a temporary copy of the Prius file: one group of fields per step (masses, lengths, inertia, tires and steering, engine), a drawing that redraws as values change, and a check-and-save step that lists the changes and warns where fields disagree. The copy is in the ' ...
	'computer''s temporary folder, so the file in Data is never changed. To edit your own vehicle, ' ...
	'give the function your own file instead of the copy.'];
examples(end).RunTime = 'waits for your answers';
examples(end).Script = 'script_demo_VD_vehicleParameters';
examples(end).IsInteractive = true;

examples(end+1).Name = 'tires';
examples(end).Group = "parts";
examples(end).Title = 'The tire models side by side on the same slips and loads';
examples(end).Description = ['How a slipping tire makes a lateral force, a longitudinal force and an aligning ' ...
	'moment: the linear tire (st2dof), then the brush tire, dry and wet; braking while turning on the friction ' ...
	'circle, one tire model at a time; the slip angle where the linear tire stops being right; then the five ' ...
	'models of the tire library held to the same anchors, side by side.'];
examples(end).RunTime = 'about 45 s';
examples(end).Script = 'script_demo_VD_tires';

examples(end+1).Name = 'steeringActuatorDynamics';
examples(end).Group = "parts";
examples(end).Title = 'Steering actuator dynamics, and what they do to a car and its driver';
examples(end).Description = ['A step of the steering, instantaneous and through an actuator (3 Hz bandwidth, critically damped); ' ...
	'both into dt7dof at 20 m/s, open loop (SteeringSubsystem=): the same motion, a little later; then a driver tuned ' ...
	'without the actuator drives a lane change with it, and the car weaves (W010, Q344).'];
examples(end).RunTime = 'about 35 s';
examples(end).Script = 'script_demo_VD_steeringActuatorDynamics';

examples(end+1).Name = 'tireRelaxation';
examples(end).Group = "parts";
examples(end).Title = 'Tire relaxation length, what it is and what it does to the car';
examples(end).Description = ['A tire''s force builds up only after it has rolled some distance: one tire after a step of its ' ...
	'slip angle, at 20 and 5 m/s, over distance and over time; then the same steering step into st2dof at both speeds, ' ...
	'without and with relaxation (TireRelaxationLength=): the slow car changes the most (W131).'];
examples(end).RunTime = 'about 20 s';
examples(end).Script = 'script_demo_VD_tireRelaxation';

examples(end+1).Name = 'ABS';
examples(end).Group = "parts";
examples(end).Title = 'Anti-lock brakes (ABS), what they do to a wheel and to the car';
examples(end).Description = ['Braking harder than a wet road allows, on dt7dof: one front wheel locking, then kept rolling by ABS ' ...
	'(BrakeSubsystem=); then the same braking while steering around a stopped car, without and with ABS (W138).'];
examples(end).RunTime = 'about 35 s';
examples(end).Script = 'script_demo_VD_ABS';

examples(end+1).Name = 'quarterCar';
examples(end).Group = "parts";
examples(end).Title = 'A quarter-car on its spring and damper, moved up and down by the road';
examples(end).Description = ['The first suspension animation: a quarter of the car''s body (306 kg) on a spring (1.5 Hz, damping ratio 0.45) ' ...
	'above a rigid tire drives along a smooth random road, seen from the side; the spring shortens and lengthens. Before it, ' ...
	'the ways to draw the damper; after it, a rougher road, and the moments where the tire lifts off; then an extreme one, ' ...
	'where it flies; last, sharp edges in slow motion, with a tire that compresses, a round tire, a pivot arm, and a pothole at 20 m/s on a road smoothed for the tire (W180 to W190).'];
examples(end).RunTime = 'about 1 min 12 s';
examples(end).Script = 'script_demo_VD_quarterCar';

examples(end+1).Name = 'halfCarPitch';
examples(end).Group = "parts";
examples(end).Title = 'A half-car with 4 degrees of freedom: heave, pitch, two wheels';
examples(end).Description = ['One side of a car at steady speed, seen from the side: half the body on its front and rear wheel. Its four motions: ' ...
	'the body up and down and nose up or down, and each wheel; a speed bump at three speeds, with the force on the tire; waves that make the car only ' ...
	'heave or only pitch; and how the pitch inertia decides whether the rear feels what happens in front. All in real time (W187).'];
examples(end).RunTime = 'about 1 min';
examples(end).Script = 'script_demo_VD_halfCarPitch';

examples(end+1).Name = 'halfCarRoll';
examples(end).Group = "parts";
examples(end).Title = 'A half-car with 4 degrees of freedom: heave, roll, two wheels';
examples(end).Description = ['A car driving straight ahead, seen from the rear: half the body on a left and a right wheel. Its four motions: ' ...
	'the body up and down and leaning, and each wheel; a bump under one side, with the force on each tire; waves that make the car only heave or ' ...
	'only roll; and how the roll inertia decides whether the left feels the right. All in real time (W191).'];
examples(end).RunTime = 'about 25 s';
examples(end).Script = 'script_demo_VD_halfCarRoll';

examples(end+1).Name = 'dt14dofSuspension';
examples(end).Group = "parts";
examples(end).Title = 'A four-wheel car on its suspension, with 14 degrees of freedom';
examples(end).Description = ['The whole car: dt7dof with a body that heaves, rolls and pitches on four springs, and wheels that move up and down. ' ...
	'Its motions; a bump under one side, first in front, then in the rear; roads that only heave, only roll, only pitch it, or only work the springs; rough ground; ' ...
	'and steering from side to side: does a wheel lift? Then the same with a very high center of mass. All in real time (W156).'];
examples(end).RunTime = 'about 1 min 35 s';
examples(end).Script = 'script_demo_VD_dt14dofSuspension';

examples(end+1).Name = 'antiRollBar';
examples(end).Group = "parts";
examples(end).Title = 'What anti-roll bars do, in turns and over a bump';
examples(end).Description = ['The four-wheel car on its suspension, without and with anti-roll bars. What the bar is and when it pushes; how much less the car leans ' ...
	'in a steady turn and when steered from side to side; a bar only in front, or only at the rear, which changes how the car turns; and a bump under one side, ' ...
	'where bars roll the car more. All in real time (W196).'];
examples(end).RunTime = 'about 40 s';
examples(end).Script = 'script_demo_VD_antiRollBar';

examples(end+1).Name = 'swingArmPitch';
examples(end).Group = "parts";
examples(end).Title = 'How the pivot of a suspension''s swing arm affects pitch';
examples(end).Description = ['The four-wheel car on its suspension brakes and accelerates, and its body pitches. What a suspension arm does about that, and the design line that says where its pivot ' ...
	'must be: anti-dive, anti-lift and anti-pitch in braking; anti-squat or anti-pitch in acceleration, with rear-, front- and four-wheel drive, solid axles and independent suspensions; ' ...
	'one pivot for both; and what a very short arm does to wheel hop (W157).'];
examples(end).RunTime = 'about 1 min 40 s';
examples(end).Script = 'script_demo_VD_swingArmPitch';

examples(end+1).Name = 'rollAxis';
examples(end).Group = "parts";
examples(end).Title = 'What the height of the roll axis does, in turns and over a bump';
examples(end).Description = ['The four-wheel car on its suspension, with its roll centers on the road and above it. What a roll center and the roll axis are, and the lever that leans the body; ' ...
	'how much less the car leans in a turn with a higher axis; a higher center at one axle only, which changes how the car turns; and a bump under one side, where a high axis ' ...
	'pushes the tires sideways, beside a car with anti-roll bars (W197).'];
examples(end).RunTime = 'about 30 s';
examples(end).Script = 'script_demo_VD_rollAxis';


% ---- Maneuvers, scoring, plotting ----
examples(end+1).Name = 'maneuvers';
examples(end).Group = "maneuvers";
examples(end).Title = 'The standard reference paths and steering test cases';
examples(end).Description = ['Every standard reference path (for a driver, closed loop) and steering test case ' ...
	'(given in advance, open loop), each drawn and labeled with the one call that makes it.'];
examples(end).RunTime = 'about 30 s';
examples(end).Script = 'script_demo_VD_maneuvers';

examples(end+1).Name = 'assessment';
examples(end).Group = "maneuvers";
examples(end).Title = 'Assessment: lateral error, arrival-time error, steering limits, pass/fail windows';
examples(end).Description = ['One closed-loop run (the one from steering controller example 2) judged by six tests: lateral error ' ...
	'(whole run, a strict limit, and settled at the end), arrival-time error, steering angle and rate, each with ' ...
	'its own call; then all of them in one call to fcn_VD_driverAssessment, and how close each came to its limit.'];
examples(end).RunTime = 'about 30 s';
examples(end).Script = 'script_demo_VD_assessment';

examples(end+1).Name = 'plotting';
examples(end).Group = "maneuvers";
examples(end).Title = 'Every plotting function on one run, each in a tile of one figure';
examples(end).Description = ['One dt7dof run (a lane change with light braking) drawn by all 17 fcn_VD_plot* ' ...
	'time-history functions, each given a tile''s axes as its last input instead of a figure number (W051): ' ...
	'path, speeds, yaw, steering and torque, accelerations, wheels, and the tire slips, loads and forces.'];
examples(end).RunTime = 'about 30 s';
examples(end).Script = 'script_demo_VD_plotting';


% ---- Drivers ----
examples(end+1).Name = 'workflowOpenLoop';
examples(end).Group = "drivers";
examples(end).Title = 'Steering controller example 1: drive st2dof open loop (steering given in advance)';
examples(end).Description = ['The steering for a lane change is planned in advance (on the kinematic bicycle); ' ...
	'st2dof gets exactly that steering, with nothing watching where it goes, and lands about a meter short of ' ...
	'the new lane''s center. One figure fills in step by step.'];
examples(end).RunTime = 'about 15 s';
examples(end).Script = 'script_demo_VD_workflowOpenLoop';

examples(end+1).Name = 'workflowClosedLoop';
examples(end).Group = "drivers";
examples(end).Title = 'Steering controller example 2: drive st2dof closed loop (a driver follows a path)';
examples(end).Description = ['A reference path goes to a driver (a look-ahead steering controller), the driver ' ...
	'steers st2dof, and the vehicle''s position goes back to the driver each step; the lateral error and the ' ...
	'steering are assessed. One figure fills in step by step.'];
examples(end).RunTime = 'about 20 s';
examples(end).Script = 'script_demo_VD_workflowClosedLoop';

examples(end+1).Name = 'trackOneSetting';
examples(end).Group = "drivers";
examples(end).Title = 'Steering controller example 3: one controller setting drives a sharp lane change, animated and scored';
examples(end).Description = ['A look-ahead steering controller drives dt7dof through a 45 m lane change at 25 m/s ' ...
	'(speed held). The run is animated, then reduced to two numbers, peak lateral error and peak steering ' ...
	'rate: one dot on the trade-off plane (D073, W054).'];
examples(end).RunTime = 'about 45 s';
examples(end).Script = 'script_demo_VD_trackOneSetting';

examples(end+1).Name = 'tuneLookAhead';
examples(end).Group = "drivers";
examples(end).Title = 'Steering controller example 4: tune the look-ahead controller: the trade-off plane and its Pareto front';
examples(end).Description = ['The run of steering controller example 3, repeated for 65 settings of look-ahead and gain (the search ' ...
	'is stored after its first run, so it starts quickly). Each run is a dot on the trade-off plane, the limits are shaded zones, and the Pareto front ' ...
	'shows the best settings (D078, W055).'];
examples(end).RunTime = 'about 35 s';
examples(end).Script = 'script_demo_VD_tuneLookAhead';

examples(end+1).Name = 'steeringControllerWithDynamics';
examples(end).Group = "drivers";
examples(end).Title = 'Steering controller example 5: tune the driver with actuator dynamics and tire relaxation in the loop';
examples(end).Description = ['A steering actuator and the tires'' relaxation both make the side force arrive late. A driver tuned ' ...
	'without them weaves when they are added; searched again with both in the loop, a driver is found that settles ' ...
	'(SteeringSubsystem=, TireRelaxationLength=; W149).'];
examples(end).RunTime = 'about 1 min 15 s';
examples(end).Script = 'script_demo_VD_steeringControllerWithDynamics';

examples(end+1).Name = 'brakeAndSwerve';
examples(end).Group = "drivers";
examples(end).Title = 'Braking and swerving with st5dof and dt7dof';
examples(end).Description = ['Brush-tire parameters, stopping distance against brake torque, an open-loop swerve, ' ...
	'a closed-loop lane change while braking, and split-mu braking with friction set per wheel.'];
examples(end).RunTime = 'about 35 s';
examples(end).Script = 'script_demo_VD_brakeAndSwerve';

examples(end+1).Name = 'osmRouteDrive';
examples(end).Group = "drivers";
examples(end).Title = 'From a map to a drive: across the Penn State campus as fast as the tires allow';
examples(end).Description = ['OpenStreetMap data gives the road route from the Reber Building to the Berkey ' ...
	'Creamery and its speed limits; a speed plan keeps within the tires'' grip; dt7dof drives it. The drive is played as ' ...
	'panels, three ways at once: along the route, from above the car, and as speed against distance (W096, W105, W110). ' ...
	'The map pictures need the internet.'];
examples(end).RunTime = 'about 1 min 25 s';
examples(end).Script = 'script_demo_VD_osmRouteDrive';


% ---- Road shape and friction ----
examples(end+1).Name = 'roadSurfaces';
examples(end).Group = "roadFriction";
examples(end).Title = 'Roads with shape: grades, bumps, potholes and rough ground, as a grid of heights';
examples(end).Description = ['Eight ready-made test roads for the suspension models, each in four views: in 3D, its height from above, the height along ' ...
	'the wheel tracks, and its friction. How few grid lines a road needs, height and friction on separate grids, and the lines that make ' ...
	'your own road. The cars do not feel the heights yet: that comes with their suspension (W190).'];
examples(end).RunTime = 'about 1 min 20 s';
examples(end).Script = 'script_demo_VD_roadSurfaces';

examples(end+1).Name = 'lowFrictionPatch';
examples(end).Group = "roadFriction";
examples(end).Title = 'Driving over low-friction patches';
examples(end).Description = ['Roads whose friction changes from place to place: braking across an ice patch, ' ...
	'a lane change over a slippery patch, and split-mu braking with and without a driver steering. ' ...
	'The friction under each wheel is looked up every step.'];
examples(end).RunTime = 'about 25 s';
examples(end).Script = 'script_demo_VD_lowFrictionPatch';

examples(end+1).Name = 'workZoneGravel';
examples(end).Group = "roadFriction";
examples(end).Title = 'A work zone shifts traffic onto a gravel shoulder: do pavement-tuned drivers cope?';
examples(end).Description = ['A 45 mph work zone moves the lane onto a gravel shoulder. Two steering controllers ' ...
	'tuned on pavement (never retuned) drive it as the taper gets shorter, over one moving gravel patch, and with ' ...
	'softer tires; about 170 runs, stored in a data file after the first run (about 4 min more), told step by ' ...
	'step on one figure (W061).'];
examples(end).RunTime = 'about 1 min 45 s';
examples(end).Script = 'script_demo_VD_workZoneGravel';

examples(end+1).Name = 'frictionFromMoment';
examples(end).Group = "roadFriction";
examples(end).Title = 'Reading the road''s friction from a tire''s aligning moment';
examples(end).Description = ['How the twist of a cornering tire tells the road''s friction; a car (dt7dof) that turns and then ' ...
	'brakes, read by an estimator that ignores the wheel slip and by one that is told it; and a map of ' ...
	'steering against friction: where the method works, and where it does not (W142).'];
examples(end).RunTime = 'about 55 s';
examples(end).Script = 'script_demo_VD_frictionFromMoment';


% ---- Working backward ----
examples(end+1).Name = 'maneuverEnvelopes';
examples(end).Group = "backward";
examples(end).Title = 'Maneuver envelopes and the point of no return';
examples(end).Description = ['What can this vehicle do from here, and what can it no longer avoid? Turning ' ...
	'capability, steering primitives, one solver call for thousands of maneuvers, the envelope, placing it by a ' ...
	'transform, an obstacle seen from the vehicle, and the point of no return.'];
examples(end).RunTime = 'about 45 s';
examples(end).Script = 'script_demo_VD_maneuverEnvelopes';

examples(end+1).Name = 'lastChance';
examples(end).Group = "backward";
examples(end).Title = 'The last chance to avoid an obstacle in the lane, at every speed';
examples(end).Description = ['Driving straight at a 10 in cube in the lane: how close can it get before nothing ' ...
	'the driver does will miss it? The gap from the front bumper at the point of no return, for braking only, ' ...
	'steering only and either, on a dry and a wet road (W042, D059).'];
examples(end).RunTime = 'about 20 s';
examples(end).Script = 'script_demo_VD_lastChance';

examples(end+1).Name = 'lastMomentSwerve';
examples(end).Group = "backward";
examples(end).Title = 'The last moment to swerve around an object, looked up instead of simulated';
examples(end).Description = ['A box, then a car parked partly in the lane: where is the last place to start a lane change to the ' ...
	'left, on a straight road and on curves? Paths simulated once are looked up from the road''s curvature. Hard ' ...
	'steering against a lane change; checks against the real car and against a search that simulates; ' ...
	'and whether the method works, over 150 cases (W159).'];
examples(end).RunTime = 'about 2 min 30 s';
examples(end).Script = 'script_demo_VD_lastMomentSwerve';

examples(end+1).Name = 'severalObjects';
examples(end).Group = "backward";
examples(end).Title = 'The last moment to swerve around several objects at once';
examples(end).Description = ['Goes on from the demo before it: a van behind the parked car, a queue in the left lane, a truck across ' ...
	'the road further on, and a car at an angle given as many boxes. One rule finds the last moment for all of them: slide the ' ...
	'swerve back until it touches none. Checked with the simulated car, also in random scenes (W159).'];
examples(end).RunTime = 'about 1 min 30 s';
examples(end).Script = 'script_demo_VD_severalObjects';
% ---- end of EDIT HERE ----

% Filled in from the above: the group's title, the lines each demo runs, and whether it is built
for ith_example = 1:numel(examples)
	examples(ith_example).GroupTitle = groupTitles{strcmp(groupTitles(:,1), examples(ith_example).Group), 2};
	thisSetup = examples(ith_example).Setup;
	if isempty(thisSetup)
		thisSetup = {};
	end
	examples(ith_example).Setup = reshape(thisSetup, [], 1);
	examples(ith_example).IsBuilt = ~isempty(examples(ith_example).Script);
	if examples(ith_example).IsBuilt
		examples(ith_example).Commands = [examples(ith_example).Setup; {[examples(ith_example).Script ';']}];
	else
		examples(ith_example).Commands = {};
		examples(ith_example).RunTime = 'coming';
	end
	if isempty(examples(ith_example).IsInteractive)
		examples(ith_example).IsInteractive = false;
	end
end
end % Ends fcn_INTERNAL_examples

%% fcn_INTERNAL_echoText
function echoText = fcn_INTERNAL_echoText(thisExample)
% The text printed before an example runs: title, time, what it shows,
% and the few lines that run it; never the script's own code
rule = repmat('=', 1, 78);
lines = {'', rule, sprintf('%% %s (%s)', thisExample.Title, thisExample.RunTime)};
lines = [lines, strcat({'% '}, fcn_INTERNAL_wrap(thisExample.Description, 74))];
if thisExample.IsBuilt
	lines = [lines, {'% ----- To run it again, copy and paste: -----'}, ...
		reshape(thisExample.Commands, 1, []), ...
		{sprintf('%% ----- To read or change it: edit %s -----', thisExample.Script)}, {rule, ''}];
else
	lines = [lines, {'% (coming: this demo is not built yet; nothing runs)'}, {rule, ''}];
end
echoText = sprintf('%s\n', lines{:});
end % Ends fcn_INTERNAL_echoText

%% fcn_INTERNAL_wrap
function lines = fcn_INTERNAL_wrap(text, width)
% Splits text into lines of at most width characters, at spaces
words = strsplit(char(text), ' ');
lines = {};
thisLine = '';
for ith_word = 1:numel(words)
	if isempty(thisLine)
		thisLine = words{ith_word};
	elseif numel(thisLine) + 1 + numel(words{ith_word}) <= width
		thisLine = [thisLine ' ' words{ith_word}]; %#ok<AGROW>
	else
		lines{end+1} = thisLine; %#ok<AGROW>
		thisLine = words{ith_word};
	end
end
if ~isempty(thisLine)
	lines{end+1} = thisLine;
end
end % Ends fcn_INTERNAL_wrap
