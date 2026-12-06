function [examples, echoText] = fcn_VD_demoRunExample(exampleName, options)
%% fcn_VD_demoRunExample
% The list of VDClass demos, and how to run one: the menu in
% script_demo_VD.m is built from this list (W033, D029, D071, D072).
% Running an example first prints its title, what it shows, and the exact
% commands it runs, so they can be copied and pasted; then it runs those
% commands in the base workspace, so their results are there afterward.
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
%           Group       "newUsers" or "programmers" (D029)
%           Title       one line for the menu
%           Description what it shows, in a few sentences
%           Commands    cell column of the lines it runs ({} if not built)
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

if flag_check_inputs
	knownNames = [{examples.Name}, {'examples', 'last'}];
	if ~any(strcmp(exampleName, knownNames))
		error('fcn_VD_demoRunExample:unknownExample', ...
			'Unknown example "%s". Known: %s', exampleName, strjoin(knownNames, ', '));
	end
end

flag_do_plots = 0; %#ok<NASGU> (the demos draw their own figures)

%% Main code starts here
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
% ---- EDIT HERE: the demos, in menu order (D029: new users first) ----
% One block per demo. A demo that is not built yet has IsBuilt = false
% and no commands; the menu shows it as "coming". Every command runs in
% the base workspace, from the repo's root folder.
examples = struct('Name', {}, 'Group', {}, 'Title', {}, 'Description', {}, ...
	'Commands', {}, 'IsBuilt', {}, 'IsInteractive', {});

% ---- For new users ----
examples(end+1).Name = 'modelLadder';
examples(end).Group = "newUsers";
examples(end).Title = 'Models from simple to detailed: the same steering into point mass, kinematic bicycle, st2dof';
examples(end).Description = ['The same open-loop steering and speed go into three models of growing detail ' ...
	'(D030); their paths and states are drawn on top of each other, so the differences show.'];
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'workflowOpenLoop';
examples(end).Group = "newUsers";
examples(end).Title = 'Workflow 1 of 3: drive st2dof open loop (steering given in advance)';
examples(end).Description = 'A maneuver gives steering in advance; st2dof drives it; the results are plotted.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'workflowClosedLoop';
examples(end).Group = "newUsers";
examples(end).Title = 'Workflow 2 of 3: drive st2dof closed loop (a driver follows a path)';
examples(end).Description = ['A reference path goes to a driver (a steering controller), the driver steers st2dof, ' ...
	'and the vehicle''s states go back to the driver; the tracking error is assessed and plotted.'];
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'steeringControllers';
examples(end).Group = "newUsers";
examples(end).Title = 'Workflow 3 of 3: tune and choose a steering controller (script_demo_VD_steeringControllers)';
examples(end).Description = ['Maneuvers, the four steering controllers and their knobs, st2dof driven by an untuned ' ...
	'controller, assessment (is it good enough?), a search over each controller''s knobs, and the tuned ' ...
	'controllers side by side. Uses the saved search in Data/steeringControllerTuning_st2dof.mat, so it takes seconds.'];
examples(end).Commands = {'script_demo_VD_steeringControllers;'};
examples(end).IsBuilt = true;

examples(end+1).Name = 'rk4VsSimulink';
examples(end).Group = "newUsers";
examples(end).Title = 'The same st2dof run by RK4 in MATLAB and by Simulink, and their difference';
examples(end).Description = 'One maneuver, two solvers of the same model; their results and the difference are plotted.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

% ---- For programmers: one per group ----
examples(end+1).Name = 'vehicleParameters';
examples(end).Group = "programmers";
examples(end).Title = 'Vehicle parameters: view and edit them in a menu (fcn_VD_getStudentVehicle), on a COPY';
examples(end).Description = ['Opens the vehicle-parameter menu on a temporary copy of the Prius file, in the ' ...
	'computer''s temporary folder, so the file in Data is never changed. To edit your own vehicle, ' ...
	'give the function your own file instead of the copy.'];
examples(end).Commands = {
	'% A temporary copy: changes made in the menu are saved to the copy only'
	'demoVehicleFile = fullfile(tempdir, ''vehicleParameters_VDClassDemoCopy.mat'');'
	'copyfile(fullfile(''Data'', ''vehicleParameters_2013ToyotaPriusFour.mat''), demoVehicleFile, ''f'');'
	'vehicleParameters = fcn_VD_getStudentVehicle(demoVehicleFile, 1);   % any figure number but -1 opens the menu'
	'disp(vehicleParameters);'
	};
examples(end).IsBuilt = true;
examples(end).IsInteractive = true;

examples(end+1).Name = 'maneuvers';
examples(end).Group = "programmers";
examples(end).Title = 'Maneuvers: the standard reference paths and steering test cases';
examples(end).Description = 'Every standard path and test case drawn, with the call that makes it.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'tires';
examples(end).Group = "programmers";
examples(end).Title = 'Tires: the tire models side by side on the same slips and loads';
examples(end).Description = 'Linear and brush tires today; more after W032.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'brakeAndSwerve';
examples(end).Group = "programmers";
examples(end).Title = 'Chassis: braking and swerving with st5dof and dt7dof (script_demo_VD_brakeAndSwerve)';
examples(end).Description = ['Brush-tire parameters, stopping distance against brake torque, an open-loop swerve, ' ...
	'a closed-loop lane change while braking, and split-mu braking with friction set per wheel.'];
examples(end).Commands = {'script_demo_VD_brakeAndSwerve;'};
examples(end).IsBuilt = true;

examples(end+1).Name = 'assessment';
examples(end).Group = "programmers";
examples(end).Title = 'Assessment: lateral error, arrival-time error, steering limits, pass/fail windows';
examples(end).Description = 'The assessment functions on one saved run.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'plotting';
examples(end).Group = "programmers";
examples(end).Title = 'Plotting: the plotting tools on one saved run';
examples(end).Description = 'Each plotting function, on the same results.';
examples(end).Commands = {};
examples(end).IsBuilt = false;

examples(end+1).Name = 'lowFrictionPatch';
examples(end).Group = "programmers";
examples(end).Title = 'Environment: driving over low-friction patches (script_demo_VD_lowFrictionPatch)';
examples(end).Description = ['Roads whose friction changes from place to place: braking across an ice patch, ' ...
	'a lane change over a slippery patch, and split-mu braking with and without a driver steering. ' ...
	'The friction under each wheel is looked up every step.'];
examples(end).Commands = {'script_demo_VD_lowFrictionPatch;'};
examples(end).IsBuilt = true;

examples(end+1).Name = 'maneuverEnvelopes';
examples(end).Group = "programmers";
examples(end).Title = 'Real-time tools: maneuver envelopes and the point of no return (script_demo_VD_maneuverEnvelopes)';
examples(end).Description = ['What can this vehicle do from here, and what can it no longer avoid? Turning ' ...
	'capability, steering primitives, one solver call for thousands of maneuvers, the envelope, placing it by a ' ...
	'transform, an obstacle seen from the vehicle, and the point of no return.'];
examples(end).Commands = {'script_demo_VD_maneuverEnvelopes;'};
examples(end).IsBuilt = true;

examples(end+1).Name = 'lastChance';
examples(end).Group = "programmers";
examples(end).Title = 'Real-time tools: the last chance to avoid an obstacle in the lane, at every speed (W042)';
examples(end).Description = ['Driving straight at a 10 in cube in the lane: how close can it get before nothing ' ...
	'the driver does will miss it? The gap from the front bumper at the point of no return, for braking only, ' ...
	'steering only and either, on a dry and a wet road (step 8 of script_demo_VD_maneuverEnvelopes, D059).'];
examples(end).Commands = {
	'% The vehicle and the 10 in (0.254 m) test cube, 160 m ahead'
	'load(fullfile(''Data'', ''vehicleParameters_2013ToyotaPriusFour.mat''), ''vehicleParameters'');'
	'cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1];'
	'cubeFar = cube + [160 0];'
	'pathXFar = (0:0.1:159)'';'
	'pathPosesFar = [pathXFar zeros(size(pathXFar)) zeros(size(pathXFar))];'
	'timesLong = (0:0.01:3)'';'
	'[~, growthPrius] = fcn_VD_maneuverEnvelopesGrowObstacle(cubeFar, VehicleParameters=vehicleParameters, FigNum=-1);'
	'nearFace = 160 - 0.127;'
	'% EDIT HERE: the speeds and the surfaces'
	'speedsLastChance = 2:2:36;   % m/s'
	'surfaces = ["dry" "wet"];'
	'% The point of no return at each speed, on each surface'
	'gapBraking = nan(numel(surfaces), numel(speedsLastChance));'
	'gapSteering = nan(numel(surfaces), numel(speedsLastChance));'
	'gapEither = nan(numel(surfaces), numel(speedsLastChance));'
	'for ith_surface = 1:numel(surfaces)'
	'    muHere = fcn_VD_roadFrictionCoefficient(surfaces(ith_surface));'
	'    for ith_speed = 1:numel(speedsLastChance)'
	'        capabilityHere = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speedsLastChance(ith_speed), FrictionCoefficient=muHere, FigNum=-1);'
	'        envelopeHere = fcn_VD_maneuverEnvelopesSimulate(capabilityHere, timesLong, ...'
	'            fcn_VD_maneuverEnvelopesPrimitives(capabilityHere, timesLong, NumberOfPrimitives=41, FigNum=-1), FigNum=-1);'
	'        noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelopeHere, pathPosesFar, cubeFar, ...'
	'            FrictionCoefficient=muHere, VehicleParameters=vehicleParameters, FigNum=-1);'
	'        % Gap from the front bumper to the cube at the point of no return'
	'        gapBraking(ith_surface, ith_speed) = nearFace - noReturn.StationBraking - growthPrius.CGToFrontBumper;'
	'        gapSteering(ith_surface, ith_speed) = nearFace - noReturn.StationSteering - growthPrius.CGToFrontBumper;'
	'        gapEither(ith_surface, ith_speed) = nearFace - noReturn.StationEither - growthPrius.CGToFrontBumper;'
	'    end'
	'end'
	'% The plot: dashed braking only, dotted steering only, thick either'
	'figLastChance = figure(8); clf(figLastChance);'
	'axesLastChance = axes(figLastChance);'
	'hold(axesLastChance, ''on''); grid(axesLastChance, ''on'');'
	'surfaceColors = {[0 0.45 0.74], [0.85 0.33 0.10]};'
	'for ith_surface = 1:numel(surfaces)'
	'    plot(axesLastChance, speedsLastChance/0.44704, gapBraking(ith_surface,:), ''--'', ''Color'', surfaceColors{ith_surface}, ''LineWidth'', 1, ''DisplayName'', surfaces(ith_surface) + ": braking only");'
	'    plot(axesLastChance, speedsLastChance/0.44704, gapSteering(ith_surface,:), '':'', ''Color'', surfaceColors{ith_surface}, ''LineWidth'', 1.5, ''DisplayName'', surfaces(ith_surface) + ": steering only");'
	'    plot(axesLastChance, speedsLastChance/0.44704, gapEither(ith_surface,:), ''-'', ''Color'', surfaceColors{ith_surface}, ''LineWidth'', 2.5, ''DisplayName'', surfaces(ith_surface) + ": last chance (either)");'
	'end'
	'xlabel(axesLastChance, ''Speed (mph)''); ylabel(axesLastChance, ''Gap from front bumper to the cube (m)'');'
	'title(axesLastChance, ''Last chance to avoid a 10 in cube in the lane, 2013 Prius'');'
	'legend(axesLastChance, ''Location'', ''northwest'');'
	'% Where steering starts to beat braking'
	'for ith_surface = 1:numel(surfaces)'
	'    crossoverIndex = find(gapSteering(ith_surface,:) < gapBraking(ith_surface,:), 1, ''first'');'
	'    fprintf(1, ''%s: steering beats braking from about %.0f m/s (%.0f mph) up\n'', surfaces(ith_surface), speedsLastChance(crossoverIndex), speedsLastChance(crossoverIndex)/0.44704);'
	'end'
	};
examples(end).IsBuilt = true;
% ---- end of EDIT HERE ----

% Anything not set is not interactive
for ith_example = 1:numel(examples)
	if isempty(examples(ith_example).IsInteractive)
		examples(ith_example).IsInteractive = false;
	end
end
end % Ends fcn_INTERNAL_examples

%% fcn_INTERNAL_echoText
function echoText = fcn_INTERNAL_echoText(thisExample)
% The text printed before an example runs: title, what it shows, commands
rule = repmat('=', 1, 78);
lines = {'', rule, sprintf('%% %s', thisExample.Title)};
lines = [lines, strcat({'% '}, fcn_INTERNAL_wrap(thisExample.Description, 74))];
if thisExample.IsBuilt
	lines = [lines, {'% ----- The commands it runs (copy and paste them to run it again) -----'}, ...
		reshape(thisExample.Commands, 1, []), {rule, ''}];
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
