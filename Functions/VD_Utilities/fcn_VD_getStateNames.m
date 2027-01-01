function [stateNames, stateUnits, stateDescriptions] = fcn_VD_getStateNames(modelName, options)
%% fcn_VD_getStateNames
% The ONE list of every model's state order (VDCore W030). Each model keeps
% its states in a vector; this function says which position is which, so
% other code can use names (fcn_VD_statesToStruct) instead of numbers
% (states(4)), which are easy to get wrong. Add a new model in the EDIT
% HERE block only.
%
% FORMAT:
%
%      [stateNames, stateUnits, stateDescriptions] = ...
%          fcn_VD_getStateNames(modelName, (FigNum=...))
%
% INPUTS:
%
%      modelName: text, one of the models in the EDIT HERE block (case
%      does not matter): "st2dof", "st5dof", "dt7dof", "dt14dof",
%      "kinematicPointMass", "kinematicBicycle", "body2Global",
%      "firstOrderEngine".
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: if a number, prints the model's state table to the command
%      window (there is no figure); -1 skips input checks. Default: [].
%
% OUTPUTS:
%
%      stateNames: an n x 1 string array of the state names, in order.
%
%      stateUnits: an n x 1 string array of their units (SI).
%
%      stateDescriptions: an n x 1 string array saying what each is.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_getStateNames
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStateNames
%   % * First write (VDCore W030): one home for every model's state order,
%   %   read from each model's code (not only its header).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStateNames
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStateNames
%   % * dt7dof's wheel speeds in README C5's order omegaFL omegaRL
%   %   omegaRR omegaFR (W018, D223)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStateNames
%   % * New model dt14dof, the four-wheel car on its suspension (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_getStateNames
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (done 2026-12-19, W018) dt7dof's wheels reordered to README C5's
%   FL RL RR FR; the dt7dof row below follows.
% - The README state order [X Y Phi U V r ...] (VDCore W057) is used only
%   by dt14dof; when another model moves to it, change its row here and
%   its code together.

arguments
	modelName {mustBeTextScalar}
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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
% The arguments block above checks the inputs; the rest is checked where it is used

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

%%%% EDIT HERE: every model's state order, one row per state %%%%
% Each entry: {name, units, description}. Where each order was read:
%   st2dof:   fcn_VD_st2dofDerivatives, fcn_VD_st2dofStatesToStruct (U is an input)
%   st5dof:   fcn_VD_st5dofModel lines 258-262 (wheels [Front; Rear])
%   dt7dof:   fcn_VD_dt7dofDerivatives, fcn_VD_dt7dofRK4
%             (wheels [FL; RL; RR; FR], README C5, since W018)
%   kinematicPointMass, kinematicBicycle, body2Global: their derivative
%             functions, [X; Y; Phi]
%   firstOrderEngine: fcn_VD_FirstOrderEngineModelDerivatives, [omegaMotor]
pose = {
	'X',   'm',   'global X position of the CG'
	'Y',   'm',   'global Y position of the CG'
	'Phi', 'rad', 'yaw angle, from the X axis toward the Y axis'};
bodyVelocities = {
	'U', 'm/s',   'body-fixed longitudinal velocity'
	'V', 'm/s',   'body-fixed lateral velocity'
	'r', 'rad/s', 'yaw rate'};
models = struct();
models.st2dof = [ ...
	bodyVelocities(2:3,:)
	pose];
models.st5dof = [ ...
	bodyVelocities
	{'omegaFront', 'rad/s', 'front wheel angular velocity'
	 'omegaRear',  'rad/s', 'rear wheel angular velocity'}
	pose];
% dt7dof keeps its wheels in README C5's order FL RL RR FR (W018,
% D223; before 2026-12-19 the code's order was FL FR RL RR)
models.dt7dof = [ ...
	bodyVelocities
	{'omegaFL', 'rad/s', 'front left wheel (1) angular velocity'
	 'omegaRL', 'rad/s', 'rear left wheel (2) angular velocity'
	 'omegaRR', 'rad/s', 'rear right wheel (3) angular velocity'
	 'omegaFR', 'rad/s', 'front right wheel (4) angular velocity'}
	pose];
% dt14dof is the first model in README C4's order, the place on the map first
% (W156, D347)
models.dt14dof = [ ...
	pose
	bodyVelocities
	models.dt7dof(4:7,:)
	{'z',         'm',     'height of the body''s center of mass, from rest'
	 'zDot',      'm/s',   'its rate'
	 'roll',      'rad',   'roll angle of the body, positive right side down'
	 'rollRate',  'rad/s', 'its rate'
	 'pitch',     'rad',   'pitch angle of the body, positive nose down'
	 'pitchRate', 'rad/s', 'its rate'
	 'zFL',       'm',     'height of the front left wheel (1), from rest'
	 'zFLDot',    'm/s',   'its rate'
	 'zRL',       'm',     'height of the rear left wheel (2), from rest'
	 'zRLDot',    'm/s',   'its rate'
	 'zRR',       'm',     'height of the rear right wheel (3), from rest'
	 'zRRDot',    'm/s',   'its rate'
	 'zFR',       'm',     'height of the front right wheel (4), from rest'
	 'zFRDot',    'm/s',   'its rate'}];
models.kinematicPointMass = pose;
models.kinematicBicycle = pose;
models.body2Global = pose;
models.firstOrderEngine = {'omegaMotor', 'rad/s', 'motor (engine) angular velocity'};
%%%% END OF EDIT HERE %%%%

% Find the model, ignoring case
knownModels = fieldnames(models);
flagsMatch = strcmpi(knownModels, char(modelName));
if ~any(flagsMatch)
	error('fcn_VD_getStateNames:unknownModel', ...
		'Unknown model "%s". Known models: %s.', char(modelName), strjoin(knownModels', ', '));
end
thisModel = models.(knownModels{flagsMatch});

stateNames = string(thisModel(:,1));
stateUnits = string(thisModel(:,2));
stateDescriptions = string(thisModel(:,3));

%% Plot the results (for debugging)?
if flag_do_plots
	% No figure: print the table instead
	fprintf(1,'State order of model %s:\n', knownModels{flagsMatch});
	for ith_state = 1:length(stateNames)
		fprintf(1,'  %2.0f  %-16s %-6s %s\n', ith_state, stateNames(ith_state), stateUnits(ith_state), stateDescriptions(ith_state));
	end
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
