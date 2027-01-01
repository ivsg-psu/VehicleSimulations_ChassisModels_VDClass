function [totalTorque, controllerStates, controllerOutputs] = fcn_VD_controllerDriverSpeedPlan(vehicleState, controllerStates, parameters, deltaT, options)
%% fcn_VD_controllerDriverSpeedPlan
% A driver speed controller that follows a speed PLAN along a path (for
% example from fcn_VD_planSpeedFrictionLimited), instead of one fixed
% target speed. Each time step it
%
%   1. finds where the vehicle is along the path: the nearest path point,
%      searched forward from where it was last step (the controller's one
%      state), so a path that crosses itself is not confused;
%   2. looks ahead PreviewTime seconds of driving and takes the LOWEST
%      planned speed in that stretch as the target, so it starts braking
%      before a curve, not in it;
%   3. hands that target to the proportional speed controller
%      (fcn_VD_controllerDriverSpeedProportional), which gives the total
%      wheel torque within the vehicle's drive-power and brake limits.
%
% At the end of the path the target becomes 0, so the vehicle stops (and a
% chassis model with a StopSpeed ends the run there).
%
% A chassis model calls it once per time step through its TorqueController
% option (fcn_VD_dt7dofRK4, fcn_VD_st5dofRK4), with InitialStates = 1.
%
% FORMAT:
%
%      [totalTorque, controllerStates, controllerOutputs] = ...
%          fcn_VD_controllerDriverSpeedPlan(vehicleState, ...
%          controllerStates, parameters, deltaT, (FigNum=...))
%
%      parameters = fcn_VD_controllerDriverSpeedPlan("defaults", ...
%          vehicleParameters, speedPlan, (TimeConstant=...), ...
%          (PreviewTime=...), (SearchDistance=...))
%
% INPUTS:
%
%      vehicleState: a structure with the position X, Y (m) and the
%      forward speed U (m/s); other fields are allowed. Or the word
%      "defaults" (see below).
%
%      controllerStates: the path point where the vehicle was last step (a
%      row of parameters.Path); [] searches the whole path.
%
%      parameters: a structure with
%          Path            : N x 2 [X Y], m, the path the plan is along
%          Station         : N x 1 distance along it, m
%          Speed           : N x 1 planned speed, m/s
%          PreviewTime     : s of driving to look ahead
%          SearchDistance  : m ahead of the last place to search for the
%                            new one
%          SpeedParameters : parameters of
%                            fcn_VD_controllerDriverSpeedProportional (its
%                            TargetSpeed is set here, each step)
%
%      deltaT: the time step, in s (passed on to the speed controller).
%
%      THE "defaults" CALL: fcn_VD_controllerDriverSpeedPlan("defaults",
%      vehicleParameters, speedPlan) gives parameters from the standard
%      vehicle structure and a plan from fcn_VD_planSpeedFrictionLimited
%      (its Path, Station and Speed), with these optional inputs:
%          TimeConstant  : s, of the proportional speed controller. Default
%                          0.4 (a quick driver: the plan changes fast)
%          PreviewTime   : s, default 1.0
%          SearchDistance: m, default 80
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the plan, where the vehicle is, and
%      the stretch looked at. If -1, skips input checks and plotting (fast
%      mode, as a chassis model calls it). Default [].
%
% OUTPUTS:
%
%      totalTorque: total wheel torque for this step, N-m (positive
%      drives, negative brakes).
%
%      controllerStates: the path point found this step.
%
%      controllerOutputs: structure with TargetSpeed (m/s), PathIndex, and
%      Station (m) of the vehicle's place on the path.
%
% DEPENDENCIES:
%
%      fcn_VD_controllerDriverSpeedProportional
%
% EXAMPLES:
%
%      % speedPlan from fcn_VD_planSpeedFrictionLimited (see its EXAMPLES)
%      parameters = fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan);
%      torqueController = struct('Function', @fcn_VD_controllerDriverSpeedPlan, ...
%          'InitialStates', 1, 'Parameters', parameters);
%      steeringController = struct('Type', 'lookAheadP', 'ReferencePath', speedPlan.Path, ...
%          'Parameters', struct('LookAheadDistance', 15, 'ProportionalGain', 0.08, 'MaxSteeringAngle', 30*pi/180));
%      heading = atan2(speedPlan.Path(6,2)-speedPlan.Path(1,2), speedPlan.Path(6,1)-speedPlan.Path(1,1));
%      endTime = ceil(1.3*speedPlan.PlanTime + 15);
%      [states, times] = fcn_VD_dt7dofRK4([speedPlan.Speed(1) 0 0 speedPlan.Path(1,:) heading], 0.01, [0 endTime], ...
%          [0 0 0; endTime 0 0], vehicleParameters, StopSpeed=0.3, ...
%          SteeringController=steeringController, TorqueController=torqueController, FigNum=-1);
%
%     See the script: script_test_fcn_VD_controllerDriverSpeedPlan
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedPlan
%   % * First write (W096): from the prototype's
%   %   fcn_INTERNAL_followSpeedPlan in claudeRun_osm_drive; look-ahead and
%   %   search now in meters and seconds, not path points.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedPlan
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - A PI version (as fcn_VD_controllerDriverSpeedProportionalIntegral) if
%   the steady speed error matters.

arguments
	vehicleState
	controllerStates = []
	parameters = []
	deltaT = []
	options.TimeConstant = 0.4
	options.PreviewTime = 1.0
	options.SearchDistance = 80
	options.FigNum = []
end

%% The "defaults" call: parameters from the vehicle and the plan
if (ischar(vehicleState) || isstring(vehicleState)) && strcmpi(string(vehicleState), "defaults")
	totalTorque = fcn_INTERNAL_defaults(controllerStates, parameters, options);
	controllerStates = [];
	controllerOutputs = struct();
	return;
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
	if ~isstruct(vehicleState) || ~all(isfield(vehicleState, {'X','Y','U'}))
		error('fcn_VD_controllerDriverSpeedPlan:vehicleState', 'vehicleState must be a structure with X, Y (m) and U (m/s), or the word "defaults".');
	end
	requiredFields = {'Path','Station','Speed','PreviewTime','SearchDistance','SpeedParameters'};
	if ~isstruct(parameters) || ~all(isfield(parameters, requiredFields))
		error('fcn_VD_controllerDriverSpeedPlan:parameters', 'parameters must be a structure with fields %s (the "defaults" call makes one).', strjoin(requiredFields, ', '));
	end
	numberOfPoints = size(parameters.Path,1);
	if size(parameters.Path,2) ~= 2 || numel(parameters.Station) ~= numberOfPoints || numel(parameters.Speed) ~= numberOfPoints || numberOfPoints < 2
		error('fcn_VD_controllerDriverSpeedPlan:plan', 'Path (N x 2), Station and Speed (N values each) must match, N >= 2.');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
pathPoints = parameters.Path;
station = parameters.Station;
numberOfPoints = size(pathPoints,1);

% 1. Where the vehicle is: search forward from the last place
if isempty(controllerStates)
	searchRows = 1:numberOfPoints;
else
	lastIndex = min(max(round(controllerStates(1)), 1), numberOfPoints);
	searchEnd = find(station <= station(lastIndex) + parameters.SearchDistance, 1, 'last');
	searchRows = lastIndex:max(searchEnd, lastIndex);
end
[~, best] = min((pathPoints(searchRows,1) - vehicleState.X).^2 + (pathPoints(searchRows,2) - vehicleState.Y).^2);
pathIndex = searchRows(best);

% 2. The target: the lowest planned speed over the stretch ahead; 0 at
% the end of the path
if pathIndex >= numberOfPoints - 1
	targetSpeed = 0;
	previewRows = pathIndex;
else
	previewDistance = max(vehicleState.U*parameters.PreviewTime, station(pathIndex+1) - station(pathIndex));
	previewEnd = find(station <= station(pathIndex) + previewDistance, 1, 'last');
	previewRows = pathIndex:max(previewEnd, pathIndex+1);
	targetSpeed = min(parameters.Speed(previewRows));
end

% 3. The proportional speed controller
speedParameters = parameters.SpeedParameters;
speedParameters.TargetSpeed = targetSpeed;
totalTorque = fcn_VD_controllerDriverSpeedProportional(vehicleState, [], speedParameters, deltaT, FigNum=-1);
controllerStates = pathIndex;
controllerOutputs = struct('TargetSpeed', targetSpeed, 'PathIndex', pathIndex, 'Station', station(pathIndex));

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, station, parameters.Speed, 'b-', 'LineWidth', 1.5);
	plot(axesHandle, station(previewRows), parameters.Speed(previewRows), 'r-', 'LineWidth', 4);
	plot(axesHandle, station(pathIndex), vehicleState.U, 'ko', 'MarkerFaceColor', [1 0.85 0], 'MarkerSize', 9);
	yline(axesHandle, targetSpeed, 'r--');
	xlabel(axesHandle, 'Distance along the path (m)');
	ylabel(axesHandle, 'Speed (m/s)');
	title(axesHandle, sprintf('fcn\\_VD\\_controllerDriverSpeedPlan: at %.0f m, U = %.1f m/s, target %.1f m/s, torque %.0f N-m', ...
		station(pathIndex), vehicleState.U, targetSpeed, totalTorque));
	legend(axesHandle, {'speed plan', 'stretch looked at (PreviewTime)', 'the vehicle', 'target: lowest speed in the stretch'}, 'Location', 'best');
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

%% fcn_INTERNAL_defaults
function parameters = fcn_INTERNAL_defaults(vehicleParameters, speedPlan, options)
% Parameters from the standard vehicle structure and a speed plan
if ~isstruct(speedPlan) || ~all(isfield(speedPlan, {'Path','Station','Speed'}))
	error('fcn_VD_controllerDriverSpeedPlan:defaults', ...
		'The "defaults" call needs the vehicle parameters and a speed plan from fcn_VD_planSpeedFrictionLimited (Path, Station, Speed).');
end
parameters = struct();
parameters.Path = speedPlan.Path;
parameters.Station = speedPlan.Station(:);
parameters.Speed = speedPlan.Speed(:);
parameters.PreviewTime = options.PreviewTime;
parameters.SearchDistance = options.SearchDistance;
parameters.SpeedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters, TimeConstant=options.TimeConstant, FigNum=-1);
end % Ends fcn_INTERNAL_defaults
