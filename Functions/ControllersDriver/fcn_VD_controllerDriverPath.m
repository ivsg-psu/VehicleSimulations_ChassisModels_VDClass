function [steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath(controllerType, vehicleState, controllerStates, referencePath, controllerParameters, deltaT, options)
%% fcn_VD_controllerDriverPath
% The ONE driver steering controller of VDClass. The kind of controller is
% chosen by NAME (controllerType), so a closed-loop simulation can switch
% controllers by changing one word, and the controllers, which differ by
% only a few lines, live side by side in one place (Sean, 2026-12-03,
% D015).
%
% This is a DIGITAL (sampled) controller: the closed loop calls it once per
% time step deltaT and holds its steering until the next call. Controllers
% that need memory (the integral and derivative parts of a PID) keep it in
% CONTROLLER STATES: this function takes this step's states and returns
% the NEXT step's states, which the closed loop passes back in next time
% (D016).
%
% The controllers (all measure the error at a LOOK-AHEAD point, a fixed
% distance ahead of the CG along the vehicle's heading; e here is the
% point's lateral offset from the path, positive when LEFT of the path:
% README C2's "lateral offset", the negative of C2's error r - y):
%
%   'lookAheadP'   : steering = -Kp*e
%                    No states.
%
%   'lookAheadPID' : steering = -(Kp*e + Ki*(sum of e*deltaT) + Kd*v)
%                    States: [integralOfError, previousLookAheadX,
%                             previousLookAheadY]
%                    INTEGRAL: a running sum, integral = integral + e*deltaT.
%                    DERIVATIVE: v is how fast the look-ahead point moves
%                    sideways (to the left) across the path, by a simple
%                    backward difference between this sample and the last:
%                        v = (sideways part of [this point - last point])/deltaT
%                    This is the derivative of the vehicle's lateral
%                    POSITION only, not of the error (reference minus
%                    position). If the reference path jumped sideways, the
%                    error would jump and its derivative would be huge; the
%                    vehicle's position cannot jump, so v stays finite
%                    ("derivative on measurement", Sean, 2026-12-03, D016).
%                    A backward difference magnifies measurement noise: with
%                    real (noisy) data the derivative term becomes a problem.
%                    On the first call (previous point NaN), v = 0.
%                    Set Ki or Kd to 0 for a PD or PI controller.
%                    Anti-windup: while the steering is at its limit and
%                    the error would push it further, the integral stops
%                    growing (so it does not "wind up" and overshoot).
%
%   'stateFeedback': steering = -Kp*e + Kh*headingError
%                    A gain times each state: e, and the heading error
%                    (the path's heading near the look-ahead point minus the
%                    vehicle heading, README C2, so positive when the car is
%                    turned right of the path). This is STATE FEEDBACK, not PD: PD
%                    uses the derivative of e (Sean, 2026-12-03, D014).
%                    No states.
%
%   'lookAheadPD'  : steering = -(Kp*e + Kd*v), the same PD law as
%                    lookAheadPID with Ki = 0, but v (how fast the
%                    look-ahead point moves sideways across the path) is
%                    worked out from the vehicle's states instead of a
%                    backward difference. The look-ahead point is the CG
%                    plus L along the heading, so its velocity is the CG's
%                    velocity (U forward, V sideways) plus L*r sideways
%                    (the arm swinging as the vehicle yaws). So v is a sum
%                    of gains times V, r and the heading: PD on the
%                    look-ahead offset is almost the same as full state
%                    feedback (Sean, 2026-12-03 05:36). No states; needs
%                    the vehicle's U, V and r (fcn_VD_st2dofStatesToStruct
%                    gives them).
%
%   'lookAheadPCurvature' : steering = -Kp*e, as lookAheadP, but the
%                    look-ahead SHORTENS where the road ahead curves, so
%                    the driver does not cut tight bends (Sean, 2026-12-17,
%                    D168, W118). The curvature ahead, k, is how much the
%                    path's heading turns between the car and a point
%                    LookAheadDistance ahead, divided by that distance;
%                    then the look-ahead used is
%                        L = max(MinLookAheadDistance,
%                                LookAheadDistance/(1 + LookAheadDistance*k))
%                    On a straight road it is lookAheadP exactly; on a 20 m
%                    bend with a 15 m look-ahead, L is about 8.6 m. No
%                    states.
%
% Every controller's steering is limited to +/- MaxSteeringAngle.
%
% FORMAT:
%
%      [steeringAngle, nextControllerStates, controllerOutputs] = ...
%          fcn_VD_controllerDriverPath(controllerType, vehicleState, ...
%          controllerStates, referencePath, controllerParameters, deltaT, ...
%          (FigNum=...))
%
%      controllerInfo = fcn_VD_controllerDriverPath(controllerType)
%          (with only the type: what the controller needs; see OUTPUTS)
%
% INPUTS:
%
%      controllerType: the controller's name (text), one of the names
%      above. fcn_VD_controllerDriverPath('list') gives all of them.
%
%      vehicleState: a structure with NAMED fields X, Y (CG position, m)
%      and Phi (yaw angle, rad). Other fields are ignored. See
%      fcn_VD_st2dofStatesToStruct.
%
%      controllerStates: a 1xN row of the controller's states at this
%      sample (N = controllerInfo.NumStates; [] when N is 0). Start with
%      controllerInfo.InitialStates.
%
%      referencePath: an Nx2 matrix of [X Y] path points, in m, in the
%      order to be driven (as from fcn_VD_fillStandardReferencePath).
%
%      controllerParameters: a structure with the fields the controller
%      needs (controllerInfo.ParameterNames):
%          LookAheadDistance : m ahead of the CG (>= 0); for
%                              lookAheadPCurvature, the longest look-ahead
%          MinLookAheadDistance : m, the shortest look-ahead
%                              (lookAheadPCurvature only; 0 to
%                              LookAheadDistance)
%          ProportionalGain  : Kp, rad of steering per m of error
%          IntegralGain      : Ki, rad per (m*s)          (PID only)
%          DerivativeGain    : Kd, rad per (m/s)          (PID only)
%          HeadingGain       : Kh, rad per rad   (stateFeedback only)
%          MaxSteeringAngle  : steering limit, rad (> 0)
%
%      deltaT: the controller's sample time, in s (the closed loop's time
%      step). Not used by controllers without states.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      FigNum: a figure number to plot the vehicle, the look-ahead point
%      and the path. -1 skips input checks (fast mode; use this inside
%      simulations). Default: [] (no plot).
%
% OUTPUTS:
%
%      steeringAngle: front road-wheel steering angle, in rad, positive to
%      the left (ISO), to hold until the next sample.
%
%      nextControllerStates: a 1xN row, the controller's states for the
%      next sample ([] when N is 0).
%
%      controllerOutputs: a structure, for plots and grading:
%          LateralOffset  : e, the look-ahead point's offset, m (+ = left)
%          LateralRate    : v, m/s (PID only; NaN for other controllers)
%          LookAheadPoint : the 1x2 [X Y] look-ahead point, m
%          Saturated      : true when the steering is at its limit
%
%      controllerInfo (when called with only controllerType): a structure
%          Type            : the controller's name
%          NumStates       : how many controller states it has
%          StateNames      : 1xN cell array of the states' names
%          InitialStates   : 1xN row of starting values
%          ParameterNames  : cell array of the controllerParameters fields
%      With controllerType 'list', controllerInfo is instead a cell array
%      of every controller name.
%
% DEPENDENCIES:
%
%      fcn_VD_pathLateralOffset
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_controllerDriverPath
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringController
%   % * First write (W019, D015, D016): one controller function, chosen
%   %   by name; 'lookAheadP' (the law of fcn_VD_steeringLookAheadController)
%   %   and 'lookAheadPID' (sampled: integral by running sum, derivative
%   %   on measurement by backward difference, conditional-integration
%   %   anti-windup); 'stateFeedback' (offset and heading error, D014);
%   %   'lookAheadPD' (offset rate from the vehicle's states, Sean 05:36).
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPath
%   % * Renamed from fcn_VD_steeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPath
%   % * New controller 'lookAheadPCurvature' (W118, D168): lookAheadP
%   %   with a look-ahead that shortens where the road ahead curves (new
%   %   parameter MinLookAheadDistance). The other controllers unchanged.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPath
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPath
%   % * stateFeedback: the heading error is the path's heading minus the
%   %   vehicle's (README C2, D184, Q214 B, W130); its term in the steering
%   %   law changes sign with it, so the steering is unchanged

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	controllerType {mustBeTextScalar}
	vehicleState = []
	controllerStates = []
	referencePath = []
	controllerParameters = []
	deltaT = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
else
	flag_check_inputs = 0;
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the controllers (the one list). Each row: name, state names,
% initial states, parameter names. Add a controller here AND as a case in
% the main code.
controllerList = { ...
	'lookAheadP',   {},                                                          zeros(1,0),  {'LookAheadDistance','ProportionalGain','MaxSteeringAngle'}; ...
	'lookAheadPID', {'integralOfError','previousLookAheadX','previousLookAheadY'}, [0 NaN NaN], {'LookAheadDistance','ProportionalGain','IntegralGain','DerivativeGain','MaxSteeringAngle'}; ...
	'stateFeedback', {},                                                         zeros(1,0),  {'LookAheadDistance','ProportionalGain','HeadingGain','MaxSteeringAngle'}; ...
	'lookAheadPD',  {},                                                          zeros(1,0),  {'LookAheadDistance','ProportionalGain','DerivativeGain','MaxSteeringAngle'}; ...
	'lookAheadPCurvature', {},                                                   zeros(1,0),  {'LookAheadDistance','MinLookAheadDistance','ProportionalGain','MaxSteeringAngle'}};
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

controllerType = char(controllerType);

% Only the type given: say what the controller needs, and stop
if strcmp(controllerType, 'list')
	steeringAngle = controllerList(:,1)';
	nextControllerStates = [];
	controllerOutputs = [];
	return;
end
rowIndex = find(strcmp(controllerType, controllerList(:,1)));
if isempty(rowIndex)
	error('fcn_VD_controllerDriverPath:unknownType', ...
		'Unknown controllerType ''%s''. Expected one of: %s', controllerType, strjoin(controllerList(:,1)', ', '));
end
if isempty(vehicleState)
	stateNames = controllerList{rowIndex,2};
	steeringAngle = struct( ...
		'Type', controllerType, ...
		'NumStates', numel(stateNames), ...
		'StateNames', {stateNames}, ...
		'InitialStates', controllerList{rowIndex,3}, ...
		'ParameterNames', {controllerList{rowIndex,4}});
	nextControllerStates = [];
	controllerOutputs = [];
	return;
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
	fcn_INTERNAL_requireFields(vehicleState, {'X','Y','Phi'}, 'vehicleState');
	if strcmp(controllerType, 'lookAheadPD')
		fcn_INTERNAL_requireFields(vehicleState, {'U','V','r'}, 'vehicleState');
	end
	fcn_INTERNAL_requireFields(controllerParameters, controllerList{rowIndex,4}, 'controllerParameters');
	if numel(controllerStates) ~= numel(controllerList{rowIndex,2})
		error('fcn_VD_controllerDriverPath:badStates', '%s needs %d controller state(s); %d given.', ...
			controllerType, numel(controllerList{rowIndex,2}), numel(controllerStates));
	end
	if size(referencePath,2) ~= 2 || size(referencePath,1) < 2
		error('fcn_VD_controllerDriverPath:badPath', 'referencePath must be Nx2 with N >= 2.');
	end
	if controllerParameters.LookAheadDistance < 0
		error('fcn_VD_controllerDriverPath:badLookAhead', 'LookAheadDistance must be >= 0.');
	end
	if strcmp(controllerType, 'lookAheadPCurvature') && ~(controllerParameters.MinLookAheadDistance >= 0 ...
			&& controllerParameters.MinLookAheadDistance <= controllerParameters.LookAheadDistance)
		error('fcn_VD_controllerDriverPath:badMinLookAhead', 'MinLookAheadDistance must be from 0 to LookAheadDistance.');
	end
	if controllerParameters.MaxSteeringAngle <= 0
		error('fcn_VD_controllerDriverPath:badLimit', 'MaxSteeringAngle must be > 0.');
	end
	if ~isempty(controllerList{rowIndex,2}) && ~(isscalar(deltaT) && deltaT > 0)
		error('fcn_VD_controllerDriverPath:badDeltaT', '%s needs deltaT, the sample time in s (> 0).', controllerType);
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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

% The error every controller uses: where the vehicle would be if it kept
% its heading for LookAheadDistance, and how far LEFT of the path that is
heading = vehicleState.Phi;
lookAheadDistance = controllerParameters.LookAheadDistance;
if strcmp(controllerType, 'lookAheadPCurvature')
	% How much the path turns over the longest look-ahead: its heading
	% near the car and near the far point, the difference wrapped to +/- pi
	[~, ~, headingNear] = fcn_VD_pathLateralOffset([vehicleState.X vehicleState.Y], referencePath, FigNum=-1);
	farPoint = [vehicleState.X vehicleState.Y] + lookAheadDistance * [cos(heading) sin(heading)];
	[~, ~, headingFar] = fcn_VD_pathLateralOffset(farPoint, referencePath, FigNum=-1);
	curvatureAhead = abs(atan2(sin(headingFar - headingNear), cos(headingFar - headingNear)))/max(lookAheadDistance, eps);
	lookAheadDistance = max(controllerParameters.MinLookAheadDistance, lookAheadDistance/(1 + lookAheadDistance*curvatureAhead));
end
lookAheadPoint = [vehicleState.X vehicleState.Y] + lookAheadDistance * [cos(heading) sin(heading)];
[lateralOffset, ~, pathHeading] = fcn_VD_pathLateralOffset(lookAheadPoint, referencePath, FigNum=-1);
maxSteering = controllerParameters.MaxSteeringAngle;
lateralRate = NaN;

switch controllerType
	case {'lookAheadP', 'lookAheadPCurvature'}
		% (lookAheadPCurvature differs only in its look-ahead, set above)
		unlimitedSteering = -controllerParameters.ProportionalGain * lateralOffset;
		nextControllerStates = zeros(1,0);

	case 'lookAheadPID'
		integralOfError    = controllerStates(1);
		previousLookAhead  = controllerStates(2:3);

		% Derivative: how fast the look-ahead point moves to the LEFT across
		% the path, by backward difference. Only the vehicle's motion counts
		% (the "left" direction is the path's here; the path's own sideways
		% position is not differenced), so a jump in the path gives no spike.
		if any(isnan(previousLookAhead))
			lateralRate = 0;   % first sample: nothing to difference yet
		else
			leftDirection = [-sin(pathHeading) cos(pathHeading)];
			lateralRate = sum((lookAheadPoint - previousLookAhead) .* leftDirection)/deltaT;
		end

		unlimitedSteering = -( controllerParameters.ProportionalGain * lateralOffset ...
			+ controllerParameters.IntegralGain * integralOfError ...
			+ controllerParameters.DerivativeGain * lateralRate );

		% Integral: a running sum. Anti-windup (conditional integration): at
		% the limit, stop adding only if the error would drive the steering
		% further into the limit. Steering = -Ki*integral, so a positive
		% error pushes the steering negative.
		integralStep = lateralOffset * deltaT;
		pushesFurther = (unlimitedSteering >  maxSteering && -controllerParameters.IntegralGain*lateralOffset > 0) ...
			|| (unlimitedSteering < -maxSteering && -controllerParameters.IntegralGain*lateralOffset < 0);
		if pushesFurther
			integralStep = 0;
		end
		nextControllerStates = [integralOfError + integralStep, lookAheadPoint];

	case 'stateFeedback'
		% A gain times each measured state: the offset (positive when the
		% look-ahead point is LEFT of the path) and the heading error (the
		% path's heading near the look-ahead point minus the vehicle's
		% heading, wrapped to +/- pi; README C2). A car left of the path,
		% or turned left of it (heading error negative), steers right.
		headingError = atan2(sin(pathHeading - heading), cos(pathHeading - heading));
		unlimitedSteering = -controllerParameters.ProportionalGain * lateralOffset ...
			+ controllerParameters.HeadingGain * headingError;
		nextControllerStates = zeros(1,0);

	case 'lookAheadPD'
		% The look-ahead point's velocity, from the vehicle's states: the
		% CG's velocity (U forward, V to the left, turned by the heading)
		% plus the swing of the look-ahead arm as the vehicle yaws (r*L)
		lookAheadVelocity = [vehicleState.U*cos(heading) - vehicleState.V*sin(heading), ...
			vehicleState.U*sin(heading) + vehicleState.V*cos(heading)] ...
			+ controllerParameters.LookAheadDistance * vehicleState.r * [-sin(heading) cos(heading)];
		leftDirection = [-sin(pathHeading) cos(pathHeading)];
		lateralRate = sum(lookAheadVelocity .* leftDirection);
		unlimitedSteering = -( controllerParameters.ProportionalGain * lateralOffset ...
			+ controllerParameters.DerivativeGain * lateralRate );
		nextControllerStates = zeros(1,0);

	otherwise
		error('fcn_VD_controllerDriverPath:unknownType', 'Unknown controllerType ''%s''.', controllerType);
end

% Every controller's steering is limited
steeringAngle = min(max(unlimitedSteering, -maxSteering), maxSteering);

controllerOutputs = struct( ...
	'LateralOffset', lateralOffset, ...
	'LateralRate', lateralRate, ...
	'LookAheadPoint', lookAheadPoint, ...
	'Saturated', abs(unlimitedSteering) > maxSteering);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	axis(axesHandle, 'equal');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), 'k.-', 'DisplayName', 'Reference path');
	plot(axesHandle, vehicleState.X, vehicleState.Y, 'bo', 'DisplayName', 'Vehicle CG');
	plot(axesHandle, [vehicleState.X lookAheadPoint(1)], [vehicleState.Y lookAheadPoint(2)], 'b-', 'DisplayName', 'Look-ahead');
	plot(axesHandle, lookAheadPoint(1), lookAheadPoint(2), 'b*', ...
		'DisplayName', sprintf('%s: offset %.3f m, steer %.2f deg', controllerType, lateralOffset, steeringAngle*180/pi));
	xlabel(axesHandle, 'X [m]');
	ylabel(axesHandle, 'Y [m]');
	legend(axesHandle, 'Location', 'best', 'Interpreter', 'none');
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

function fcn_INTERNAL_requireFields(inputStruct, fieldList, inputName)
% Stops with a clear message if a required field is missing.
if ~isstruct(inputStruct)
	error('fcn_VD_controllerDriverPath:notStruct', '%s must be a structure.', inputName);
end
isMissing = ~isfield(inputStruct, fieldList);
if any(isMissing)
	error('fcn_VD_controllerDriverPath:missingField', ...
		'%s is missing field(s): %s', inputName, strjoin(fieldList(isMissing), ', '));
end
end % Ends fcn_INTERNAL_requireFields
