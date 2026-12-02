function [steeringAngle, lateralOffset, lookAheadPoint] = fcn_VD_steeringLookAheadController(vehicleState, referencePath, controllerParameters, options)
%% fcn_VD_steeringLookAheadController
% A driver steering controller: it looks a fixed distance ahead of the
% vehicle along its heading, measures how far the reference path is to the
% side of that look-ahead point, and steers in proportion to that offset.
%
%     lookAheadPoint = [X Y] + LookAheadDistance*[cos(Phi) sin(Phi)]
%     lateralOffset  = signed distance from lookAheadPoint to the path
%                      (positive when the path is to the LEFT)
%     steeringAngle  = SteeringGain * lateralOffset, limited to
%                      +/- MaxSteeringAngle
%
% This is the worked example of the CONTROLLER INTERFACE that every
% steering controller in VDClass follows, so any controller can drive any
% vehicle model (st2dof now; st5dof and dt7dof later):
%
%     steeringAngle = fcn_VD_steering<Name>Controller(vehicleState, referencePath, controllerParameters)
%
% The controller is a PURE function: the same inputs always give the same
% output, with no memory between calls. (The old dt7dof controller,
% fcn_VD_lookAheadLatController, kept a hidden "persistent" lag, so its
% output depended on how often it was called.) A controller that needs
% memory must say so by adding a state to the vehicle simulation.
%
% FORMAT:
%
%      [steeringAngle, lateralOffset, lookAheadPoint] = ...
%          fcn_VD_steeringLookAheadController(vehicleState, referencePath, ...
%          controllerParameters, (FigNum=...))
%
% INPUTS:
%
%      vehicleState: a structure with NAMED fields, so a controller never
%      depends on the order of a state vector. This controller uses:
%          X   : global X position of the CG, in m
%          Y   : global Y position of the CG, in m
%          Phi : yaw angle, in rad, from the X axis toward the Y axis
%      (Other fields, such as V, r and U, may be present and are ignored.
%      See fcn_VD_st2dofStatesToStruct.)
%
%      referencePath: an Nx2 matrix of [X Y] points, in m, in the order to
%      be driven (N >= 2).
%
%      controllerParameters: a structure with fields
%          LookAheadDistance : distance ahead of the CG, in m (>= 0)
%          SteeringGain      : steering per meter of offset, in rad/m
%          MaxSteeringAngle  : steering limit, in rad (> 0)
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
%      the left (ISO).
%
%      lateralOffset: the offset of the path from the look-ahead point,
%      in m, positive when the path is to the left.
%
%      lookAheadPoint: the 1x2 [X Y] look-ahead point, in m.
%
% DEPENDENCIES:
%
%      fcn_VD_pathLateralOffset
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_steeringLookAheadController
%     for a full test suite.
%
% This function was written on 2026_12_02 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringLookAheadController
%   % * First write (W019): the look-ahead law of the old dt7dof
%   %   fcn_VD_lookAheadLatController (Satya Prasad, 2021), pulled out as
%   %   a pure function with named inputs, a single front steering angle,
%   %   and the steering limit as a parameter (it was fixed at 30 deg).
%   % * The old controller's hidden lag, delta = 0.5*(delta + Kp*offset)
%   %   on every call, is NOT included (see the header).

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	vehicleState (1,1) struct
	referencePath (:,2) double
	controllerParameters (1,1) struct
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

if flag_check_inputs
	fcn_INTERNAL_requireFields(vehicleState, {'X','Y','Phi'}, 'vehicleState');
	fcn_INTERNAL_requireFields(controllerParameters, {'LookAheadDistance','SteeringGain','MaxSteeringAngle'}, 'controllerParameters');
	if controllerParameters.LookAheadDistance < 0
		error('fcn_VD_steeringLookAheadController:badLookAhead', 'LookAheadDistance must be >= 0.');
	end
	if controllerParameters.MaxSteeringAngle <= 0
		error('fcn_VD_steeringLookAheadController:badLimit', 'MaxSteeringAngle must be > 0.');
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

%% Main code starts here

% Where the vehicle would be if it kept its heading for LookAheadDistance
heading = vehicleState.Phi;
lookAheadPoint = [vehicleState.X vehicleState.Y] ...
	+ controllerParameters.LookAheadDistance * [cos(heading) sin(heading)];

% How far the path is to the left of that point
lateralOffset = fcn_VD_pathLateralOffset(lookAheadPoint, referencePath, FigNum=-1);

% Proportional steering, then the steering limit
steeringAngle = controllerParameters.SteeringGain * lateralOffset;
steeringAngle = min(max(steeringAngle, -controllerParameters.MaxSteeringAngle), controllerParameters.MaxSteeringAngle);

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
		'DisplayName', sprintf('Offset %.3f m, steer %.2f deg', lateralOffset, steeringAngle*180/pi));
	xlabel(axesHandle, 'X [m]');
	ylabel(axesHandle, 'Y [m]');
	legend(axesHandle, 'Location', 'best');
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
isMissing = ~isfield(inputStruct, fieldList);
if any(isMissing)
	error('fcn_VD_steeringLookAheadController:missingField', ...
		'%s is missing field(s): %s', inputName, strjoin(fieldList(isMissing), ', '));
end
end % Ends fcn_INTERNAL_requireFields
