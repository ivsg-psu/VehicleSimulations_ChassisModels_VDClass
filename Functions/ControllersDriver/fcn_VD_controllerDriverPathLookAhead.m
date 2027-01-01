function [steeringAngle, lateralOffset, lookAheadPoint, headingError] = fcn_VD_controllerDriverPathLookAhead(vehicleState, referencePath, controllerParameters, options)
%% fcn_VD_controllerDriverPathLookAhead
% A driver steering controller: it looks a fixed distance ahead of the
% vehicle's CG along its heading, measures how far that look-ahead point is
% to the side of the reference path, and steers back toward the path in
% proportion to that offset.
%
%     lookAheadPoint = [X Y] + LookAheadDistance*[cos(Phi) sin(Phi)]
%     lateralOffset  = signed distance of lookAheadPoint from the path
%                      (positive when the point is LEFT of the path,
%                      README C2)
%     steeringAngle  = -SteeringGain * lateralOffset, limited to
%                      +/- MaxSteeringAngle
%
% The minus sign: a point left of the path needs steering to the right
% (negative, ISO), so a POSITIVE SteeringGain always steers toward the path.
%
% This is the worked example of the CONTROLLER INTERFACE that every
% steering controller in VDClass follows, so any controller can drive any
% vehicle model (st2dof now; st5dof and dt7dof later):
%
%     steeringAngle = fcn_VD_steering<Name>Controller(vehicleState, referencePath, controllerParameters)
%
% The controller is a PURE function: the same inputs always give the same
% output, with no memory between calls. (The old dt7dof controller,
% fcn_VD_dt7dofLookAheadLatController, kept a hidden "persistent" filter (until 2026-12-23, W146), so its
% output depended on how often it was called.) A controller that needs
% memory must say so by adding a state to the vehicle simulation.
%
% FORMAT:
%
%      [steeringAngle, lateralOffset, lookAheadPoint, headingError] = ...
%          fcn_VD_controllerDriverPathLookAhead(vehicleState, referencePath, ...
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
%      lateralOffset: the offset of the look-ahead point from the path,
%      in m, positive when the point is left of the path (README C2).
%
%      lookAheadPoint: the 1x2 [X Y] look-ahead point, in m.
%
%      headingError: the path's heading minus the vehicle's heading, in
%      rad, wrapped to [-pi, pi) (README C2). The path heading is taken
%      where the CG projects onto the path. Not used by this controller's
%      law; given so other controllers and plots can use it.
%
% DEPENDENCIES:
%
%      fcn_VD_pathLateralOffset
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_controllerDriverPathLookAhead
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
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringLookAheadController
%   % * Path errors follow README C2 (Sean, 2026-12-02 10:15): the offset
%   %   is the vehicle's look-ahead point relative to the path, positive
%   %   when left of it, so the law is now steering = -SteeringGain*offset
%   %   (same steering as before for the same SteeringGain). (W059)
%   % * New fourth output headingError (vehicle minus path heading, at
%   %   the CG's projection onto the path). (W059)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_steeringLookAheadController
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathLookAhead
%   % * Renamed from fcn_VD_steeringLookAheadController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathLookAhead
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathLookAhead
%   % * headingError is the path's heading minus the vehicle's (README C2,
%   %   D184, W130); the steering does not use it and is unchanged
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverPathLookAhead
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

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
	fcn_INTERNAL_requireFields(controllerParameters, {'LookAheadDistance','SteeringGain','MaxSteeringAngle'}, 'controllerParameters');
	if controllerParameters.LookAheadDistance < 0
		error('fcn_VD_controllerDriverPathLookAhead:badLookAhead', 'LookAheadDistance must be >= 0.');
	end
	if controllerParameters.MaxSteeringAngle <= 0
		error('fcn_VD_controllerDriverPathLookAhead:badLimit', 'MaxSteeringAngle must be > 0.');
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

% Where the vehicle would be if it kept its heading for LookAheadDistance
heading = vehicleState.Phi;
lookAheadPoint = [vehicleState.X vehicleState.Y] ...
	+ controllerParameters.LookAheadDistance * [cos(heading) sin(heading)];

% How far that point is to the left of the path (README C2)
lateralOffset = fcn_VD_pathLateralOffset(lookAheadPoint, referencePath, FigNum=-1);

% Proportional steering back toward the path, then the steering limit
steeringAngle = -controllerParameters.SteeringGain * lateralOffset;
steeringAngle = min(max(steeringAngle, -controllerParameters.MaxSteeringAngle), controllerParameters.MaxSteeringAngle);

% Heading error, only when asked for (it costs a second projection): the
% path's heading where the CG projects onto it (README C2: projections
% use the CG) minus the vehicle's heading (README C2), wrapped to [-pi, pi)
if nargout >= 4
	[~, ~, pathHeadingAtCG] = fcn_VD_pathLateralOffset([vehicleState.X vehicleState.Y], referencePath, FigNum=-1);
	headingError = mod(pathHeadingAtCG - heading + pi, 2*pi) - pi;
end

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
	error('fcn_VD_controllerDriverPathLookAhead:missingField', ...
		'%s is missing field(s): %s', inputName, strjoin(fieldList(isMissing), ', '));
end
end % Ends fcn_INTERNAL_requireFields
