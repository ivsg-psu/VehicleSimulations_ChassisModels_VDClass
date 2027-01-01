function torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(pilotTimes, pilotSpeeds, vehicleParameters, options)
%% fcn_VD_controllerDriverSpeedPlannedTorque
% Speed keeping by a PLANNED (open-loop) drive torque. A pilot run is made
% first with no drive torque (coasting); it shows how much the vehicle
% slows at each moment of the maneuver (rolling resistance, air drag, and
% above all the tires' cornering drag in a turn or lane change). The torque
% that would have cancelled that slowing is
%
%      totalWheelTorque(t) = -m * Re * dU/dt   (of the pilot run)
%
% with m the mass and Re the rolling radius. Driving the same maneuver
% again with this torque schedule keeps the speed nearly constant: within
% 0.2 m/s on the 45 m lane change at 25 m/s of Workflow 3a and 3b. It is
% not exact, because the torque itself changes the tire slip a little, so
% the second run slows slightly differently from the pilot run.
%
% This is a driver controller (D082, D083): it gives the total wheel
% torque that goes into a chassis model (the torque column of the
% 3-column inputsVsTime of fcn_VD_dt7dofRK4 or fcn_VD_st5dofRK4). Unlike a
% feedback controller, it is computed BEFORE the run, from the pilot run,
% and does not look at the vehicle while it drives. For feedback, see
% fcn_VD_controllerDriverSpeedProportional.
%
% FORMAT:
%
%      torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque( ...
%          pilotTimes, pilotSpeeds, vehicleParameters, ...
%          (OutputTimes=...), (SmoothingTime=...), (FigNum=...))
%
% INPUTS:
%
%      pilotTimes: N x 1 times of the pilot (coasting) run, in seconds,
%      strictly increasing (N >= 3).
%
%      pilotSpeeds: N x 1 forward speed U of the pilot run, in m/s (the
%      first column of the states of fcn_VD_dt7dofRK4 or fcn_VD_st5dofRK4).
%
%      vehicleParameters: the structure the pilot run used: the brush-model
%      structure the model returns as results.Vehicle (fields m and Re), or
%      the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat), which is turned into
%      one by fcn_VD_brushModelParameters.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      OutputTimes: M x 1 times at which to give the torque, in seconds,
%      evenly spaced. Default: pilotTimes. Pilot speeds are interpolated to
%      them (and carried on in a straight line past the pilot run's end, if
%      it ended early).
%
%      SmoothingTime: the pilot speed is smoothed by a moving average this
%      long before it is differentiated, in seconds, so step-to-step wiggles
%      do not become torque spikes. Default 0.25.
%
%      FigNum: a figure number to plot the pilot speed and the torque. If
%      -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      torqueSchedule: M x 2 [time totalWheelTorque], in s and N-m
%      (positive drives). Put its two columns in the time and torque
%      columns of a 3-column inputsVsTime: [time steering totalTorque].
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters (only when given the standard structure)
%
% EXAMPLES:
%
%      % Pilot run (coasting, the steering controller drives the lane
%      % change), then the run with the planned torque
%      times = (0:0.01:8)';
%      [states, t, ~, results] = fcn_VD_dt7dofRK4([25 0 0 0 0 0], 0.01, [0 8], ...
%          [times zeros(size(times)) zeros(size(times))], vehicleParameters, ...
%          SteeringController=laneController, FigNum=-1);
%      pilot = fcn_VD_statesToStruct(states, 'dt7dof');   % the states by name
%      plan = fcn_VD_controllerDriverSpeedPlannedTorque(t, pilot.U, results.Vehicle, OutputTimes=times);
%      states2 = fcn_VD_dt7dofRK4([25 0 0 0 0 0], 0.01, [0 8], ...
%          [plan(:,1) zeros(size(times)) plan(:,2)], vehicleParameters, ...
%          SteeringController=laneController, FigNum=-1);
%
%     See the script: script_test_fcn_VD_controllerDriverSpeedPlannedTorque
%     for a full test suite.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedPlannedTorque
%   % * First write (W058, D082, D083), from fcn_INTERNAL_holdSpeed of
%   %   script_demo_VD_trackOneSetting and script_demo_VD_tuneLookAhead;
%   %   the same arithmetic, so the demos give the same numbers.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedPlannedTorque
%   % * The header example reads the speed by name (pilot.U), not by
%   %   column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_controllerDriverSpeedPlannedTorque
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	pilotTimes
	pilotSpeeds
	vehicleParameters
	options.OutputTimes = []
	options.SmoothingTime = 0.25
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
	if ~isnumeric(pilotTimes) || ~isvector(pilotTimes) || numel(pilotTimes) < 3 || any(diff(pilotTimes(:)) <= 0)
		error('fcn_VD_controllerDriverSpeedPlannedTorque:pilotTimes', 'pilotTimes must be N x 1, strictly increasing, N >= 3.');
	end
	if ~isnumeric(pilotSpeeds) || numel(pilotSpeeds) ~= numel(pilotTimes)
		error('fcn_VD_controllerDriverSpeedPlannedTorque:pilotSpeeds', 'pilotSpeeds must be N x 1, one speed per pilot time.');
	end
	if ~isstruct(vehicleParameters)
		error('fcn_VD_controllerDriverSpeedPlannedTorque:vehicleParameters', 'vehicleParameters must be a structure.');
	end
	if ~isempty(options.OutputTimes) && (~isnumeric(options.OutputTimes) || numel(options.OutputTimes) < 3 || ...
			any(diff(options.OutputTimes(:)) <= 0))
		error('fcn_VD_controllerDriverSpeedPlannedTorque:outputTimes', 'OutputTimes must be M x 1, strictly increasing, M >= 3.');
	end
	if ~isnumeric(options.SmoothingTime) || ~isscalar(options.SmoothingTime) || options.SmoothingTime < 0
		error('fcn_VD_controllerDriverSpeedPlannedTorque:smoothingTime', 'SmoothingTime must be one number, 0 or more (s).');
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
% Mass and rolling radius, from the structure the pilot run used
if isfield(vehicleParameters,'m') && isfield(vehicleParameters,'Re')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
end
massTimesRadius = vehicle.m*mean(vehicle.Re(:));

% The times to give the torque at, and the pilot speed there
if isempty(options.OutputTimes)
	outputTimes = pilotTimes(:);
else
	outputTimes = options.OutputTimes(:);
end
forwardSpeed = interp1(pilotTimes(:), pilotSpeeds(:), outputTimes, 'linear', 'extrap');

% Smooth, then differentiate: the torque that cancels the slowing
smoothingSamples = max(round(options.SmoothingTime/median(diff(outputTimes))), 1);
smoothedSpeed = movmean(forwardSpeed, smoothingSamples);
totalTorque = -massTimesRadius*gradient(smoothedSpeed, outputTimes);
torqueSchedule = [outputTimes totalTorque];

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 1, 'TileSpacing', 'compact');
	title(tiles, 'fcn\_VD\_controllerDriverSpeedPlannedTorque: the torque that cancels the pilot run''s slowing');
	axesSpeed = nexttile(tiles);
	plot(axesSpeed, pilotTimes, pilotSpeeds, 'k-', 'LineWidth', 1);
	hold(axesSpeed, 'on');
	plot(axesSpeed, outputTimes, smoothedSpeed, 'b-', 'LineWidth', 2);
	grid(axesSpeed, 'on');
	ylabel(axesSpeed, 'Pilot speed U (m/s)');
	legend(axesSpeed, {'pilot run (coasting)', sprintf('smoothed over %.2f s', options.SmoothingTime)}, 'Location', 'best');
	axesTorque = nexttile(tiles);
	plot(axesTorque, outputTimes, totalTorque, 'r-', 'LineWidth', 2);
	grid(axesTorque, 'on');
	xlabel(axesTorque, 'Time (s)');
	ylabel(axesTorque, 'Planned total wheel torque (N-m)');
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
