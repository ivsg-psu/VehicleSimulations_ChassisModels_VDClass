function swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters, options)
%% fcn_VD_maneuverEnvelopesSwerveTable
% Simulates a set of swerves to the left ONCE, so that the path of any
% swerve, on a road of any curvature, can be looked up afterwards with
% fcn_VD_maneuverEnvelopesSwervePaths (design note
% Documentation_VDClass_ManeuverTrees.md, part 3).
%
% The swerve is one period of a sine, added to the steering that holds the
% road's curve: left, then right, then back where it began (Sean, D299).
% The car moves over and ends along the road again. Two numbers describe
% it:
%      period      how long the swerve takes; longer moves further
%      amplitude   how hard it steers. The FULL amplitude is the largest
%                  that keeps the car's sideways acceleration (curve and
%                  swerve together) within the limit, and the steering
%                  within its fastest rate. A share of it gives a gentler
%                  swerve.
%
% The model is st5dof with its brush tires. The table takes about a minute
% to make: make it once and keep it (for example with
% fcn_VD_demoStoredResults). It belongs to one vehicle, one speed, one
% friction and one acceleration limit.
%
% FORMAT:
%
%      swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, ...
%          vehicleParameters, (AccelerationLimit=...), (Periods=...), ...
%          (AmplitudeShares=...), (NumberOfTurns=...), (LargestTurn=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      capability: from fcn_VD_maneuverEnvelopesCapability, for ONE speed.
%      Its Speed, FrictionCoefficient and MaxSteeringRate are used.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      AccelerationLimit: the largest sideways acceleration, in g.
%      Default 0.5.
%
%      Periods: 1 x P, rising, in seconds. Default from 0.8 to 4 s.
%
%      AmplitudeShares: 1 x A, rising, the last one 1. Default
%      [0.25 0.5 0.75 1]. (A share of 0, no swerve, is added.)
%
%      NumberOfTurns: how many left and how many right turns to store,
%      besides going straight. Default 4.
%
%      LargestTurn: the tightest stored turn, as a share of the
%      acceleration limit. Default 0.8 (0.4 g at a limit of 0.5 g).
%
%      FigNum: a figure number to plot the straight-road swerves at full
%      amplitude. If -1, skips input checks and plotting (fast mode).
%      Default [].
%
% OUTPUTS:
%
%      swerveTable: a structure with
%          Paths               N x 3 x P x (A+1) x C: for each instant,
%                              period, amplitude share and turn,
%                              [extra distance, offset, heading]: distance
%                              along the car's own lane line minus speed x
%                              time (m), distance moved to its left (m),
%                              the nose's angle from the road (rad)
%          PeriodShares        N x 1, the instants as a share of the
%                              period, 1 once the swerve has ended
%          TimesAfter          N x 1, seconds since the swerve ended
%          Periods, AmplitudeShares
%          FullAmplitudes      P x C, rad
%          PeakAccelerations   P x C, in g, at full amplitude
%          NumberOfSimulations how many swerves were simulated to make it
%          Curvatures          1 x C, 1/m, left turns positive
%          HoldingSteering     1 x C, rad: holds each turn
%          CurveCurvatures, CurveSteering   the same relation, finer
%          Speed, FrictionCoefficient, AccelerationLimit
%          HalfWidth, CGToFrontBumper, CGToRearBumper   the vehicle's
%                              size, m
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters
%      fcn_VD_maneuverEnvelopesSteadyTurn
%      fcn_VD_maneuverEnvelopesTransform
%      fcn_VD_st5dofRK4
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
%      swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters);
%      swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/250);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesSwerveTable
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSwerveTable
%   % * First write (W159, D299, D300)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSwerveTable
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - Swerves to the right (now: mirror the road and the object).

arguments
	capability
	vehicleParameters
	options.AccelerationLimit = 0.5
	options.Periods = [0.8 1 1.2 1.4 1.6 1.8 2 2.3 2.6 3 3.5 4]
	options.AmplitudeShares = [0.25 0.5 0.75 1]
	options.NumberOfTurns = 4
	options.LargestTurn = 0.8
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
	neededFields = {'Speed','FrictionCoefficient','MaxSteeringRate'};
	if ~isstruct(capability) || ~all(isfield(capability, neededFields)) || numel(capability.Speed)~=1
		error('fcn_VD_maneuverEnvelopesSwerveTable:badCapability', 'capability must come from fcn_VD_maneuverEnvelopesCapability, for one speed.');
	end
	neededFields = {'DistancesWidth','DistancesWheelbase','DistancesCGFromRearAxle','DistancesFrontOverhang','DistancesRearOverhang'};
	if ~isstruct(vehicleParameters) || ~all(isfield(vehicleParameters, neededFields))
		error('fcn_VD_maneuverEnvelopesSwerveTable:badVehicle', 'vehicleParameters must be a standard vehicle structure, with its size.');
	end
	if ~isscalar(options.AccelerationLimit) || ~(options.AccelerationLimit > 0) || ~(options.AccelerationLimit < capability.FrictionCoefficient)
		error('fcn_VD_maneuverEnvelopesSwerveTable:badAccelerationLimit', 'AccelerationLimit (in g) must be above 0 and below the friction coefficient.');
	end
	if ~isrow(options.Periods) || numel(options.Periods) < 2 || any(diff([0 options.Periods]) <= 0)
		error('fcn_VD_maneuverEnvelopesSwerveTable:badPeriods', 'Periods must be a row of at least two rising, positive numbers (s).');
	end
	if ~isrow(options.AmplitudeShares) || any(diff([0 options.AmplitudeShares]) <= 0) || options.AmplitudeShares(end)~=1
		error('fcn_VD_maneuverEnvelopesSwerveTable:badAmplitudeShares', 'AmplitudeShares must be a row, rising from above 0 to 1.');
	end
	if ~isscalar(options.NumberOfTurns) || options.NumberOfTurns < 1 || options.NumberOfTurns~=round(options.NumberOfTurns)
		error('fcn_VD_maneuverEnvelopesSwerveTable:badNumberOfTurns', 'NumberOfTurns must be a whole number, at least 1.');
	end
	if ~isscalar(options.LargestTurn) || ~(options.LargestTurn > 0) || ~(options.LargestTurn < 1)
		error('fcn_VD_maneuverEnvelopesSwerveTable:badLargestTurn', 'LargestTurn must be between 0 and 1.');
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
speed = capability.Speed;
frictionCoefficient = capability.FrictionCoefficient;
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
periods = options.Periods;
shares = [0 options.AmplitudeShares];

% The stored turns: equal steps in the steering that holds them, right
% turns first, then straight, then left turns
largestCurvature = options.LargestTurn*options.AccelerationLimit*9.81/speed^2;
curveCurvatures = linspace(0, largestCurvature, 41)';
curve = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, speed, curveCurvatures, FrictionCoefficient=frictionCoefficient, FigNum=-1);
if any(diff(curve.Steering) <= 0)
	error('fcn_VD_maneuverEnvelopesSwerveTable:steeringNotRising', ...
		'At %.1f m/s a tighter turn does not always need more steering (the car oversteers), so the stored turns cannot be spaced by steering.', speed);
end
leftTurns = interp1(curve.Steering, curveCurvatures, linspace(0, curve.Steering(end), options.NumberOfTurns + 1));
leftTurns([1 end]) = [0 largestCurvature];
curvatures = [-fliplr(leftTurns(2:end)) leftTurns];
turns = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, speed, curvatures', FrictionCoefficient=frictionCoefficient, FigNum=-1);

% The instants kept: 51 during the swerve, 20 in the second after it
periodShares = [linspace(0,1,51)'; ones(20,1)];
timesAfter = [zeros(51,1); (0.05:0.05:1)'];

Nperiods = numel(periods);
Nturns = numel(curvatures);
paths = zeros(numel(periodShares), 3, Nperiods, numel(shares), Nturns);
fullAmplitudes = nan(Nperiods, Nturns);
peakAccelerations = nan(Nperiods, Nturns);
numberOfSimulations = 0;
for ith_turn = 1:Nturns
	start = struct('InitialStates', turns.InitialStates(ith_turn,:), 'Steering', turns.Steering(ith_turn), ...
		'FrontTorque', turns.FrontTorque(ith_turn), 'Curvature', curvatures(ith_turn));
	% With no swerve only the heading is not zero: the nose's angle from the road
	paths(:,3,:,1,ith_turn) = -atan2(start.InitialStates(2), start.InitialStates(1));
	for ith_period = 1:Nperiods
		period = periods(ith_period);
		[amplitude, Ntries] = fcn_INTERNAL_fullAmplitude(start, period, options.AccelerationLimit, capability.MaxSteeringRate, vehicle, frictionCoefficient);
		fullAmplitudes(ith_period, ith_turn) = amplitude;
		numberOfSimulations = numberOfSimulations + Ntries + numel(options.AmplitudeShares);
		instants = periodShares*period + timesAfter;
		for ith_share = 2:numel(shares)
			[times, roadPath, peak] = fcn_INTERNAL_swerve(start, shares(ith_share)*amplitude, period, 1, vehicle, frictionCoefficient);
			roadPath(:,1) = roadPath(:,1) - speed*times;
			paths(:,:,ith_period,ith_share,ith_turn) = interp1(times, roadPath, min(instants, times(end)), 'spline');
		end
		peakAccelerations(ith_period, ith_turn) = peak;    % the last share is the full amplitude
	end
end

swerveTable = struct( ...
	'Paths', paths, ...
	'PeriodShares', periodShares, ...
	'TimesAfter', timesAfter, ...
	'Periods', periods, ...
	'AmplitudeShares', shares, ...
	'FullAmplitudes', fullAmplitudes, ...
	'PeakAccelerations', peakAccelerations, ...
	'NumberOfSimulations', numberOfSimulations, ...
	'Curvatures', curvatures, ...
	'HoldingSteering', turns.Steering', ...
	'CurveCurvatures', curveCurvatures, ...
	'CurveSteering', curve.Steering, ...
	'Speed', speed, ...
	'FrictionCoefficient', frictionCoefficient, ...
	'AccelerationLimit', options.AccelerationLimit, ...
	'HalfWidth', vehicleParameters.DistancesWidth/2, ...
	'CGToFrontBumper', vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesFrontOverhang, ...
	'CGToRearBumper', vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesRearOverhang);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	colors = parula(Nperiods + 1);
	for ith_period = 1:Nperiods
		distances = speed*(periodShares*periods(ith_period) + timesAfter) + paths(:,1,ith_period,end,options.NumberOfTurns+1);
		plot(axesHandle, distances, paths(:,2,ith_period,end,options.NumberOfTurns+1), '-', 'Color', colors(ith_period,:), ...
			'LineWidth', 1.5, 'DisplayName', sprintf('%.1f s', periods(ith_period)));
	end
	xlabel(axesHandle, 'Distance along the road (m)');
	ylabel(axesHandle, 'Moved to the left (m)');
	title(axesHandle, sprintf('Swerves up to %.2f g, by period (%.1f m/s, straight road)', options.AccelerationLimit, speed));
	legend(axesHandle, 'Location', 'northwest');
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

%% fcn_INTERNAL_fullAmplitude
function [amplitude, Ntries] = fcn_INTERNAL_fullAmplitude(start, period, limit, steeringRate, vehicle, frictionCoefficient)
% The largest amplitude that keeps the peak sideways acceleration within
% the limit. A sine's fastest steering is amplitude x 2 pi / period, so
% the steering rate caps it too. More amplitude gives a higher peak, almost
% in proportion: guess by a straight line between a value that is too low
% and one that is too high, and halve the gap when a guess helps little.
tolerance = 0.0005;    % in g
Ntries = 1;
above = min(steeringRate*period/(2*pi), 0.15);
[~, ~, peakAbove] = fcn_INTERNAL_swerve(start, above, period, 0.3, vehicle, frictionCoefficient);
if peakAbove <= limit
	amplitude = above;
	return
end
below = 0;
peakBelow = 0;    % (at no swerve the peak is the curve's own; lower is a safe start)
for ith_try = 1:40
	Ntries = ith_try + 1;
	gap = above - below;
	if isfinite(peakAbove) && mod(ith_try,3)~=0
		amplitude = below + gap*min(max((limit - tolerance/2 - peakBelow)/(peakAbove - peakBelow), 0.02), 0.98);
	else
		amplitude = below + gap/2;
	end
	[~, ~, peak] = fcn_INTERNAL_swerve(start, amplitude, period, 0.3, vehicle, frictionCoefficient);
	if peak > limit
		above = amplitude;
		peakAbove = peak;
	else
		below = amplitude;
		peakBelow = peak;
		if peak > limit - tolerance
			return
		end
	end
end
amplitude = below;
end % Ends fcn_INTERNAL_fullAmplitude

%% fcn_INTERNAL_swerve
function [times, roadPath, peak] = fcn_INTERNAL_swerve(start, amplitude, period, timeAfter, vehicle, frictionCoefficient)
% One swerve with st5dof. roadPath is [distance along the car's own lane
% line, distance to its left, the nose's angle from the road]; peak is the
% largest sideways acceleration, in g (Inf if the car spins out)
timeStep = 0.01;
Nsteps = ceil((period + timeAfter)/timeStep - 1E-9);
times = timeStep*(0:Nsteps)';
steering = start.Steering + amplitude*sin(2*pi*times/period).*(times < period);
[states, ~, ~, results] = fcn_VD_st5dofRK4(start.InitialStates, timeStep, [0 times(end)], ...
	[times steering repmat([start.FrontTorque 0], numel(times), 1)], vehicle, FrictionCoefficient=frictionCoefficient, FigNum=-1);
if size(states,1)~=numel(times)
	roadPath = [];
	peak = Inf;
	return
end
peak = max(abs(results.Acceleration(:,2)))/9.81;

% Lay the path out with the car starting along +X, then along its lane
% line, a circle (or a straight line) through the start
noseToRoad = atan2(start.InitialStates(2), start.InitialStates(1));
poses = fcn_VD_maneuverEnvelopesTransform(states(:,6:8), [0 0 -noseToRoad], FigNum=-1);
if start.Curvature==0
	roadPath = poses;
else
	radius = 1/start.Curvature;    % negative for a right turn
	turned = atan2(sign(radius)*poses(:,1), sign(radius)*(radius - poses(:,2)));
	roadPath = [radius*turned, radius - sign(radius)*hypot(poses(:,1), radius - poses(:,2)), poses(:,3) - turned];
end
end % Ends fcn_INTERNAL_swerve
