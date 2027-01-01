function steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, speed, curvatures, options)
%% fcn_VD_maneuverEnvelopesSteadyTurn
% Finds what holds a car in a steady turn: for each curvature of the road,
% the steering angle, the sideways velocity, the wheel speeds and the
% drive torque at which nothing changes any more. The model is st5dof with
% brush tires, so near the grip limit a little more curvature needs a lot
% more steering, as on a real car.
%
% It gives the starting states for simulating a car that is ALREADY
% turning when a maneuver starts (fcn_VD_maneuverEnvelopesTurnTable).
%
% How it works: in a steady turn, five rates of st5dof are zero (forward
% speed, sideways velocity, yaw rate, and the two wheel speeds). Newton's
% method finds the five unknowns that make them zero. It starts from
% driving straight, where the answer is easy, and tightens the turn in
% small steps, each starting from the last answer.
%
% FORMAT:
%
%      steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, ...
%          speed, curvatures, (FrictionCoefficient=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat), or a structure
%      already made by fcn_VD_brushModelParameters (Model "st5dof").
%
%      speed: the forward speed U, one positive number, in m/s.
%
%      curvatures: M x 1 column, 1/radius of the CG's path, in 1/m.
%      Positive turns left, negative right, 0 is straight.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: tire-road friction. Default 0.75 (dry).
%
%      FigNum: a figure number to plot the steering against the curvature.
%      If -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      steadyTurn: a structure with one row per curvature:
%          Curvatures       M x 1, as given (1/m)
%          Steering         M x 1, front road-wheel angle (rad)
%          FrontTorque      M x 1, total torque on the front axle (N-m)
%          InitialStates    M x 8, [U V r omegaFront omegaRear X Y Phi],
%                           ready for fcn_VD_st5dofRK4, at the origin and
%                           facing +X
%      It stops with an error when the car cannot hold a turn: the tires
%      do not have the grip.
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters
%      fcn_VD_st5dofDerivatives
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, 55*0.44704, 1/150);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesSteadyTurn
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSteadyTurn
%   % * First write (W159, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSteadyTurn
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

arguments
	vehicleParameters
	speed
	curvatures
	options.FrictionCoefficient = 0.75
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
	if ~isstruct(vehicleParameters)
		error('fcn_VD_maneuverEnvelopesSteadyTurn:badVehicle', 'vehicleParameters must be a structure.');
	end
	if ~isnumeric(speed) || ~isscalar(speed) || ~(speed > 0)
		error('fcn_VD_maneuverEnvelopesSteadyTurn:badSpeed', 'speed must be one positive number (m/s).');
	end
	if ~isnumeric(curvatures) || ~iscolumn(curvatures) || any(~isfinite(curvatures))
		error('fcn_VD_maneuverEnvelopesSteadyTurn:badCurvatures', 'curvatures must be an M x 1 column of finite numbers (1/m).');
	end
	if ~isnumeric(options.FrictionCoefficient) || ~isscalar(options.FrictionCoefficient) || ~(options.FrictionCoefficient > 0)
		error('fcn_VD_maneuverEnvelopesSteadyTurn:badFriction', 'FrictionCoefficient must be one positive number.');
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
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
end
rollingRadius = vehicle.Re(:).*ones(2,1);

% The turns to solve, from straight to the tightest: the ones asked for,
% and small steps between them. A right turn is the mirror image of the
% left turn, so only left turns are solved.
sizes = abs(curvatures);
turnsToSolve = unique([linspace(0, max(sizes), 41)'; sizes]);
Nturns = numel(turnsToSolve);

% The unknowns: [V; steering; omegaFront; omegaRear; front torque]
unknowns = [0; 0; speed./rollingRadius; 0];
solutions = nan(Nturns, 5);
for ith_turn = 1:Nturns
	[unknowns, largestRate] = fcn_INTERNAL_solveTurn(unknowns, turnsToSolve(ith_turn), speed, vehicle, options.FrictionCoefficient);
	if ~(largestRate < 1E-6)
		error('fcn_VD_maneuverEnvelopesSteadyTurn:noSteadyTurn', ...
			'At %.1f m/s and friction %.2f the car cannot hold a turn of %.1f m radius (%.2f g).', ...
			speed, options.FrictionCoefficient, 1/turnsToSolve(ith_turn), speed^2*turnsToSolve(ith_turn)/9.81);
	end
	solutions(ith_turn,:) = unknowns';
end

[~, rowOfEach] = ismember(sizes, turnsToSolve);
chosen = solutions(rowOfEach,:);
turnSign = sign(curvatures);
lateralVelocity = turnSign.*chosen(:,1);
yawRate = curvatures.*hypot(speed, lateralVelocity);
zeroColumn = zeros(numel(curvatures), 1);

steadyTurn = struct( ...
	'Curvatures', curvatures, ...
	'Steering', turnSign.*chosen(:,2), ...
	'FrontTorque', chosen(:,5), ...
	'InitialStates', [speed + zeroColumn, lateralVelocity, yawRate, chosen(:,3:4), zeroColumn, zeroColumn, zeroColumn]);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plot(axesHandle, turnsToSolve, solutions(:,2), 'b-', 'LineWidth', 2, 'DisplayName', 'left turns');
	plot(axesHandle, sizes, chosen(:,2), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'the turns asked for');
	xlabel(axesHandle, 'Curvature (1/m)');
	ylabel(axesHandle, 'Road-wheel angle that holds the turn (rad)');
	title(axesHandle, sprintf('Steady turns (st5dof): %.1f m/s, friction %.2f', speed, options.FrictionCoefficient));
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

%% fcn_INTERNAL_solveTurn
function [unknowns, largestRate] = fcn_INTERNAL_solveTurn(unknowns, curvature, speed, vehicle, frictionCoefficient)
% Newton's method: change the five unknowns until the five rates are zero.
% Each step is halved while it would make things worse.
differenceSteps = [1E-5; 1E-6; 1E-6; 1E-6; 1E-2];
rateScale = [1; 1; 1; 100; 100];     % wheel rates are large numbers: weigh them less
rates = @(z) fcn_INTERNAL_rates(z, curvature, speed, vehicle, frictionCoefficient);
for ith_iteration = 1:60
	ratesNow = rates(unknowns);
	if max(abs(ratesNow)) < 1E-9
		break
	end
	slopes = zeros(5);
	for ith_unknown = 1:5
		change = zeros(5,1);
		change(ith_unknown) = differenceSteps(ith_unknown);
		slopes(:,ith_unknown) = (rates(unknowns + change) - rates(unknowns - change))/(2*differenceSteps(ith_unknown));
	end
	if ~all(isfinite(slopes),'all') || rcond(slopes) < eps
		break
	end
	newtonStep = -slopes\ratesNow;
	stepSize = 1;
	while stepSize > 1E-3 && ~(max(abs(rates(unknowns + stepSize*newtonStep)./rateScale)) < max(abs(ratesNow./rateScale)))
		stepSize = stepSize/2;
	end
	unknowns = unknowns + stepSize*newtonStep;
end
largestRate = max(abs(rates(unknowns)));
end % Ends fcn_INTERNAL_solveTurn

%% fcn_INTERNAL_rates
function fiveRates = fcn_INTERNAL_rates(unknowns, curvature, speed, vehicle, frictionCoefficient)
% The rates of [U V r omegaFront omegaRear] in a turn of this curvature
lateralVelocity = unknowns(1);
yawRate = curvature*hypot(speed, lateralVelocity);
states = [speed; lateralVelocity; yawRate; unknowns(3:4); 0; 0; 0];
accelerationInTurn = [-yawRate*lateralVelocity; yawRate*speed];   % for the load transfer
flatRoad = struct('grade', 0, 'bank_angle', 0);
allRates = fcn_VD_st5dofDerivatives(states, [unknowns(2) unknowns(5) 0], vehicle, accelerationInTurn, ...
	frictionCoefficient, flatRoad, 'longitudinal', -1);
fiveRates = allRates(1:5);
end % Ends fcn_INTERNAL_rates
