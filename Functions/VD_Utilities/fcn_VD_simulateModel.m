function modelRun = fcn_VD_simulateModel(modelName, inputsVsTime, vehicleParameters, speed, options)
%% fcn_VD_simulateModel
% One call runs ANY rung of the model ladder on the SAME inputs, and gives
% back the same structure for every rung, so the rungs can be compared,
% drawn and animated side by side without knowing which model made them
% (W071).
%
% The five rungs, simplest first:
%      kinematicPointMass : a dot that turns at a given yaw rate; it has no
%                           steering, so it is given the yaw rate a
%                           kinematic bicycle would have:
%                           speed x tan(steering) / wheelbase
%      kinematicBicycle   : steering sets the yaw rate; no tires, no mass
%      st2dof             : single track, mass, yaw inertia, linear tires
%                           that must slip; constant speed
%      st5dof             : single track, brush tires with friction, wheel
%                           spin, and a speed that changes with the torque
%      dt7dof             : double track: four wheels, each its own spin,
%                           load and tire force
% The first three hold the speed constant; the last two start at it and
% let the wheel torque and the tires change it.
%
% The output also says, for each rung, which inputs and parameters it
% USES, which it IGNORES, and which it DERIVES from the standard
% structure: that is where a mismatch between rungs shows.
%
% FORMAT:
%
%      modelRun = fcn_VD_simulateModel(modelName, inputsVsTime, ...
%          vehicleParameters, speed, (DeltaT=...), (TimeInterval=...), ...
%          (FrictionCoefficient=...), (FigNum=...))
%
% INPUTS:
%
%      modelName: one of "kinematicPointMass", "kinematicBicycle",
%      "st2dof", "st5dof", "dt7dof" (the names fcn_VD_statesToStruct
%      uses).
%
%      inputsVsTime: M x 2 [time steering] or M x 3 [time steering
%      totalWheelTorque], in s, rad (front road-wheel angle, positive
%      steers left), N-m (positive drives, negative brakes). Only st5dof
%      and dt7dof use the torque; it is zero if the column is left out.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat).
%
%      speed: the forward speed, m/s (more than 0): held constant by the
%      first three rungs, the starting speed of the last two.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      DeltaT: the output time step, s. Default 0.01.
%
%      TimeInterval: 1 x 2 [startTime endTime], s. Default: the first and
%      last times of inputsVsTime.
%
%      FrictionCoefficient: tire-road friction, used by st5dof and dt7dof.
%      Default 0.75 (dry).
%
%      FigNum: a figure number to plot the path and the speed. If -1,
%      skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      modelRun: a structure, the same fields for every rung:
%          Model          : the model's name (string)
%          Time           : N x 1, s (st5dof and dt7dof may end early, if
%                           the vehicle stops)
%          X, Y, Phi      : N x 1 position (m) and yaw angle (rad), ENU
%          U, V, r        : N x 1 forward and sideways speed (m/s) and yaw
%                           rate (rad/s); V is 0 for the kinematic rungs
%          SteeringAngles : N x 2 [front rear] road-wheel angles used, rad
%                           (rear is always 0); the point mass's are the
%                           ones its yaw rate was made from
%          (Per-wheel values are in README guideline C5's order, FL RL RR
%          FR: front left, rear left, rear right, front right.)
%          WheelTorques   : N x 4 [FL RL RR FR], N-m; 0 where the rung
%                           ignores torque; st5dof's axle torque is split
%                           evenly between its two wheels
%          SlipAngles     : N x 4 [FL RL RR FR], rad; NaN for the kinematic
%                           rungs (no tires); the single-track rungs give
%                           each axle's angle to both of its wheels
%          TireForces     : N x 4 x 2, wheels [FL RL RR FR] by [Fx Fy], N,
%                           in each wheel's own frame (Fx along the wheel,
%                           forward; Fy to its left): the forces the model
%                           used. One moment k, one row per wheel, as
%                           fcn_VD_plotVehicleStickFigure takes it:
%                           squeeze(modelRun.TireForces(k,:,:)). NaN for
%                           the kinematic rungs (no tires); st2dof's Fx is
%                           0 (linear lateral tires only); the
%                           single-track rungs split each axle's force
%                           evenly between its two wheels
%          FlagConstantSpeed : true for the first three rungs
%          States         : the model's own state trajectory
%          NamedStates    : the same, by name (fcn_VD_statesToStruct)
%          Parameters     : structure with Uses, Ignores, Derives (cell
%                           arrays of text): what this rung takes from the
%                           inputs and vehicleParameters
%
% DEPENDENCIES:
%
%      fcn_VD_kinematicPointMassRK4, fcn_VD_kinematicBicycleRK4,
%      fcn_VD_st2dofRK4, fcn_VD_st5dofRK4, fcn_VD_dt7dofRK4,
%      fcn_VD_st2dofSlipAngles, fcn_VD_st5dofSlipAngles,
%      fcn_VD_dt7dofSlipAngles, fcn_VD_statesToStruct
%
% EXAMPLES:
%
%      testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
%      modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
%      for ith_model = 1:numel(modelNames)
%          runs(ith_model) = fcn_VD_simulateModel(modelNames(ith_model), ...
%              testCase.SteeringInputsVsTime, testCase.VehicleParameters, 20, ...
%              DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1); %#ok<SAGROW>
%      end
%
%     See the script: script_test_fcn_VD_simulateModel
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateModel
%   % * First write (W071): any rung on the same inputs, one structure
%   %   out, with what each rung uses, ignores and derives.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateModel
%   % * WheelTorques and SlipAngles in README C5's wheel order, FL RL RR
%   %   FR (was FL FR RL RR), the order fcn_VD_plotVehicleStickFigure
%   %   takes (W107, D144 <- Q160 A)
%   % * New output field TireForces (N x 4 x 2, [Fx Fy] per wheel, wheel
%   %   frame): st5dof and dt7dof give the forces their solvers used
%   %   (their results.TireForcesLongitudinal and ...Lateral), st2dof its
%   %   linear lateral forces (W107)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Closed-loop driving (a SteeringController for every rung) once the
%   ladder demo needs it (W070).
% - A Simulink=true option to run each rung's Simulink twin instead
%   (W069).

arguments
	modelName
	inputsVsTime
	vehicleParameters
	speed
	options.DeltaT = 0.01
	options.TimeInterval = []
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

knownModels = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
if flag_check_inputs
	if ~(ischar(modelName) || isstring(modelName)) || ~any(strcmp(string(modelName), knownModels))
		error('fcn_VD_simulateModel:modelName', 'modelName must be one of: %s.', strjoin(knownModels, ', '));
	end
	if ~isnumeric(inputsVsTime) || ~ismatrix(inputsVsTime) || ~any(size(inputsVsTime,2) == [2 3]) ...
			|| size(inputsVsTime,1) < 2 || any(~isfinite(inputsVsTime), 'all')
		error('fcn_VD_simulateModel:inputs', 'inputsVsTime must be M x 2 [time steering] or M x 3 [time steering totalWheelTorque], finite, at least 2 rows.');
	end
	if ~isstruct(vehicleParameters) || ~isfield(vehicleParameters, 'DistancesWheelbase')
		error('fcn_VD_simulateModel:vehicleParameters', 'vehicleParameters must be the standard structure (with DistancesWheelbase).');
	end
	if ~isnumeric(speed) || ~isscalar(speed) || ~(speed > 0) || ~isfinite(speed)
		error('fcn_VD_simulateModel:speed', 'speed must be one finite number more than 0 (m/s).');
	end
	if ~isnumeric(options.DeltaT) || ~isscalar(options.DeltaT) || ~(options.DeltaT > 0)
		error('fcn_VD_simulateModel:deltaT', 'DeltaT must be one number more than 0 (s).');
	end
	if ~isempty(options.TimeInterval) && (~isnumeric(options.TimeInterval) || numel(options.TimeInterval) ~= 2 ...
			|| ~(options.TimeInterval(2) > options.TimeInterval(1)))
		error('fcn_VD_simulateModel:timeInterval', 'TimeInterval must be [startTime endTime] with endTime after startTime.');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
modelName = string(modelName);
deltaT = options.DeltaT;
timeInterval = options.TimeInterval;
if isempty(timeInterval)
	timeInterval = [inputsVsTime(1,1) inputsVsTime(end,1)];
end
steeringVsTime = inputsVsTime(:,1:2);
if size(inputsVsTime,2) == 3
	torqueVsTime = inputsVsTime(:,[1 3]);
else
	torqueVsTime = [inputsVsTime(:,1) zeros(size(inputsVsTime,1),1)];
end
flagTorqueGiven = any(torqueVsTime(:,2) ~= 0);
wheelbase = vehicleParameters.DistancesWheelbase;

uses = {};
ignores = {};
derives = {};
switch modelName
	case "kinematicPointMass"
		% No steering: the yaw rate a kinematic bicycle would have
		yawRateVsTime = [steeringVsTime(:,1), speed*tan(steeringVsTime(:,2))/wheelbase];
		[states, timeVector] = fcn_VD_kinematicPointMassRK4([0 0 0], deltaT, timeInterval, ...
			yawRateVsTime, struct('U', speed), -1);
		named = fcn_VD_statesToStruct(states, 'kinematicPointMass', FigNum=-1);
		steeringUsed = interp1(steeringVsTime(:,1), steeringVsTime(:,2), timeVector, 'linear', 0);
		numberOfRows = numel(timeVector);
		U = speed*ones(numberOfRows,1);
		V = zeros(numberOfRows,1);
		r = interp1(yawRateVsTime(:,1), yawRateVsTime(:,2), timeVector, 'linear', 0);
		slipAngles = nan(numberOfRows,4);
		wheelTorques = zeros(numberOfRows,4);
		tireForces = nan(numberOfRows,4,2);
		uses = {'speed (held constant)', 'steering, turned into a yaw rate', 'DistancesWheelbase'};
		derives = {'yaw rate = speed x tan(steering) / DistancesWheelbase'};
		ignores = {'wheel torque', 'friction', 'mass, inertia and tires'};
		flagConstantSpeed = true;

	case "kinematicBicycle"
		[states, timeVector, steeringUsed] = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, ...
			steeringVsTime, struct('U', speed, 'L', wheelbase), -1);
		named = fcn_VD_statesToStruct(states, 'kinematicBicycle', FigNum=-1);
		numberOfRows = numel(timeVector);
		U = speed*ones(numberOfRows,1);
		V = zeros(numberOfRows,1);
		r = speed*tan(steeringUsed(:))/wheelbase;
		slipAngles = nan(numberOfRows,4);
		wheelTorques = zeros(numberOfRows,4);
		tireForces = nan(numberOfRows,4,2);
		uses = {'speed (held constant)', 'steering', 'DistancesWheelbase'};
		ignores = {'wheel torque', 'friction', 'mass, inertia and tires'};
		flagConstantSpeed = true;

	case "st2dof"
		[states, timeVector, steeringUsed] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, ...
			steeringVsTime, vehicleParameters, speed, -1);
		named = fcn_VD_statesToStruct(states, 'st2dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		U = speed*ones(numberOfRows,1);
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		tireForces = zeros(numberOfRows,4,2);
		for ith_row = 1:numberOfRows
			% The same (linear) slip angles and lateral forces the st2dof
			% derivatives use; [front rear] given to [FL RL RR FR]
			axleSlip = fcn_VD_st2dofSlipAngles(speed, V(ith_row), r(ith_row), [steeringUsed(ith_row) 0], ...
				vehicleParameters, 1, -1);
			slipAngles(ith_row,:) = axleSlip([1 2 2 1]);
			axleLateralForce = fcn_VD_st2dofTireForcesLinear(reshape(axleSlip,1,2), vehicleParameters, -1);
			tireForces(ith_row,:,2) = axleLateralForce([1 2 2 1])/2;
		end
		wheelTorques = zeros(numberOfRows,4);
		uses = {'speed (held constant)', 'steering', 'DistancesWheelbase', 'DistancesCGFromRearAxle', 'Mass', 'Izz', ...
			'TireFrontCorneringCoefficient', 'TireRearCorneringCoefficient'};
		ignores = {'wheel torque', 'friction (linear tires never saturate)'};
		flagConstantSpeed = true;

	case "st5dof"
		[states, timeVector, inputsUsed, results] = fcn_VD_st5dofRK4([speed 0 0 0 0 0], deltaT, timeInterval, ...
			[steeringVsTime torqueVsTime(:,2)], vehicleParameters, FrictionCoefficient=options.FrictionCoefficient, FigNum=-1);
		named = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		steeringUsed = inputsUsed(:,1);
		U = named.U;
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		for ith_row = 1:numberOfRows
			axleSlip = fcn_VD_st5dofSlipAngles(U(ith_row), V(ith_row), r(ith_row), [steeringUsed(ith_row); 0], results.Vehicle);
			slipAngles(ith_row,:) = axleSlip([1 2 2 1])';
		end
		% Axle values [front rear] to wheels [FL RL RR FR], each axle's
		% torque and force split evenly between its two wheels
		axleToWheel = [1 2 2 1];
		wheelTorques = inputsUsed(:, 1 + axleToWheel)/2;
		tireForces = cat(3, results.TireForcesLongitudinal(:,axleToWheel), results.TireForcesLateral(:,axleToWheel))/2;
		uses = {'starting speed', 'steering', 'total wheel torque', 'friction'};
		derives = fcn_INTERNAL_derivedNames(results.Vehicle);
		flagConstantSpeed = false;

	case "dt7dof"
		[states, timeVector, inputsUsed, results] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, timeInterval, ...
			[steeringVsTime torqueVsTime(:,2)], vehicleParameters, FrictionCoefficient=options.FrictionCoefficient, FigNum=-1);
		named = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		steeringUsed = inputsUsed(:,1);
		U = named.U;
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		for ith_row = 1:numberOfRows
			wheelSlip = fcn_VD_dt7dofSlipAngles(U(ith_row), V(ith_row), r(ith_row), ...
				[steeringUsed(ith_row); steeringUsed(ith_row); 0; 0], results.Vehicle);
			slipAngles(ith_row,:) = wheelSlip';
		end
		% dt7dof lists its wheels FL FR RL RR; README C5 is FL RL RR FR
		modelToC5 = [1 3 4 2];
		slipAngles = slipAngles(:,modelToC5);
		wheelTorques = inputsUsed(:, 1 + modelToC5);
		tireForces = cat(3, results.TireForcesLongitudinal(:,modelToC5), results.TireForcesLateral(:,modelToC5));
		uses = {'starting speed', 'steering', 'total wheel torque (front-wheel drive; braking split by load)', 'friction'};
		derives = fcn_INTERNAL_derivedNames(results.Vehicle);
		flagConstantSpeed = false;
end
if flagConstantSpeed && flagTorqueGiven
	% Say plainly that the torque given had no effect on this rung
	ignores{end+1} = 'the wheel torque given (this rung holds the speed constant)';
end
if flagConstantSpeed
	ignores{end+1} = 'FrictionCoefficient';
end

modelRun = struct( ...
	'Model', modelName, ...
	'Time', timeVector(:), ...
	'X', named.X, 'Y', named.Y, 'Phi', named.Phi, ...
	'U', U(:), 'V', V(:), 'r', r(:), ...
	'SteeringAngles', [steeringUsed(:) zeros(numel(timeVector),1)], ...
	'WheelTorques', wheelTorques, ...
	'SlipAngles', slipAngles, ...
	'TireForces', tireForces, ...
	'FlagConstantSpeed', flagConstantSpeed, ...
	'States', states, ...
	'NamedStates', named, ...
	'Parameters', struct('Uses', {uses}, 'Ignores', {ignores}, 'Derives', {derives}));

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 1);
	pathAxes = nexttile(tiles);
	hold(pathAxes, 'on'); grid(pathAxes, 'on');
	plot(pathAxes, modelRun.X, modelRun.Y, 'b-', 'LineWidth', 1.5);
	xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
	title(pathAxes, sprintf('fcn\\_VD\\_simulateModel: %s', modelName));
	speedAxes = nexttile(tiles);
	hold(speedAxes, 'on'); grid(speedAxes, 'on');
	plot(speedAxes, modelRun.Time, modelRun.U, 'r-', 'LineWidth', 1.5);
	xlabel(speedAxes, 'Time [s]'); ylabel(speedAxes, 'Forward speed U [m/s]');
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

%% fcn_INTERNAL_derivedNames
function derives = fcn_INTERNAL_derivedNames(brushVehicle)
% The brush-model values the solver made from the standard structure
% (fcn_VD_brushModelParameters), listed by name, so a reader sees what the
% upper rungs take that the lower rungs never look at.
derives = cellfun(@(name) sprintf('%s (from fcn_VD_brushModelParameters)', name), ...
	fieldnames(brushVehicle)', 'UniformOutput', false);
end % Ends fcn_INTERNAL_derivedNames
