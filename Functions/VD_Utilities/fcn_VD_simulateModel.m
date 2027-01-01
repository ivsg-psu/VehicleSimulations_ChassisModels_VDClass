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
%      SteeringController: [] (default: open loop, the steering column of
%      inputsVsTime) or a driver that follows a path, the same for every
%      rung, so the rungs can be compared on one road (W095, D149): a
%      structure with
%          Type          : the controller's name (fcn_VD_controllerDriverPath)
%          ReferencePath : N x 2 [X Y] path to follow, m
%          Parameters    : the controller's parameters
%          InitialStates : (optional) its starting states
%      Called once per DeltaT, from the vehicle's pose then; the steering
%      column of inputsVsTime is then ignored (its times still set the
%      TimeInterval default).
%
%      HoldSpeed: false (default) or true: st5dof and dt7dof keep the given
%      speed with a driver speed controller
%      (fcn_VD_controllerDriverSpeedProportional, its defaults for this
%      vehicle with a stiff time constant of 0.25 s), so they stay level
%      with the constant-speed rungs; the
%      torque column of inputsVsTime is then ignored. The first three rungs
%      hold the speed anyway.
%
%      SpeedProfile: [] (default: the speed input) or K x 2 [station speed],
%      m and m/s, along the SteeringController's ReferencePath (so it needs
%      a SteeringController): one speed plan for every rung (W116, D168).
%      Each sample, the rung's station on the path (its nearest point) gives
%      the speed: the first three rungs drive it exactly; st5dof and dt7dof
%      follow it with the driver speed controller of HoldSpeed (implied),
%      its target speed read from the plan. Before the first or after the
%      last station, the end speeds hold. The speed input is then the
%      starting speed of st5dof and dt7dof only.
%
%      RoadSurface: [] (default: friction from FrictionCoefficient) or a
%      road structure (fcn_VD_fillStandardRoadSurface, fcn_VD_roadSurface):
%      st5dof and dt7dof read the friction under each tire from it, each
%      step (their solvers' RoadSurface option); FrictionCoefficient is then
%      ignored. The first three rungs have no friction and ignore it.
%
%      Grade: [] (default: level) or the road's grade for st5dof and
%      dt7dof, as their solvers take it: a number (rad, positive uphill)
%      or a structure with ReferencePath and Profile ([station start,
%      station end, grade] rows) for a grade that changes along the road
%      (W115). The first three rungs have no grade term and ignore it.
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
%      fcn_VD_st2dofSlipAngles, fcn_VD_wheelsSlipAngles,
%      fcn_VD_wheelsSlipAngles, fcn_VD_statesToStruct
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
%   % * New options SteeringController (one path-following driver for
%   %   every rung, including the kinematic ones) and HoldSpeed (st5dof
%   %   and dt7dof keep the speed), for the animated ladder on its winding
%   %   road (W095, D149). Calls without them are unchanged.
%   % * New option SpeedProfile (W116, D168): one speed plan, [station
%   %   speed] along the driver's path, for every rung: the first three
%   %   drive it exactly (each sample's speed from the vehicle's station;
%   %   st2dof then stepped one sample at a time), st5dof and dt7dof follow
%   %   it with the HoldSpeed controller. Calls without it are unchanged.
%   % * New option RoadSurface: passed to st5dof's and dt7dof's solvers,
%   %   which read the friction under each tire from it (the ladder road's
%   %   ice). Calls without it are unchanged.
%   % * New option Grade (W115): passed to st5dof's and dt7dof's solvers, a
%   %   number or a grade along the road. Calls without it are unchanged.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateModel
%   % * dt7dof's solver now gives its wheels in README C5's order itself
%   %   (W018), so its outputs are no longer reordered here; the results
%   %   are the same.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateModel
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_simulateModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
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
	options.SteeringController = []
	options.HoldSpeed = false
	options.SpeedProfile = []
	options.RoadSurface = []
	options.Grade = []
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
	if ~isempty(options.SteeringController) && (~isstruct(options.SteeringController) || ...
			~all(isfield(options.SteeringController, {'Type','ReferencePath','Parameters'})))
		error('fcn_VD_simulateModel:steeringController', 'SteeringController must be [] or a structure with Type, ReferencePath and Parameters.');
	end
	if ~isempty(options.SpeedProfile) && (~isnumeric(options.SpeedProfile) || size(options.SpeedProfile,2) ~= 2 ...
			|| size(options.SpeedProfile,1) < 2 || any(diff(options.SpeedProfile(:,1)) <= 0) || any(options.SpeedProfile(:,2) <= 0))
		error('fcn_VD_simulateModel:speedProfile', ['SpeedProfile must be [] or K x 2 [station speed] (K >= 2), ' ...
			'stations increasing, speeds more than 0.']);
	end
	if ~isempty(options.SpeedProfile) && isempty(options.SteeringController)
		error('fcn_VD_simulateModel:speedProfileNeedsPath', 'SpeedProfile needs a SteeringController (its ReferencePath gives the stations).');
	end
	if ~(islogical(options.HoldSpeed) || isnumeric(options.HoldSpeed)) || ~isscalar(options.HoldSpeed)
		error('fcn_VD_simulateModel:holdSpeed', 'HoldSpeed must be true or false.');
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

% Closed loop (optional): one path-following driver for every rung
steeringController = options.SteeringController;
flagClosedLoop = ~isempty(steeringController);
% st5dof and dt7dof: the solvers' own closed-loop options
solverOptions = {};
if flagClosedLoop
	solverOptions = [solverOptions, {'SteeringController', steeringController}];
end
% Friction from a road surface (optional): only st5dof and dt7dof have it
if ~isempty(options.RoadSurface)
	solverOptions = [solverOptions, {'RoadSurface', options.RoadSurface}];
end
% The road's grade (optional, W115): only st5dof and dt7dof have it
if ~isempty(options.Grade)
	solverOptions = [solverOptions, {'Grade', options.Grade}];
end
% One speed plan for every rung (optional, W116): the plan, and the
% stations along the driver's path that it is read against
flagSpeedProfile = ~isempty(options.SpeedProfile);
speedPlan = [];
if flagSpeedProfile
	speedPlan = struct('Profile', options.SpeedProfile, 'Path', steeringController.ReferencePath, ...
		'Stations', [0; cumsum(sqrt(sum(diff(steeringController.ReferencePath).^2, 2)))]);
end
flagHoldSpeed = (logical(options.HoldSpeed) || flagSpeedProfile) && any(modelName == ["st5dof" "dt7dof"]);
if flagHoldSpeed
	% A stiff hold (time constant 0.25 s, not the default 2 s): cornering
	% scrubs speed off the tires, and with the default the upper rungs fell
	% 25 m behind the constant-speed rungs over 40 s of winding road (W095)
	speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters, TimeConstant=0.25);
	speedParameters.TargetSpeed = speed;
	speedFunction = @fcn_VD_controllerDriverSpeedProportional;
	if flagSpeedProfile
		% The target speed read from the plan at the vehicle's station
		speedFunction = @(vehicleState, states, parameters, stepTime, varargin) ...
			fcn_INTERNAL_speedFromPlan(vehicleState, states, parameters, stepTime, speedPlan);
	end
	solverOptions = [solverOptions, {'TorqueController', struct('Function', speedFunction, ...
		'Parameters', speedParameters)}];
end

uses = {};
ignores = {};
derives = {};
switch modelName
	case "kinematicPointMass"
		% No steering: the yaw rate a kinematic bicycle would have
		U = [];
		if flagClosedLoop
			[states, timeVector, steeringUsed, U] = fcn_INTERNAL_kinematicClosedLoop(modelName, speed, wheelbase, ...
				deltaT, timeInterval, steeringController, speedPlan, vehicleParameters);
			r = U.*tan(steeringUsed(:))/wheelbase;
		else
			yawRateVsTime = [steeringVsTime(:,1), speed*tan(steeringVsTime(:,2))/wheelbase];
			[states, timeVector] = fcn_VD_kinematicPointMassRK4([0 0 0], deltaT, timeInterval, ...
				yawRateVsTime, struct('U', speed), -1);
			steeringUsed = interp1(steeringVsTime(:,1), steeringVsTime(:,2), timeVector, 'linear', 0);
			r = interp1(yawRateVsTime(:,1), yawRateVsTime(:,2), timeVector, 'linear', 0);
		end
		named = fcn_VD_statesToStruct(states, 'kinematicPointMass', FigNum=-1);
		numberOfRows = numel(timeVector);
		if isempty(U)
			U = speed*ones(numberOfRows,1);
		end
		V = zeros(numberOfRows,1);
		slipAngles = nan(numberOfRows,4);
		wheelTorques = zeros(numberOfRows,4);
		tireForces = nan(numberOfRows,4,2);
		uses = {'speed (held constant)', 'steering, turned into a yaw rate', 'DistancesWheelbase'};
		derives = {'yaw rate = speed x tan(steering) / DistancesWheelbase'};
		ignores = {'wheel torque', 'friction', 'mass, inertia and tires'};
		flagConstantSpeed = true;

	case "kinematicBicycle"
		U = [];
		if flagClosedLoop
			[states, timeVector, steeringUsed, U] = fcn_INTERNAL_kinematicClosedLoop(modelName, speed, wheelbase, ...
				deltaT, timeInterval, steeringController, speedPlan, vehicleParameters);
		else
			[states, timeVector, steeringUsed] = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, ...
				steeringVsTime, struct('U', speed, 'L', wheelbase), -1);
		end
		named = fcn_VD_statesToStruct(states, 'kinematicBicycle', FigNum=-1);
		numberOfRows = numel(timeVector);
		if isempty(U)
			U = speed*ones(numberOfRows,1);
		end
		V = zeros(numberOfRows,1);
		r = U.*tan(steeringUsed(:))/wheelbase;
		slipAngles = nan(numberOfRows,4);
		wheelTorques = zeros(numberOfRows,4);
		tireForces = nan(numberOfRows,4,2);
		uses = {'speed (held constant)', 'steering', 'DistancesWheelbase'};
		ignores = {'wheel torque', 'friction', 'mass, inertia and tires'};
		flagConstantSpeed = true;

	case "st2dof"
		U = [];
		if flagClosedLoop && flagSpeedProfile
			% A speed that changes: stepped one sample at a time, each step
			% one step of the library's st2dof solver at that sample's speed
			[states, timeVector, steeringUsed, U] = fcn_INTERNAL_kinematicClosedLoop(modelName, speed, wheelbase, ...
				deltaT, timeInterval, steeringController, speedPlan, vehicleParameters);
		elseif flagClosedLoop
			% The st2dof closed loop of the library, with the same driver
			closedLoopOptions = {};
			if isfield(steeringController, 'InitialStates') && ~isempty(steeringController.InitialStates)
				closedLoopOptions = {'InitialControllerStates', steeringController.InitialStates};
			end
			[states, ~, timeVector, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, timeInterval, ...
				steeringController.Type, steeringController.ReferencePath, steeringController.Parameters, ...
				vehicleParameters, speed, closedLoopOptions{:}, 'FigNum', -1);
		else
			[states, timeVector, steeringUsed] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, ...
				steeringVsTime, vehicleParameters, speed, -1);
		end
		named = fcn_VD_statesToStruct(states, 'st2dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		if isempty(U)
			U = speed*ones(numberOfRows,1);
		end
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		tireForces = zeros(numberOfRows,4,2);
		for ith_row = 1:numberOfRows
			% The same (linear) slip angles and lateral forces the st2dof
			% derivatives use; [front rear] given to [FL RL RR FR]
			axleSlip = fcn_VD_st2dofSlipAngles(U(ith_row), V(ith_row), r(ith_row), [steeringUsed(ith_row) 0], ...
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
			[steeringVsTime torqueVsTime(:,2)], vehicleParameters, 'FrictionCoefficient', options.FrictionCoefficient, ...
			solverOptions{:}, 'FigNum', -1);
		named = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		steeringUsed = inputsUsed(:,1);
		U = named.U;
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		for ith_row = 1:numberOfRows
			axleSlip = fcn_VD_wheelsSlipAngles(U(ith_row), V(ith_row), r(ith_row), [steeringUsed(ith_row); 0], results.Vehicle);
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
			[steeringVsTime torqueVsTime(:,2)], vehicleParameters, 'FrictionCoefficient', options.FrictionCoefficient, ...
			solverOptions{:}, 'FigNum', -1);
		named = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
		numberOfRows = numel(timeVector);
		steeringUsed = inputsUsed(:,1);
		U = named.U;
		V = named.V;
		r = named.r;
		slipAngles = zeros(numberOfRows,4);
		for ith_row = 1:numberOfRows
			wheelSlip = fcn_VD_wheelsSlipAngles(U(ith_row), V(ith_row), r(ith_row), ...
				[steeringUsed(ith_row); 0; 0; steeringUsed(ith_row)], results.Vehicle);
			slipAngles(ith_row,:) = wheelSlip';
		end
		% dt7dof lists its wheels in README C5's order, FL RL RR FR (W018)
		wheelTorques = inputsUsed(:, 2:5);
		tireForces = cat(3, results.TireForcesLongitudinal, results.TireForcesLateral);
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
	if ~isempty(options.RoadSurface)
		ignores{end+1} = 'RoadSurface (no friction in this rung)';
	end
elseif ~isempty(options.RoadSurface)
	uses{end+1} = 'friction under each tire from RoadSurface';
	ignores{end+1} = 'FrictionCoefficient (RoadSurface gives the friction)';
end
if ~isempty(options.Grade)
	if flagConstantSpeed
		ignores{end+1} = 'Grade (no grade term in this rung)';
	else
		uses{end+1} = 'the road''s Grade';
	end
end
if flagClosedLoop
	uses{end+1} = sprintf('a path-following driver (%s) for the steering', steeringController.Type);
	ignores{end+1} = 'the steering column of inputsVsTime (the driver steers)';
end
if flagSpeedProfile
	uses{end+1} = 'one speed plan along the path (SpeedProfile), read at the vehicle''s station';
end
if flagHoldSpeed
	uses{end+1} = 'a driver speed controller that holds the given speed';
	ignores{end+1} = 'the torque column of inputsVsTime (the speed controller sets the torque)';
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

%% fcn_INTERNAL_kinematicClosedLoop
function [states, timeVector, steeringUsed, speedUsed] = fcn_INTERNAL_kinematicClosedLoop(modelName, speed, wheelbase, ...
	deltaT, timeInterval, steeringController, speedPlan, vehicleParameters)
% Drives a constant-speed rung (point mass, kinematic bicycle, or st2dof
% when its speed follows a plan) with a path-following driver: once per
% deltaT the driver sees the pose and sets the steering, held for the
% step; each step is one step of the rung's own RK4 solver, so the model
% is exactly the library's. The point mass is given the yaw rate that
% steering would make: speed x tan(steering) / wheelbase. With a speed
% plan (speedPlan not empty, W116), each step's speed is the plan's at the
% vehicle's station; otherwise it is speed throughout.
timeVector = (timeInterval(1):deltaT:timeInterval(2))';
numberOfRows = numel(timeVector);
flagSt2dof = modelName == "st2dof";
if flagSt2dof
	states = zeros(numberOfRows, 5);   % [V r X Y Phi]
	poseColumns = 3:5;
else
	states = zeros(numberOfRows, 3);   % [X Y Phi]
	poseColumns = 1:3;
end
steeringUsed = zeros(numberOfRows, 1);
speedUsed = speed*ones(numberOfRows, 1);
if isfield(steeringController, 'InitialStates') && ~isempty(steeringController.InitialStates)
	controllerStates = reshape(steeringController.InitialStates, 1, []);
else
	controllerInfo = fcn_VD_controllerDriverPath(steeringController.Type);
	controllerStates = controllerInfo.InitialStates;
end
for ith_row = 1:numberOfRows
	thisState = states(ith_row,:);
	pose = thisState(poseColumns);
	if ~isempty(speedPlan)
		speedUsed(ith_row) = fcn_INTERNAL_planSpeed(pose(1:2), speedPlan);
	end
	stepSpeed = speedUsed(ith_row);
	vehicleState = struct('U', stepSpeed, 'V', 0, 'r', 0, 'X', pose(1), 'Y', pose(2), 'Phi', pose(3));
	if flagSt2dof
		vehicleState.V = thisState(1);
		vehicleState.r = thisState(2);
	elseif ith_row > 1
		vehicleState.r = stepSpeed*tan(steeringUsed(ith_row-1))/wheelbase;
	end
	[steeringUsed(ith_row), controllerStates] = fcn_VD_controllerDriverPath(steeringController.Type, vehicleState, ...
		controllerStates, steeringController.ReferencePath, steeringController.Parameters, deltaT, FigNum=-1);
	if ith_row == numberOfRows
		break
	end
	% One step of the rung's own solver, with the steering and speed held
	stepInputs = [0 steeringUsed(ith_row); deltaT steeringUsed(ith_row)];
	switch modelName
		case "kinematicPointMass"
			stepInputs(:,2) = stepSpeed*tan(stepInputs(:,2))/wheelbase;
			stepStates = fcn_VD_kinematicPointMassRK4(thisState, deltaT, [0 deltaT], stepInputs, struct('U', stepSpeed), -1);
		case "kinematicBicycle"
			stepStates = fcn_VD_kinematicBicycleRK4(thisState, deltaT, [0 deltaT], stepInputs, ...
				struct('U', stepSpeed, 'L', wheelbase), -1);
		case "st2dof"
			stepStates = fcn_VD_st2dofRK4(thisState, deltaT, [0 deltaT], stepInputs, vehicleParameters, stepSpeed, -1);
	end
	states(ith_row+1,:) = stepStates(end,:);
end
end % Ends fcn_INTERNAL_kinematicClosedLoop

%% fcn_INTERNAL_planSpeed
function planSpeed = fcn_INTERNAL_planSpeed(position, speedPlan)
% The plan's speed at a position: its station is that of the nearest
% point on the plan's path (segment k joins path rows k and k+1); the end
% speeds hold before the first and after the last station
[~, closestPoint, ~, segmentIndex] = fcn_VD_pathLateralOffset(position, speedPlan.Path, FigNum=-1);
station = speedPlan.Stations(segmentIndex) + norm(closestPoint - speedPlan.Path(segmentIndex,:));
profile = speedPlan.Profile;
station = min(max(station, profile(1,1)), profile(end,1));
planSpeed = interp1(profile(:,1), profile(:,2), station);
end % Ends fcn_INTERNAL_planSpeed

%% fcn_INTERNAL_speedFromPlan
function [totalTorque, controllerStates, controllerOutputs] = fcn_INTERNAL_speedFromPlan(vehicleState, controllerStates, ...
	parameters, deltaT, speedPlan)
% The speed controller of HoldSpeed, its target speed read from the plan
% at the vehicle's station (W116); called by the st5dof and dt7dof solvers
% as a TorqueController
parameters.TargetSpeed = fcn_INTERNAL_planSpeed([vehicleState.X vehicleState.Y], speedPlan);
[totalTorque, controllerStates, controllerOutputs] = fcn_VD_controllerDriverSpeedProportional(vehicleState, ...
	controllerStates, parameters, deltaT, FigNum=-1);
end % Ends fcn_INTERNAL_speedFromPlan

%% fcn_INTERNAL_derivedNames
function derives = fcn_INTERNAL_derivedNames(brushVehicle)
% The brush-model values the solver made from the standard structure
% (fcn_VD_brushModelParameters), listed by name, so a reader sees what the
% upper rungs take that the lower rungs never look at.
derives = cellfun(@(name) sprintf('%s (from fcn_VD_brushModelParameters)', name), ...
	fieldnames(brushVehicle)', 'UniformOutput', false);
end % Ends fcn_INTERNAL_derivedNames
