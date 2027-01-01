function results = fcn_VD_dt7dofPathFollowing(toolName, totalTime, options)
%% fcn_VD_dt7dofPathFollowing
% Drives a four-wheel car (dt7dof) along a saved path, in MATLAB or in
% Simulink, with the same settings and the same signals back, so that the
% two can be compared. The driver steers in proportion to the path error
% 20 m ahead (fcn_VD_dt7dofLookAheadLatController). A steering actuator can
% be put between the driver and the tires.
%
%   "MATLAB":   a for loop; each step sets the steering, then takes one
%               Runge-Kutta step of fcn_VD_dt7dofModelForController
%   "Simulink": mdl_VD_dt7dofModelPathFollowing, given every variable
%               directly (nothing is read from the base workspace)
%
% FORMAT:
%
%      results = fcn_VD_dt7dofPathFollowing(toolName, totalTime, ...
%          (SteeringSubsystem=...), (Controller=...), (DeltaT=...), (FigNum=...))
%
% INPUTS:
%
%      toolName: "MATLAB" or "Simulink".
%
%      totalTime: how long to drive, in s.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      SteeringSubsystem: [] (default: the driver's angle goes straight to
%      the front wheels), or a structure with fields Function and
%      Parameters, as in fcn_VD_dt7dofRK4.
%
%      Controller: a structure whose fields replace those of the driver:
%      look_ahead_distance (m, 20), steering_Pgain (rad/m, 0.05),
%      MaxSteeringAngle (rad, 30 degrees). Default struct (no change).
%
%      DeltaT: the time step, in s. Default 0.01.
%
%      FigNum: a figure number to plot the path driven. If -1, skips input
%      checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      results: a structure of N x n histories, wheels in the order
%      [FL RL RR FR] (README C5):
%          Time (s), Pose [X Y yaw] (m, m, rad)
%          States [U V r omega(1:4) ax ay]
%          SteeringCommanded: the driver's angle (rad)
%          Delta: the wheels' angles (rad)
%          Alpha, Kappa: slip angles and wheel slips
%          Fz, Fx, Fy: tire forces (N)
%          ReferencePath: the path to follow, [X Y] (m)
%
% DEPENDENCIES:
%
%      fcn_VD_dt7dofLookAheadLatController
%      fcn_VD_dt7dofModelForController
%      fcn_VD_simulateRungeKutta
%      fcn_VD_steeringActuatorForSimulink
%      mdl_VD_dt7dofModelPathFollowing.slx, Data/reference_traversal.mat
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_dt7dofPathFollowing
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * First write (W146): moved here, unchanged, from inside
%   %   script_compare_dt7dofPathFollowing_MATvsSIM, so the demo
%   %   script_demo_VD_rk4VsSimulink runs the same code
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The driver's gain is 0.05 rad/m (was 0.1), for the softer tires:
%   %   it settles with a steering actuator too (see the settings below)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * "Simulink" runs at any DeltaT (W135); it took only 0.01 s
%   % * New option Controller: the driver's settings, limits included (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofPathFollowing
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	toolName (1,1) string
	totalTime (1,1) double {mustBePositive}
	options.SteeringSubsystem = []
	options.Controller (1,1) struct = struct
	options.DeltaT (1,1) double {mustBePositive} = 0.01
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
	if ~any(toolName == ["MATLAB" "Simulink"])
		error('fcn_VD_dt7dofPathFollowing:toolName', 'toolName must be "MATLAB" or "Simulink".');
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
modelVariables = fcn_INTERNAL_variables;
modelVariables.deltaT = options.DeltaT;
for controllerField = string(fieldnames(options.Controller))'
	modelVariables.controller.(controllerField) = options.Controller.(controllerField);
end
if toolName == "Simulink"
	results = fcn_INTERNAL_runSimulink(modelVariables, totalTime, options.SteeringSubsystem);
else
	results = fcn_INTERNAL_runMATLAB(modelVariables, totalTime, options.SteeringSubsystem);
end
results.ReferencePath = [modelVariables.reference_traversal.X modelVariables.reference_traversal.Y];

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum); clf(figHandle);
	pathAxes = axes(figHandle);
	hold(pathAxes, 'on'); grid(pathAxes, 'on');
	plot(pathAxes, results.ReferencePath(:,1), results.ReferencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8, 'DisplayName', 'the path to follow');
	plot(pathAxes, results.Pose(:,1), results.Pose(:,2), 'k-', 'LineWidth', 2, 'DisplayName', sprintf('dt7dof in %s', toolName));
	xlim(pathAxes, [0 max(results.Pose(:,1))]);
	xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]');
	legend(pathAxes, 'Location', 'best');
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

%% fcn_INTERNAL_variables
function modelVariables = fcn_INTERNAL_variables
% The settings of the 2021 path-following test: a 1600 kg car at 25 m/s,
% a look-ahead controller (20 m, gain 0.05 rad/m), 5 N-m on each rear wheel,
% friction 0.9, lateral and longitudinal load transfer
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

% The gain was searched on 2026-12-23 (0.01 to 0.1, 14 s, path lengthened):
% without an actuator, with a first-order one (0.1 s) and with a 3 Hz one.
% From 0.08 up, the car swings ever wider with the 0.1 s actuator; below
% 0.04 it cuts the path by 0.9 m and more. At 0.05 it settles in all three
% and is at most 0.61 m off
controller.look_ahead_distance = 20; % m
controller.steering_Pgain = 0.05; % gain, rad of steering per m of path error (W154)

% The reference path, saved from the Path library
% (fcn_Path_convertPathToTraversalStructure)
loadedTraversal = load('reference_traversal.mat','reference_traversal');
reference_traversal = loadedTraversal.reference_traversal;
inputTrajectory = [reference_traversal.X, reference_traversal.Y, reference_traversal.Yaw, reference_traversal.Station];

vdParam.fieldsTrajectory.east = 1;
vdParam.fieldsTrajectory.north = 2;
vdParam.fieldsTrajectory.yaw = 3;
vdParam.fieldsTrajectory.station = 4;
vdParam.searchDistance = 4; % m
vdParam.trajectorySize = size(inputTrajectory);
vdParam.sampling_time_gps = 0.01; % s
vdParam.sampling_time_imu = 0.01; % s
vdParam.longitudinalTransfer = 1;
vdParam.lateralTransfer = 1;

initial.longitudinalSpeed = 25; % m/s
initial.wheelSpeeds = initial.longitudinalSpeed*ones(1,4)/vehicle.Re; % rad/s
initial.east    = 0;
initial.north   = 0;
initial.heading = 0; % rad

modelVariables = struct;
modelVariables.vehicle = vehicle;
modelVariables.controller = controller;
modelVariables.reference_traversal = reference_traversal;
modelVariables.inputTrajectory = inputTrajectory;
modelVariables.vdParam = vdParam;
modelVariables.initial = initial;
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9, 0.9, 0.9];
modelVariables.wheel_torque = [0, 5, 5, 0]; % N-m, [FL RL RR FR]: the rear wheels
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_variables

%% fcn_INTERNAL_runSimulink
function resultsSIM = fcn_INTERNAL_runSimulink(modelVariables, totalTime, steeringSubsystem)
% Runs mdl_VD_dt7dofModelPathFollowing with every variable passed by
% setVariable (nothing from the base workspace), and collects its signals.
% The model lists its wheels in README C5's order FL RL RR FR, like
% modelVariables (W018 stage 5, D231).
fcn_VD_reloadIfStale('mdl_VD_dt7dofModelPathFollowing'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofModelPathFollowing');
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, modelVariables.(variableNames{ith_variable}));
end
% The steering actuator replaces the "off" one kept in the model's workspace
simulationInput = simulationInput.setVariable('steeringActuator', ...
	fcn_VD_steeringActuatorForSimulink(steeringSubsystem, modelVariables.deltaT), 'Workspace', 'mdl_VD_dt7dofModelPathFollowing');
simulationInput = simulationInput.setModelParameter('StopTime', num2str(totalTime, 17));
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
resultsSIM = struct('Time', simulationOutput.get('time'), 'Pose', simulationOutput.get('simulink_pose'), ...
	'Delta', simulationOutput.get('delta'), 'SteeringCommanded', simulationOutput.get('steeringCommanded'), ...
	'States', simulationOutput.get('States'), 'Alpha', simulationOutput.get('alpha'), ...
	'Kappa', simulationOutput.get('kappa'), 'Fz', simulationOutput.get('Fz'), ...
	'Fx', simulationOutput.get('Fx'), 'Fy', simulationOutput.get('Fy'));
end % Ends fcn_INTERNAL_runSimulink

%% fcn_INTERNAL_runMATLAB
function resultsMAT = fcn_INTERNAL_runMATLAB(modelVariables, totalTime, steeringSubsystem)
% The MATLAB twin of mdl_VD_dt7dofModelPathFollowing: a for loop over time;
% the controller sets the steering at each step, the actuator (if any)
% turns it into the wheels' angle, then one Runge-Kutta step (D103).
% Returns the same fields as fcn_INTERNAL_runSimulink.
vehicle = modelVariables.vehicle;
controller = modelVariables.controller;
referenceTraversal = modelVariables.reference_traversal;
roadProperties = modelVariables.road_properties;
frictionCoefficient = modelVariables.friction_coefficient(:);
wheelTorque = modelVariables.wheel_torque(:);
deltaT = modelVariables.deltaT;
typeOfTransfer = 'both';

simulationTimes = (0:deltaT:totalTime)';
N_timeSteps = length(simulationTimes);
resultsMAT = struct('Time', simulationTimes, 'Pose', nan(N_timeSteps,3), 'States', nan(N_timeSteps,9), 'Delta', nan(N_timeSteps,4), 'SteeringCommanded', nan(N_timeSteps,1), ...
	'Alpha', nan(N_timeSteps,4), 'Kappa', nan(N_timeSteps,4), 'Fz', nan(N_timeSteps,4), ...
	'Fx', nan(N_timeSteps,4), 'Fy', nan(N_timeSteps,4));

% The accelerations [ax; ay] of the step before set the load transfer; none
% yet at the start
previousAcceleration = [0; 0];

initial = modelVariables.initial;
states = [initial.longitudinalSpeed; 0; 0; initial.wheelSpeeds(:); initial.east; initial.north; initial.heading];
actuatorStates = []; % none yet: the actuator starts as its Parameters say
for ith_time = 1:N_timeSteps
	t = simulationTimes(ith_time);
	U = states(1); V = states(2); r = states(3); omega = states(4:7);
	resultsMAT.States(ith_time,1:7) = states(1:7)';
	resultsMAT.Pose(ith_time,:) = states(8:10)';

	% The controller: steer toward the point on the path a look-ahead
	% distance ahead
	pose = states(8:10);
	targetLookAheadPose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose, referenceTraversal, controller);
	steeringAngle = fcn_VD_dt7dofLookAheadLatController(pose, targetLookAheadPose, controller);
	resultsMAT.SteeringCommanded(ith_time,1) = steeringAngle(1);

	% The steering actuator moves the front wheels (FL and FR)
	if ~isempty(steeringSubsystem)
		[frontAngle, actuatorStates] = feval(steeringSubsystem.Function, steeringAngle(1), actuatorStates, ...
			steeringSubsystem.Parameters, deltaT, 'FigNum', -1);
		steeringAngle([1 4]) = frontAngle;
	end
	resultsMAT.Delta(ith_time,:) = steeringAngle';

	% Slips at time t
	slipAngle = fcn_VD_wheelsSlipAngles(U,V,r,steeringAngle,vehicle);
	wheelSlip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steeringAngle,vehicle);
	resultsMAT.Alpha(ith_time,:) = slipAngle';
	resultsMAT.Kappa(ith_time,:) = wheelSlip';

	% One Runge-Kutta step, from t to t+deltaT
	modelRates = @(t,y,~) fcn_VD_dt7dofModelForController(t,y, ...
		steeringAngle,wheelTorque,vehicle,roadProperties,frictionCoefficient,typeOfTransfer,previousAcceleration);
	stepStates = fcn_VD_simulateRungeKutta(modelRates, states, [t; t+deltaT], FigNum=-1);
	[~, acceleration] = modelRates(t, states); % at the step's start
	states = stepStates(end,:)';
	resultsMAT.States(ith_time,8:9) = acceleration(1:2)';
	previousAcceleration = acceleration(1:2);

	% Normal forces at time t, from the accelerations of the step before
	% (as the Simulink model does)
	if 1==ith_time
		normalForce = fcn_VD_wheelsNormalForces([0;0],vehicle,roadProperties,typeOfTransfer, NumberOfWheels=4);
	else
		normalForce = fcn_VD_wheelsNormalForces(resultsMAT.States(ith_time-1,8:9)',vehicle,roadProperties,typeOfTransfer, NumberOfWheels=4);
	end
	resultsMAT.Fz(ith_time,:) = normalForce';

	% Tire forces at time t
	tireForce = fcn_VD_tireBrushForces(slipAngle,wheelSlip,normalForce,frictionCoefficient,vehicle);
	resultsMAT.Fx(ith_time,:) = tireForce(:,1)';
	resultsMAT.Fy(ith_time,:) = tireForce(:,2)';
end
end % Ends fcn_INTERNAL_runMATLAB
