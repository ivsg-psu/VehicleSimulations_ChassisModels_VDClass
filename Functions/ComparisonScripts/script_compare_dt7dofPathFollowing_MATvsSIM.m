%% script_compare_dt7dofPathFollowing_MATvsSIM
% This script compares the 7-DOF double-track (four-wheel) model with
% brush tires CLOSED LOOP, in MATLAB and in Simulink. A look-ahead
% steering controller follows a saved reference path (reference_traversal)
% at 25 m/s, with lateral and longitudinal load transfer.
%   MATLAB:   a for loop over time; at each step the controller
%             (fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal, then
%             fcn_VD_dt7dofLookAheadLatController) sets the steering, and
%             fcn_VD_simulateRungeKutta takes one step of
%             fcn_VD_dt7dofModelForController
%   Simulink: mdl_VD_dt7dofModelPathFollowing, staged with
%             Simulink.SimulationInput so nothing is read from the base
%             workspace
% Both use classic Runge-Kutta (RK4 / ode4) at the same fixed step, so the
% pose, every state, slip and force must agree within
% fcn_VD_getTestTolerances('MATLABvsSimulink') at every time step. The
% script stops with an error if they do not.

% REVISION HISTORY:
%
% As: script_compare_dt7dofPathFollowing_MATvsSIM
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * First write (W066 step 3), from the MATLAB loop of
%   %   script_test_dt7dofModelWithSteeringControl and the settings of
%   %   script_test_dt7dofModelPathFollowing (Satya Prasad, 2021), without
%   %   the friction estimation (it adds random noise).
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofPathFollowing_MATvsSIM
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3); a
%   %   TEMPORARY reorder around the Simulink run until the model is
%   %   rewired (stage 5, D225)
%   % * The MATLAB twin clears the look-ahead controller's remembered
%   %   steering angle before it starts (a run after
%   %   script_test_fcn_VD_dt7dofLookAheadLatController started at 30 deg)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Prepare the workspace
close all; % close all the plots

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');

% Signals compared, as named in the results of both versions
comparedSignals = {'Pose','States','Alpha','Kappa','Fz','Fx','Fy'};

%% DEMO case: path following at 25 m/s, MATLAB vs Simulink
figNum = 10001;
titleString = sprintf('DEMO case: dt7dof closed loop (path following), MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_pathFollowingVariables;
totalTime = 6; % s
resultsSIM = fcn_INTERNAL_pathFollowingSimulink(modelVariables, totalTime);
resultsMAT = fcn_INTERNAL_pathFollowingMATLAB(modelVariables, totalTime);

% Same number of samples
assert(isequal(size(resultsMAT.Pose), size(resultsSIM.Pose)));

% Every signal agrees, at every time step
largestDifferenceVsTime = zeros(size(resultsMAT.Time));
for ith_signal = 1:numel(comparedSignals)
	signalName = comparedSignals{ith_signal};
	assert(isequal(size(resultsMAT.(signalName)), size(resultsSIM.(signalName))), ...
		'%s has a different size in MATLAB and Simulink', signalName);
	signalDifference = abs(resultsMAT.(signalName) - resultsSIM.(signalName));
	maxDifference = max(signalDifference, [], 'all');
	fprintf(1,'   %-6s: max difference MATLAB vs Simulink %.3e (largest value %.3g)\n', ...
		signalName, maxDifference, max(abs(resultsMAT.(signalName)), [], 'all'));
	assert(maxDifference < tolerance, '%s: MATLAB and Simulink differ by %.3e (tolerance %.1e)', ...
		signalName, maxDifference, tolerance);
	largestDifferenceVsTime = max(largestDifferenceVsTime, max(signalDifference, [], 2));
end

% The vehicle must actually turn (comparing two straight lines proves little)
assert(max(abs(resultsMAT.Pose(:,2))) > 1);

% Plot: the reference and the two paths, and the largest difference of any signal
figHandle = figure(figNum); clf;
tiledlayout(figHandle, 1, 2);
pathAxes = nexttile;
hold(pathAxes,'on'); grid(pathAxes,'on');
plot(pathAxes, modelVariables.inputTrajectory(:,1), modelVariables.inputTrajectory(:,2), 'k--', 'DisplayName', 'reference path');
plot(pathAxes, resultsMAT.Pose(:,1), resultsMAT.Pose(:,2), '-', 'LineWidth', 1.5, 'DisplayName', 'MATLAB (RK4)');
plot(pathAxes, resultsSIM.Pose(:,1), resultsSIM.Pose(:,2), ':', 'LineWidth', 2.5, 'DisplayName', 'Simulink (ode4)');
xlim(pathAxes, [0 max(resultsMAT.Pose(:,1))]);
xlabel(pathAxes, 'East [m]'); ylabel(pathAxes, 'North [m]');
legend(pathAxes, 'Location','best');
title(pathAxes, 'Path following at 25 m/s');

differenceAxes = nexttile;
semilogy(differenceAxes, resultsMAT.Time, max(largestDifferenceVsTime, eps), '-');
hold(differenceAxes,'on'); grid(differenceAxes,'on');
yline(differenceAxes, tolerance, 'r--', 'Tolerance');
title(differenceAxes, 'Largest difference of any signal, MATLAB - Simulink', 'Interpreter','none');
xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Difference [SI units]');
sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

fprintf(1,'The dt7dof closed loop agrees within %.1e.\n', tolerance);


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

%% fcn_INTERNAL_pathFollowingVariables
function modelVariables = fcn_INTERNAL_pathFollowingVariables
% The settings of the 2021 path-following test: a 1600 kg car at 25 m/s,
% a look-ahead controller (20 m, gain 0.1), 5 N-m on each rear wheel,
% friction 0.9, lateral and longitudinal load transfer
vehicle.m   = 1600; % mass (kg)
vehicle.Izz = 2500; % mass moment of inertia (kg m^2)
vehicle.Iw  = 1.2;  % mass moment of inertia of a wheel (kg m^2)
vehicle.Re  = 0.32; % effective radius of a wheel (m)
vehicle.a   = 1.3;  % length from front axle to CG (m)
vehicle.L   = 2.6;  % wheelbase (m)
vehicle.b   = 1.3;  % length from rear axle to CG (m)
vehicle.d   = 1.5;  % track width (m)
vehicle.h_cg = 0.42; % height of the cg (m)
vehicle.Ca  = [95000; 110000; 110000; 95000]; % wheel cornering stiffnesses, [FL; RL; RR; FR] (README C5)
vehicle.Cx  = [65000; 65000; 65000; 65000];   % longitudinal stiffnesses
vehicle.contact_patch_length = 0.15; % m
vehicle.friction_ratio = 1;

controller.look_ahead_distance = 20; % m
controller.steering_Pgain = 0.1;     % P gain for steering control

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
end % Ends fcn_INTERNAL_pathFollowingVariables

%% fcn_INTERNAL_pathFollowingSimulink
function resultsSIM = fcn_INTERNAL_pathFollowingSimulink(modelVariables, totalTime)
% Runs mdl_VD_dt7dofModelPathFollowing with every variable passed by
% setVariable (nothing from the base workspace), and collects its signals.
% TEMPORARY (W018 stages 3 to 5, D226): modelVariables lists the wheels in
% README C5's order FL RL RR FR, but the model's wiring still lists them
% FL FR RL RR until Sean rewires it (D225); so the per-wheel inputs go in
% the model's order and its per-wheel outputs come back in C5's order.
% Remove when mdl_VD_dt7dofModelPathFollowing is rewired (stage 5).
c5ToModel = [1 4 2 3];
modelToC5 = [1 3 4 2];
for fieldName = ["Iw" "Re" "Ca" "Cx" "contact_patch_length"]
	if 4==numel(modelVariables.vehicle.(fieldName))
		modelVariables.vehicle.(fieldName) = modelVariables.vehicle.(fieldName)(c5ToModel);
	end
end
modelVariables.initial.wheelSpeeds = modelVariables.initial.wheelSpeeds(c5ToModel);
modelVariables.friction_coefficient = modelVariables.friction_coefficient(c5ToModel);
modelVariables.wheel_torque = modelVariables.wheel_torque(c5ToModel);
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofModelPathFollowing');
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, modelVariables.(variableNames{ith_variable}));
end
simulationInput = simulationInput.setModelParameter('StopTime', num2str(totalTime, 17));
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
resultsSIM = struct('Time', simulationOutput.get('time'), 'Pose', simulationOutput.get('simulink_pose'), ...
	'States', simulationOutput.get('States'), 'Alpha', simulationOutput.get('alpha'), ...
	'Kappa', simulationOutput.get('kappa'), 'Fz', simulationOutput.get('Fz'), ...
	'Fx', simulationOutput.get('Fx'), 'Fy', simulationOutput.get('Fy'));
% TEMPORARY (W018, see above): the per-wheel outputs back in C5's order
resultsSIM.States(:,4:7) = resultsSIM.States(:,3 + modelToC5);
for perWheelSignal = ["Alpha" "Kappa" "Fz" "Fx" "Fy"]
	resultsSIM.(perWheelSignal) = resultsSIM.(perWheelSignal)(:,modelToC5);
end
end % Ends fcn_INTERNAL_pathFollowingSimulink

%% fcn_INTERNAL_pathFollowingMATLAB
function resultsMAT = fcn_INTERNAL_pathFollowingMATLAB(modelVariables, totalTime)
% The MATLAB twin of mdl_VD_dt7dofModelPathFollowing: a for loop over time;
% the controller sets the steering at each step, then one Runge-Kutta step
% (D103). Returns the same fields as fcn_INTERNAL_pathFollowingSimulink.
% The controller remembers its last steering angle (a persistent
% variable): start it fresh, so an earlier run cannot change this one
clear fcn_VD_dt7dofLookAheadLatController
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
resultsMAT = struct('Time', simulationTimes, 'Pose', nan(N_timeSteps,3), 'States', nan(N_timeSteps,9), ...
	'Alpha', nan(N_timeSteps,4), 'Kappa', nan(N_timeSteps,4), 'Fz', nan(N_timeSteps,4), ...
	'Fx', nan(N_timeSteps,4), 'Fy', nan(N_timeSteps,4));

% fcn_VD_dt7dofModelForController keeps the accelerations of the last step
% in these globals (they set the load transfer of the next step)
global flag_update global_acceleration %#ok<GVMIS>
global_acceleration = zeros(7,1);

initial = modelVariables.initial;
states = [initial.longitudinalSpeed; 0; 0; initial.wheelSpeeds(:); initial.east; initial.north; initial.heading];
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

	% Slips at time t
	slipAngle = fcn_VD_dt7dofSlipAngles(U,V,r,steeringAngle,vehicle);
	wheelSlip = fcn_VD_dt7dofWheelSlips(U,V,r,omega,steeringAngle,vehicle);
	resultsMAT.Alpha(ith_time,:) = slipAngle';
	resultsMAT.Kappa(ith_time,:) = wheelSlip';

	% One Runge-Kutta step, from t to t+deltaT. FigNum=-1 skips the
	% solver's input checks, which would call the model once more and so
	% change the global acceleration memory.
	flag_update = true; % set to true before every Runge-Kutta step
	stepStates = fcn_VD_simulateRungeKutta(@(t,y,~) fcn_VD_dt7dofModelForController(t,y, ...
		steeringAngle,wheelTorque,vehicle,roadProperties,frictionCoefficient,typeOfTransfer), ...
		states,[t; t+deltaT],FigNum=-1);
	states = stepStates(end,:)';
	resultsMAT.States(ith_time,8:9) = global_acceleration(1:2)';

	% Normal forces at time t, from the accelerations of the step before
	% (as the Simulink model does)
	if 1==ith_time
		normalForce = fcn_VD_dt7dofNormalForces([0;0],vehicle,roadProperties,typeOfTransfer);
	else
		normalForce = fcn_VD_dt7dofNormalForces(resultsMAT.States(ith_time-1,8:9)',vehicle,roadProperties,typeOfTransfer);
	end
	resultsMAT.Fz(ith_time,:) = normalForce';

	% Tire forces at time t
	tireForce = fcn_VD_dt7dofTireForcesBrush(slipAngle,wheelSlip,normalForce,frictionCoefficient,vehicle);
	resultsMAT.Fx(ith_time,:) = tireForce(:,1)';
	resultsMAT.Fy(ith_time,:) = tireForce(:,2)';
end
end % Ends fcn_INTERNAL_pathFollowingMATLAB
