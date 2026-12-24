%% script_compare_dt7dofWithControl_MATvsSIM
% This script compares the four-wheel model (dt7dof) following a path, with
% a friction estimator on each tire, in MATLAB and in Simulink:
%   mdl_VD_dt7dofModelWithSteeringControl  a steering controller, and a
%                                          fixed torque on the rear wheels
%   mdl_VD_dt7dofModelWithFullControl      a steering controller and a
%                                          speed controller
% Both models hold the shared steering actuator, off here;
% script_compare_dt7dofPathFollowing_MATvsSIM compares it off and on.
%
% The models add a small random noise to the speeds and accelerations the
% estimator reads (its size is a sampling time, vdParam.sampling_time_...,
% times a random number). Here both sampling times are 0, so there is no
% noise and the two estimates can be compared number by number.
%
% Every signal, the estimate included, must agree within
% fcn_VD_getTestTolerances('MATLABvsSimulink') at every time step. The
% script stops with an error if one does not.

% REVISION HISTORY:
%
% As: script_compare_dt7dofWithControl_MATvsSIM
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofWithControl_MATvsSIM
%   % * First write (W158), in place of the old plots-only
%   %   Archive/ComparisonScripts/script_compare_dt7dofModelWithFullControl_MATvsSIM
%   %   (Satya Prasad, 2021)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofWithControl_MATvsSIM
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The driver's gain is 0.05 rad/m (was 0.1), for the softer tires:
%   %   it settles with a steering actuator too (search in
%   %   fcn_VD_dt7dofPathFollowing)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofWithControl_MATvsSIM
%   % * The last step's acceleration is passed to the MATLAB model, not kept
%   %   in global variables (W135)
%   % * TEST case: lower limits, and time steps of 0.005 and 0.02 s (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofWithControl_MATvsSIM
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt7dofWithControl_MATvsSIM
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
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

% The cases: {name, the model, whether it has a speed controller}
cases = { ...
	'steering control',           'mdl_VD_dt7dofModelWithSteeringControl', false; ...
	'steering and speed control', 'mdl_VD_dt7dofModelWithFullControl',     true};

% Signals compared, and the names the models record them under
signalNames = {'Time','time'; 'States','States'; 'Pose','simulink_pose'; 'Delta','delta'; 'WheelTorque','out_wheel_torque'; ...
	'Alpha','alpha'; 'Kappa','kappa'; 'Fz','Fz'; 'Fx','Fx'; 'Fy','Fy'; 'FrictionEstimate','friction_coefficients_estimate'};
comparedSignals = signalNames(:,1);

%% DEMO case: dt7dof with controllers and a friction estimator, MATLAB vs Simulink
figNum = 10001;
titleString = sprintf('DEMO case: dt7dof with controllers and a friction estimator, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf;
tiledlayout(figHandle, size(cases,1), 2);

for ith_case = 1:size(cases,1)
	modelVariables = fcn_INTERNAL_variables;
	totalTime = 6; % s
	resultsSIM = fcn_INTERNAL_runSimulink(cases{ith_case,2}, modelVariables, totalTime, signalNames);
	resultsMAT = fcn_INTERNAL_runMATLAB(modelVariables, totalTime, cases{ith_case,3});
	resultsMAT.FrictionEstimate = fcn_INTERNAL_estimateFriction(resultsMAT, modelVariables.vehicle, modelVariables.friction_coefficient);

	% Every signal agrees, at every time step
	largestDifferenceVsTime = zeros(size(resultsMAT.Time));
	for ith_signal = 1:numel(comparedSignals)
		signalName = comparedSignals{ith_signal};
		assert(isequal(size(resultsMAT.(signalName)), size(resultsSIM.(signalName))), ...
			'%s: %s has a different size in MATLAB and Simulink', cases{ith_case,1}, signalName);
		signalDifference = abs(resultsMAT.(signalName) - resultsSIM.(signalName));
		if strcmp(signalName, 'FrictionEstimate')
			% Without a slip angle there is no moment to read, and the
			% estimate is NaN or not by rounding alone (angles of 1E-20):
			% compare where the slip angle is above 1E-9 rad
			hasSlip = abs(resultsMAT.Alpha) > 1E-9;
			assert(~any(isnan(signalDifference(hasSlip))), '%s: no friction estimate where there should be one', cases{ith_case,1});
			assert(nnz(hasSlip) > 0.5*numel(hasSlip));
			signalDifference(~hasSlip) = 0;
		else
			assert(~any(isnan(signalDifference), 'all'), '%s: %s has missing values', cases{ith_case,1}, signalName);
		end
		maxDifference = max(signalDifference, [], 'all');
		fprintf(1,'   %-24s %-16s: max difference MATLAB vs Simulink %.3e (largest value %.3g)\n', ...
			cases{ith_case,1}, signalName, maxDifference, max(abs(resultsMAT.(signalName)), [], 'all'));
		assert(maxDifference < tolerance, ...
			'%s, %s: MATLAB and Simulink differ by %.3e (tolerance %.1e)', ...
			cases{ith_case,1}, signalName, maxDifference, tolerance);
		largestDifferenceVsTime = max(largestDifferenceVsTime, max(signalDifference, [], 2));
	end

	% The vehicle must actually turn, and the front tires' estimate must
	% find the true friction (comparing two wrong numbers proves little)
	assert(max(abs(resultsMAT.Pose(:,2))) > 1);
	frontEstimate = resultsMAT.FrictionEstimate(:,1);
	assert(abs(median(frontEstimate, 'omitnan') - modelVariables.friction_coefficient(1)) < 0.01);
	if cases{ith_case,3}
		% The speed controller must have had work to do, and have done it
		assert(max(abs(resultsMAT.WheelTorque), [], 'all') > 50);
		assert(abs(resultsMAT.States(end,1) - modelVariables.desired_U) < 0.25*abs(resultsMAT.States(1,1) - modelVariables.desired_U));
	end

	% Plot: the front tire's estimate, and the largest difference of any signal
	estimateAxes = nexttile;
	hold(estimateAxes,'on'); grid(estimateAxes,'on');
	plot(estimateAxes, resultsMAT.Time, frontEstimate, 'k-', 'LineWidth', 4, 'DisplayName', 'MATLAB (RK4)');
	plot(estimateAxes, resultsSIM.Time, resultsSIM.FrictionEstimate(:,1), '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'DisplayName', 'Simulink (ode4)');
	ylim(estimateAxes, [0 1.2]);
	title(estimateAxes, [cases{ith_case,1} ': front tire''s friction estimate'], 'Interpreter','none');
	xlabel(estimateAxes, 'Time [s]'); ylabel(estimateAxes, 'Friction estimate [-]');
	legend(estimateAxes, 'Location','southeast');

	differenceAxes = nexttile;
	semilogy(differenceAxes, resultsMAT.Time, max(largestDifferenceVsTime, eps), 'k-');
	hold(differenceAxes,'on'); grid(differenceAxes,'on');
	yline(differenceAxes, tolerance, 'r-', 'Tolerance');
	title(differenceAxes, 'Largest difference of any signal', 'Interpreter','none');
	xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Difference [SI units]');
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: other limits and other time steps, in both tools (W135)
% The steering and torque limits come from the controller structure, and
% the time step from deltaT, in the models as in MATLAB
for ith_case = 1:size(cases,1)
	for thisStep = [0.005 0.02]
		modelVariables = fcn_INTERNAL_variables;
		modelVariables.deltaT = thisStep;
		modelVariables.controller.MaxSteeringAngle = 0.02; % rad
		modelVariables.controller.MaxDriveTorque = 30;     % N-m, one wheel
		resultsSIM = fcn_INTERNAL_runSimulink(cases{ith_case,2}, modelVariables, 3, signalNames);
		resultsMAT = fcn_INTERNAL_runMATLAB(modelVariables, 3, cases{ith_case,3});
		for signalName = ["Time" "States" "Pose" "Delta" "WheelTorque" "Alpha" "Kappa" "Fz" "Fx" "Fy"]
			assert(max(abs(resultsMAT.(signalName) - resultsSIM.(signalName)), [], 'all') < tolerance, '%s, step %g s: %s differs', cases{ith_case,1}, thisStep, signalName);
		end
		assert(max(resultsSIM.Delta, [], 'all') == 0.02);                     % the steering limit was reached
		if cases{ith_case,3}
			assert(max(resultsSIM.WheelTorque, [], 'all') == 30);             % and the torque limit
		end
	end
end

fprintf(1,'The controlled dt7dof models agree within %.1e.\n', tolerance);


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
function modelVariables = fcn_INTERNAL_variables()
% A 1600 kg car on the saved path, a look-ahead steering controller, a
% friction estimator on each tire, and a speed controller. The car starts
% 0.5 m/s below the speed asked for, so the speed controller has work to do
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

loadedTraversal = load('reference_traversal.mat','reference_traversal');
referenceTraversal = loadedTraversal.reference_traversal;
inputTrajectory = [referenceTraversal.X, referenceTraversal.Y, referenceTraversal.Yaw, referenceTraversal.Station];

vdParam.fieldsTrajectory = struct('east',1,'north',2,'yaw',3,'station',4);
vdParam.searchDistance = 4; % m
vdParam.trajectorySize = size(inputTrajectory);
vdParam.sampling_time_gps = 0; % s: no noise
vdParam.sampling_time_imu = 0; % s: no noise
vdParam.longitudinalTransfer = 1;
vdParam.lateralTransfer = 1;

modelVariables = struct;
modelVariables.vehicle = vehicle;
% The speed controller (a discrete PID on the rear wheels' torque): its
% gains (Claude's choice, 2026-12-17: they hold 25 m/s within 1 m/s here)
modelVariables.controller = struct('look_ahead_distance', 20, 'steering_Pgain', 0.05, ...
	'velocity_Pgain', 200, 'velocity_Igain', 0, 'velocity_Dgain', 0, 'velocity_Ngain', 100);
modelVariables.desired_U = 25; % m/s
modelVariables.inputTrajectory = inputTrajectory;
modelVariables.reference_traversal = referenceTraversal; % the same path, for the MATLAB twin
modelVariables.vdParam = vdParam;
startSpeed = 24.5; % m/s
modelVariables.initial = struct('longitudinalSpeed', startSpeed, 'wheelSpeeds', startSpeed*ones(1,4)/vehicle.Re, ...
	'east', 0, 'north', 0, 'heading', 0);
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9, 0.9, 0.9];
modelVariables.wheel_torque = [0, 5, 5, 0]; % N-m, FL RL RR FR: used without the speed controller
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_variables

%% fcn_INTERNAL_runSimulink
function resultsSIM = fcn_INTERNAL_runSimulink(modelName, modelVariables, totalTime, signalNames)
% Runs a model with every variable passed by setVariable (nothing from the
% base workspace), and collects its signals. signalNames: two columns, the
% name used here and the name the model records it under.
fcn_VD_reloadIfStale(modelName); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput(modelName);
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, modelVariables.(variableNames{ith_variable}));
end
simulationInput = simulationInput.setModelParameter('StopTime', num2str(totalTime, 17));
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
for ith_signal = 1:size(signalNames,1)
	resultsSIM.(signalNames{ith_signal,1}) = simulationOutput.get(signalNames{ith_signal,2});
end
% A signal that never changes is recorded once: repeat it for every time
for signalName = string(fieldnames(resultsSIM))'
	if size(resultsSIM.(signalName),1) == 1
		resultsSIM.(signalName) = repmat(resultsSIM.(signalName), numel(resultsSIM.Time), 1);
	end
end
end % Ends fcn_INTERNAL_runSimulink

%% fcn_INTERNAL_estimateFriction
function frictionEstimate = fcn_INTERNAL_estimateFriction(results, vehicle, frictionCoefficient)
% The friction estimator's MATLAB twin, at every time step: the brush
% tire's aligning moment, then the friction read back from it
frictionEstimate = nan(size(results.Alpha));
for ith_time = 1:numel(results.Time)
	slipAngle = results.Alpha(ith_time,:)';
	wheelSlip = results.Kappa(ith_time,:)';
	normalForce = results.Fz(ith_time,:)';
	aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngle, normalForce, frictionCoefficient(:), vehicle, wheelSlip);
	frictionEstimate(ith_time,:) = fcn_VD_tireBrushFrictionFromMoment(slipAngle, normalForce, aligningMoment, wheelSlip, vehicle, FigNum=-1)';
end
end % Ends fcn_INTERNAL_estimateFriction

%% fcn_INTERNAL_runMATLAB
function resultsMAT = fcn_INTERNAL_runMATLAB(modelVariables, totalTime, flagSpeedControl)
% The MATLAB twin of both controlled models: a for loop over time; the
% controllers set the steering and, with flagSpeedControl, the wheel
% torques at each step, then one Runge-Kutta step (D103). Returns the same
% fields as fcn_INTERNAL_runSimulink, except the friction estimate.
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
resultsMAT = struct('Time', simulationTimes, 'Pose', nan(N_timeSteps,3), 'States', nan(N_timeSteps,9), 'Delta', nan(N_timeSteps,4), 'WheelTorque', nan(N_timeSteps,4), ...
	'Alpha', nan(N_timeSteps,4), 'Kappa', nan(N_timeSteps,4), 'Fz', nan(N_timeSteps,4), ...
	'Fx', nan(N_timeSteps,4), 'Fy', nan(N_timeSteps,4));

% The accelerations [ax; ay] of the step before set the load transfer; none
% yet at the start
previousAcceleration = [0; 0];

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

	if flagSpeedControl
		wheelTorque = fcn_VD_dt7dofVelocityController(U, modelVariables.desired_U, controller);
	end
	resultsMAT.WheelTorque(ith_time,:) = wheelTorque';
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
		normalForce = fcn_VD_wheelsNormalForces([0;0],vehicle,roadProperties,typeOfTransfer);
	else
		normalForce = fcn_VD_wheelsNormalForces(resultsMAT.States(ith_time-1,8:9)',vehicle,roadProperties,typeOfTransfer);
	end
	resultsMAT.Fz(ith_time,:) = normalForce';

	% Tire forces at time t
	tireForce = fcn_VD_tireBrushForces(slipAngle,wheelSlip,normalForce,frictionCoefficient,vehicle);
	resultsMAT.Fx(ith_time,:) = tireForce(:,1)';
	resultsMAT.Fy(ith_time,:) = tireForce(:,2)';
end
end % Ends fcn_INTERNAL_runMATLAB
