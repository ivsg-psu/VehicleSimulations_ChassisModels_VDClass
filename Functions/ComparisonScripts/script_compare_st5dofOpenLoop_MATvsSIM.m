%% script_compare_st5dofOpenLoop_MATvsSIM
% This script compares the 5-DOF single-track (bicycle) model with brush
% tires in MATLAB (fcn_VD_st5dofModel, stepped by fcn_VD_simulateRungeKutta
% one time step per call inside a for loop) with its Simulink twin
% (mdl_VD_st5dofModel, run by fcn_VD_st5dofSimulink), open loop: one
% period of sine steering at 25 m/s, with and without longitudinal load
% transfer. Both use classic Runge-Kutta (RK4 / ode4) at the same fixed
% step, so every state, slip, force and moment must agree within
% fcn_VD_getTestTolerances('MATLABvsSimulink') at every time step. The
% script stops with an error if they do not.

% REVISION HISTORY:
%
% As: script_compare_st5dofOpenLoop_MATvsSIM
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st5dofOpenLoop_MATvsSIM
%   % * First write (W066), from ToAddFromOld/script_compare_st5dofModel_MATvsSIM
%   %   (Satya Prasad, 2021): current function names, Simulink run from
%   %   inside a function (fcn_VD_st5dofSimulink), and asserts in place of
%   %   the retired fcn_VD_plotCompare... plots.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st5dofOpenLoop_MATvsSIM
%   % * B007 fixed in the Simulink models (W067): the aligning moment Mz
%   %   is compared like every other signal again, for both slip signs.
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st5dofOpenLoop_MATvsSIM
%   % * The aligning moment gets the wheel slip too (W141)

% TO-DO:
%
% (none)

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

% The two cases: {name, vdParam.longitudinalTransfer}
loadTransferCases = { ...
	'no load transfer',           0; ...
	'longitudinal load transfer', 1};

% Signals compared, as named in the results of both versions
comparedSignals = {'States','Pose','Alpha','Kappa','Fz','Fx','Fy','Mz'};

%% DEMO case: sine steer, with and without load transfer
figNum = 10001;
titleString = sprintf('DEMO case: st5dof open loop, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf;
tiledlayout(figHandle, size(loadTransferCases,1), 2);

for ith_case = 1:size(loadTransferCases,1)
	modelVariables = fcn_INTERNAL_sineSteerVariables(loadTransferCases{ith_case,2});
	totalTime = 1.5*modelVariables.Period;

	resultsSIM = fcn_VD_st5dofSimulink(modelVariables, totalTime, FigNum=-1);
	resultsMAT = fcn_INTERNAL_st5dofMATLAB(modelVariables, totalTime);

	% Same times, same number of samples
	assert(isequal(size(resultsMAT.Time), size(resultsSIM.Time)));
	assert(max(abs(resultsMAT.Time - resultsSIM.Time)) < tolerance);

	% Every signal agrees, at every time step
	largestDifferenceVsTime = zeros(size(resultsMAT.Time));
	for ith_signal = 1:numel(comparedSignals)
		signalName = comparedSignals{ith_signal};
		assert(isequal(size(resultsMAT.(signalName)), size(resultsSIM.(signalName))), ...
			'%s: %s has a different size in MATLAB and Simulink', loadTransferCases{ith_case,1}, signalName);
		signalDifference = abs(resultsMAT.(signalName) - resultsSIM.(signalName));
		maxDifference = max(signalDifference, [], 'all');
		fprintf(1,'   %-26s %-6s: max difference MATLAB vs Simulink %.3e (largest value %.3g)\n', ...
			loadTransferCases{ith_case,1}, signalName, maxDifference, max(abs(resultsMAT.(signalName)), [], 'all'));
		assert(maxDifference < tolerance, ...
			'%s, %s: MATLAB and Simulink differ by %.3e (tolerance %.1e)', ...
			loadTransferCases{ith_case,1}, signalName, maxDifference, tolerance);
		largestDifferenceVsTime = max(largestDifferenceVsTime, max(signalDifference, [], 2));
	end

	% Both slip signs must occur, so that Mz is checked on both sides (B007)
	assert(any(resultsMAT.Alpha(:) > 0) && any(resultsMAT.Alpha(:) < 0));

	% The vehicle must actually turn (comparing two straight lines proves little)
	assert(max(abs(resultsMAT.Pose(:,2))) > 1);

	% Plot: the two paths, and the largest difference of any signal
	pathAxes = nexttile;
	hold(pathAxes,'on'); grid(pathAxes,'on');
	plot(pathAxes, resultsMAT.Pose(:,1), resultsMAT.Pose(:,2), '-', 'LineWidth', 1.5, 'DisplayName', 'MATLAB (RK4)');
	plot(pathAxes, resultsSIM.Pose(:,1), resultsSIM.Pose(:,2), ':', 'LineWidth', 2.5, 'DisplayName', 'Simulink (ode4)');
	title(pathAxes, loadTransferCases{ith_case,1}, 'Interpreter','none');
	xlabel(pathAxes, 'East [m]'); ylabel(pathAxes, 'North [m]');
	legend(pathAxes, 'Location','best');

	differenceAxes = nexttile;
	semilogy(differenceAxes, resultsMAT.Time, max(largestDifferenceVsTime, eps), '-');
	hold(differenceAxes,'on'); grid(differenceAxes,'on');
	yline(differenceAxes, tolerance, 'r--', 'Tolerance');
	title(differenceAxes, 'Largest difference of any signal, MATLAB - Simulink', 'Interpreter','none');
	xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Difference [SI units]');
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

fprintf(1,'All st5dof open-loop cases agree within %.1e.\n', tolerance);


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

%% fcn_INTERNAL_sineSteerVariables
function modelVariables = fcn_INTERNAL_sineSteerVariables(longitudinalTransfer)
% The settings of the 2021 comparison: a 1600 kg car at 25 m/s, one period
% (3 s) of 2-degree sine steering, 5 N-m on the rear wheels
vehicle.m   = 1600; % mass (kg)
vehicle.Izz = 2500; % mass moment of inertia (kg m^2)
vehicle.Iw  = 1.2;  % mass moment of inertia of a wheel (kg m^2)
vehicle.Re  = 0.32; % effective radius of a wheel (m)
vehicle.a   = 1.3;  % length from front axle to CG (m)
vehicle.L   = 2.6;  % wheelbase (m)
vehicle.b   = 1.3;  % length from rear axle to CG (m)
vehicle.d   = 1.5;  % track width (m)
vehicle.h_cg = 0.42; % height of the cg (m)
vehicle.Ca  = 2*[95000; 110000]; % wheel cornering stiffnesses
vehicle.Cx  = 2*[65000; 65000];  % longitudinal stiffnesses
vehicle.contact_patch_length = 0.15; % m
vehicle.friction_ratio = 1; % no units (used by the MATLAB aligning moment)

initial.longitudinalSpeed = 25; % m/s
initial.wheelSpeeds = initial.longitudinalSpeed*ones(1,2)/vehicle.Re; % rad/s
initial.east    = 0;
initial.north   = 0;
initial.heading = 0; % rad

modelVariables = struct;
modelVariables.vehicle = vehicle;
modelVariables.initial = initial;
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9];
modelVariables.vdParam = struct('longitudinalTransfer', longitudinalTransfer);
modelVariables.steering_amplitude = 2*pi/180; % rad
modelVariables.Period = 3; % s
modelVariables.wheel_torque = [0, 5]; % N-m
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_sineSteerVariables

%% fcn_INTERNAL_st5dofMATLAB
function resultsMAT = fcn_INTERNAL_st5dofMATLAB(modelVariables, totalTime)
% The MATLAB twin of mdl_VD_st5dofModel: the same settings, a for loop over
% time, and one Runge-Kutta step per call (D103). Returns the same fields
% as fcn_VD_st5dofSimulink.
vehicle = modelVariables.vehicle;
roadProperties = modelVariables.road_properties;
frictionCoefficient = modelVariables.friction_coefficient(:);
wheelTorque = modelVariables.wheel_torque(:);
steeringAmplitude = modelVariables.steering_amplitude;
period = modelVariables.Period;
deltaT = modelVariables.deltaT;
if modelVariables.vdParam.longitudinalTransfer
	typeOfTransfer = 'longitudinal';
else
	typeOfTransfer = 'default';
end

simulationTimes = (0:deltaT:totalTime)';
N_timeSteps = length(simulationTimes);
resultsMAT = struct('Time', simulationTimes, 'States', nan(N_timeSteps,7), 'Pose', nan(N_timeSteps,3), ...
	'Alpha', nan(N_timeSteps,2), 'Kappa', nan(N_timeSteps,2), 'Fz', nan(N_timeSteps,2), ...
	'Fx', nan(N_timeSteps,2), 'Fy', nan(N_timeSteps,2), 'Mz', nan(N_timeSteps,2));

% fcn_VD_st5dofModel keeps the accelerations of the last step in these
% globals (they set the load transfer of the next step)
global flag_update global_acceleration %#ok<GVMIS>
global_acceleration = zeros(5,1);

initial = modelVariables.initial;
states = [initial.longitudinalSpeed; 0; 0; initial.wheelSpeeds(:); initial.east; initial.north; initial.heading];
for ith_time = 1:N_timeSteps
	t = simulationTimes(ith_time);
	U = states(1); V = states(2); r = states(3); omega = states(4:5);
	resultsMAT.States(ith_time,1:5) = states(1:5)';
	resultsMAT.Pose(ith_time,:) = states(6:8)';

	% Steering at time t: one period of sine, then straight wheels
	frontSteering = (1-1*(0<t-period))*steeringAmplitude*sin((2*pi/period)*t);
	steeringAngle = [frontSteering; 0];

	% Slips at time t
	slipAngle = fcn_VD_st5dofSlipAngles(U,V,r,steeringAngle,vehicle);
	wheelSlip = fcn_VD_st5dofWheelSlips(U,V,r,omega,steeringAngle,vehicle);
	resultsMAT.Alpha(ith_time,:) = slipAngle';
	resultsMAT.Kappa(ith_time,:) = wheelSlip';

	% Normal forces at time t, from the accelerations of the step before
	% (as the Simulink model does)
	if 1==ith_time
		normalForce = fcn_VD_st5dofNormalForces([0;0],vehicle,roadProperties,typeOfTransfer);
	else
		normalForce = fcn_VD_st5dofNormalForces(resultsMAT.States(ith_time-1,6:7)',vehicle,roadProperties,typeOfTransfer);
	end
	resultsMAT.Fz(ith_time,:) = normalForce';

	% Tire forces and aligning moments at time t
	tireForce = fcn_VD_st5dofTireForcesBrush(slipAngle,wheelSlip,normalForce,frictionCoefficient,vehicle);
	resultsMAT.Fx(ith_time,:) = tireForce(:,1)';
	resultsMAT.Fy(ith_time,:) = tireForce(:,2)';
	aligningMoment = fcn_VD_st5dofAligningMomentsBrush(slipAngle,normalForce,frictionCoefficient,vehicle,wheelSlip);
	resultsMAT.Mz(ith_time,:) = aligningMoment';

	% One Runge-Kutta step, from t to t+deltaT. FigNum=-1 skips the
	% solver's input checks, which would call the model once more and so
	% change the global acceleration memory.
	flag_update = true; % set to true before every Runge-Kutta step
	stepStates = fcn_VD_simulateRungeKutta(@(t,y,~) fcn_VD_st5dofModel(t,y, ...
		steeringAmplitude,period,wheelTorque,vehicle,roadProperties,frictionCoefficient,typeOfTransfer), ...
		states,[t; t+deltaT],FigNum=-1);
	states = stepStates(end,:)';
	resultsMAT.States(ith_time,6:7) = global_acceleration(1:2)';
end
end % Ends fcn_INTERNAL_st5dofMATLAB
