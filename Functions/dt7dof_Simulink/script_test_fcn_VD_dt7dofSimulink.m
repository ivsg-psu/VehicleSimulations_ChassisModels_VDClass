% script_test_fcn_VD_dt7dofSimulink.m
% tests fcn_VD_dt7dofSimulink.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofSimulink
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * First write (W066). The model's settings are those of
%   %   script_test_mdl_VD_dt7dofModel.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * TEST 20003: level for 50 m, then a 0.06 rad downgrade, looked up
%   %   along the road (W115)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * New case 20004: a steering actuator, against the MATLAB solver (SUB-Q003)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The rear tires are now RL and RR: the stiffnesses and the
%   %   torque were still in the old order FL FR RL RR (B018)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSimulink
%   % * TEST 20005 and 20006: inputs from a table (W135)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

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

%% DEMO case: one sine steer at 25 m/s, plotted
figNum = 10001;
titleString = sprintf('DEMO case: one sine steer at 25 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_sineSteerVariables();
totalTime = 1.5*modelVariables.Period;
simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, FigNum=figNum);

% One row per time step, 0 to totalTime
N_timeSteps = round(totalTime/modelVariables.deltaT) + 1;
assert(isequal(size(simulinkResults.Time), [N_timeSteps 1]));
assert(isequal(size(simulinkResults.States), [N_timeSteps 9]));
assert(isequal(size(simulinkResults.Pose), [N_timeSteps 3]));
assert(isequal(size(simulinkResults.Fy), [N_timeSteps 4]));
assert(abs(simulinkResults.Time(end) - totalTime) < 1E-9);

% The car starts at the given speed and moves forward and to the left
assert(abs(simulinkResults.States(1,1) - modelVariables.initial.longitudinalSpeed) < 1E-12);
assert(simulinkResults.Pose(end,1) > 100);
assert(simulinkResults.Pose(end,2) > 0);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: no steering, no torque: the car rolls straight on
figNum = 20001;
titleString = sprintf('TEST case: no steering, no torque: straight line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_sineSteerVariables();
modelVariables.steering_amplitude = 0;
modelVariables.wheel_torque = [0, 0, 0, 0];
simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, 2, FigNum=[]);
assert(max(abs(simulinkResults.Pose(:,2))) < 1E-9);  % no sideways motion
assert(max(abs(simulinkResults.States(:,2))) < 1E-9); % no lateral velocity

%% TEST case: the model uses the solver and time step of the comparisons
figNum = 20002;
titleString = sprintf('TEST case: ode4 at the given time step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_sineSteerVariables();
modelVariables.deltaT = 0.02;
simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, 1, FigNum=[]);
assert(max(abs(diff(simulinkResults.Time) - 0.02)) < 1E-12);
load_system('mdl_VD_dt7dofModel');
solverUsed = get_param('mdl_VD_dt7dofModel','Solver');
close_system('mdl_VD_dt7dofModel', 0);
assert(strcmp(solverUsed, fcn_VD_getTestTolerances('SimulinkSolver')));


%% TEST case: a grade that starts partway along the road (W115)
figNum = 20003;
titleString = sprintf('TEST case: level for 50 m, then a 0.06 rad downgrade');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The grade is looked up at the CG's station on GradeReferencePath, as in
% the MATLAB solvers: level up to station 50 m, then 0.06 rad downhill
% (negative grade). Before the slope the car matches a level road; on the
% slope it speeds up as on a road that is downhill everywhere.
modelVariables = fcn_INTERNAL_sineSteerVariables();
modelVariables.steering_amplitude = 0;
modelVariables.wheel_torque = 0*modelVariables.wheel_torque;
gradeDown = -0.06;   % rad
levelResults = fcn_VD_dt7dofSimulink(modelVariables, 6, FigNum=[]);
modelVariables.road_properties.grade = gradeDown;
everywhereResults = fcn_VD_dt7dofSimulink(modelVariables, 6, FigNum=[]);
modelVariables.road_properties.grade = 0;
modelVariables.road_properties.GradeReferencePath = [0 0; 1000 0];
modelVariables.road_properties.GradeProfile = [50 1000 gradeDown];
profileResults = fcn_VD_dt7dofSimulink(modelVariables, 6, FigNum=[]);

beforeSlope = profileResults.Pose(:,1) < 49;
assert(max(abs(profileResults.States(beforeSlope,1) - levelResults.States(beforeSlope,1))) < 1E-9);
% Speed-up on the slope, over the last second: the same as downhill everywhere,
% and g sin(0.06) more than on a level road
lastSecond = profileResults.Time >= profileResults.Time(end) - 1;
slopeOf = @(results) polyfit(results.Time(lastSecond), results.States(lastSecond,1), 1);
profileFit = slopeOf(profileResults);
everywhereFit = slopeOf(everywhereResults);
levelFit = slopeOf(levelResults);
fprintf(1,'   speed-up on the slope %.4f m/s^2, downhill everywhere %.4f, level %.4f; g sin(0.06) = %.4f\n', ...
	profileFit(1), everywhereFit(1), levelFit(1), 9.81*sin(-gradeDown));
assert(abs(profileFit(1) - everywhereFit(1)) < 0.01*abs(everywhereFit(1)));
assert(abs((everywhereFit(1) - levelFit(1)) - 9.81*sin(-gradeDown)) < 0.05*9.81*sin(-gradeDown));

%% TEST case: dt7dof with a steering actuator agrees with its MATLAB twin (SUB-Q003)
figNum = 20004;
titleString = sprintf('TEST case: SteeringSubsystem, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The first-order lag, the second-order actuator, and one that meets both
% its rate limit and its angle limit
modelVariables = fcn_INTERNAL_sineSteerVariables();
totalTime = 4;
inputTimes = (0:modelVariables.deltaT/10:totalTime)';
steering = (inputTimes <= modelVariables.Period).*modelVariables.steering_amplitude.*sin(2*pi/modelVariables.Period*inputTimes);
limited = fcn_VD_controllerSubsystemSteeringSecondOrder("defaults");
limited.MaxSteeringRate = 0.05; limited.MaxSteeringAngle = 0.025;
steeringSubsystems = { ...
	struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', fcn_VD_controllerSubsystemSteeringFirstOrder("defaults")); ...
	struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', fcn_VD_controllerSubsystemSteeringSecondOrder("defaults")); ...
	struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, 'Parameters', limited)};
for ith_actuator = 1:numel(steeringSubsystems)
	simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, totalTime, SteeringSubsystem=steeringSubsystems{ith_actuator}, FigNum=-1);
	[states, ~, inputsUsed] = fcn_VD_dt7dofRK4([modelVariables.initial.longitudinalSpeed 0 0 modelVariables.initial.wheelSpeeds 0 0 0], ...
		modelVariables.deltaT, [0 totalTime], [inputTimes steering repmat(modelVariables.wheel_torque, numel(inputTimes), 1)], ...
		modelVariables.vehicle, FrictionCoefficient=modelVariables.friction_coefficient', LoadTransfer="both", ...
		Substeps=1, StopSpeed=0.1, SteeringSubsystem=steeringSubsystems{ith_actuator}, FigNum=-1);
	largestDifference = max(abs(states - [simulinkResults.States(:,1:7) simulinkResults.Pose]), [], 'all');
	fprintf(1,'   actuator %d: largest difference of any state %.1e; the lag changes the steering by up to %.4f rad\n', ith_actuator, ...
		largestDifference, max(abs(simulinkResults.SteeringCommanded - simulinkResults.Delta(:,1))));
	assert(largestDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
	assert(max(abs(inputsUsed(:,1) - simulinkResults.Delta(:,1))) < 1E-12);
	assert(max(abs(simulinkResults.SteeringCommanded - simulinkResults.Delta(:,1))) > 1E-3);   % it did something
end


%% TEST case: any steering and torques, from a table, against fcn_VD_dt7dofRK4 (W135)
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: inputs from a table (no plot)\n',figNum);

modelVariables = rmfield(fcn_INTERNAL_sineSteerVariables(), {'steering_amplitude','Period','wheel_torque'});
% A step in steering that slowly unwinds, and a torque that differs per wheel
tableTimes = (0:0.01:4)';
tableSteering = 0.03*(tableTimes >= 0.5).*exp(-0.4*tableTimes);
inputsVsTime = [tableTimes tableSteering -10*tableTimes 40*sin(tableTimes) 60*ones(size(tableTimes)) -5*tableTimes];
speed = modelVariables.initial.longitudinalSpeed;
for thisStep = [0.01 0.005]
	modelVariables.deltaT = thisStep;
	simulinkResults = fcn_VD_dt7dofSimulink(modelVariables, 4, InputsVsTime=inputsVsTime);
	[statesMATLAB, timeMATLAB] = fcn_VD_dt7dofRK4([speed 0 0 speed/modelVariables.vehicle.Re*ones(1,4) 0 0 0], thisStep, [0 4], inputsVsTime, modelVariables.vehicle, ...
		FrictionCoefficient=0.9*ones(4,1), LoadTransfer="both", Substeps=1, StopSpeed=0.1, FigNum=-1);
	largestDifference = max(abs([simulinkResults.States(:,1:7) simulinkResults.Pose] - statesMATLAB), [], 'all');
	fprintf(1,'   step %.3f s: largest difference of any state from fcn_VD_dt7dofRK4 %.1e\n', thisStep, largestDifference);
	assert(isequal(size(simulinkResults.Time), size(timeMATLAB)));
	assert(largestDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
	assert(max(abs(simulinkResults.Pose(:,2))) > 1);   % the car really turns
	assert(size(simulinkResults.WheelTorque,1) == numel(simulinkResults.Time));
end

%% TEST case: a table with the wrong columns stops with a clear error
figNum = 20006;
fprintf(1,'Figure %.0f: TEST case: wrong table (no plot)\n',figNum);
errorID = '';
try
	fcn_VD_dt7dofSimulink(modelVariables, 1, InputsVsTime=inputsVsTime(:,1:2));
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_dt7dofSimulink:inputsVsTime'));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - FigNum=-1, same answer as normal mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
modelVariables = fcn_INTERNAL_sineSteerVariables();
resultsNormal = fcn_VD_dt7dofSimulink(modelVariables, 1, FigNum=[]);
resultsFast   = fcn_VD_dt7dofSimulink(modelVariables, 1, FigNum=-1);
assert(isequal(resultsNormal.States, resultsFast.States));
assert(isempty(findobj('Number',figNum)));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	% A missing variable errors (instead of being read from the base
	% workspace)
	modelVariables = fcn_INTERNAL_sineSteerVariables();
	modelVariables = rmfield(modelVariables, 'vehicle');
	fcn_VD_dt7dofSimulink(modelVariables, 1);
end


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
function modelVariables = fcn_INTERNAL_sineSteerVariables()
% The settings of script_test_mdl_VD_dt7dofModel: a 1600 kg car at 25 m/s,
% one period (3 s) of 2-degree sine steering
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

initial.longitudinalSpeed = 25; % m/s
initial.wheelSpeeds = initial.longitudinalSpeed*ones(1,4)/vehicle.Re; % rad/s
initial.east    = 0;
initial.north   = 0;
initial.heading = 0; % rad

modelVariables = struct;
modelVariables.vehicle = vehicle;
modelVariables.initial = initial;
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9, 0.9, 0.9];
modelVariables.vdParam = struct('longitudinalTransfer', 1, 'lateralTransfer', 1);
modelVariables.steering_amplitude = 2*pi/180; % rad
modelVariables.Period = 3; % s
modelVariables.wheel_torque = [0, 3, 3, 0]; % N-m, FL RL RR FR (rear drive)
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_sineSteerVariables
