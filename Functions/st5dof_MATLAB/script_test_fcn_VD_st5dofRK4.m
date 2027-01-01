% script_test_fcn_VD_st5dofRK4.m
% tests fcn_VD_st5dofRK4.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st5dofRK4
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20007 and a bad call for SteeringController (W045).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Tests 20008 and 20009 for RoadSurface (W048).
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20010 and two bad calls for TorqueController (W058).
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20007 also runs dt7dof on the braking lane change and
%   %   checks both end in the same place (W045: the 0.24 m gap of
%   %   2026-12-04 is now 0.02 m)
%   % * States read by name (st5dofRun.Y, st2dofRun.Y), not by column
%   %   number (W006): Y is column 4, 7 or 9 depending on the model
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20011: Grade as a profile along a road (W115): one value
%   %   everywhere equals the number; on an icy 12 degree downgrade a
%   %   hard-braked car speeds up (D167)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20012: InputSampling, held or at each stage (W129)
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20013 and a bad call for SteeringSubsystem (W010, D175): off
%   %   changes nothing; a lag makes the lane change later and its error
%   %   larger; open-loop steering goes through it too; the limits act
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20014 for TireRelaxationLength (W131)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * Test 20015 for BrakeSubsystem and TirePeakOverSliding (W138)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofRK4
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: brake hard from 55 mph while changing lanes
figNum = 10001;
titleString = sprintf('DEMO case: brake from 55 mph while changing lanes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
U0 = 55*0.44704;                                    % 55 mph, m/s
steering = fcn_VD_steeringFillTestCase(1, {1, 3, 0.5}, (0:0.01:10)', -1);   % 1 deg single sine from 0.5 s
totalTorque = -2500*(steering(:,1) >= 0.5);         % brake (N-m, all four wheels) from 0.5 s
[stateTrajectory, t, inputsUsed, results] = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, [0 10], ...
	[steering totalTorque], vehicleParameters, FigNum=figNum);

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isstruct(results));

% Check variable sizes
Nrows = size(stateTrajectory,1);
assert(size(stateTrajectory,2)==8);
assert(isequal(size(t), [Nrows 1]));
assert(isequal(size(inputsUsed), [Nrows 3]));
assert(isequal(size(results.Acceleration), [Nrows 2]));

% Check variable values: it stops, moved left, and never ran backward
vehicleRun = fcn_VD_statesToStruct(stateTrajectory, 'st5dof', FigNum=-1);   % the states by name
fprintf(1,'   stopped %d at %.2f s after %.1f m; ended %.2f m to the left\n', results.FlagStopped, results.StopTime, results.StopDistance, vehicleRun.Y(end));
assert(results.FlagStopped && results.EndReason=="stopped");
assert(vehicleRun.Y(end) > 0);
assert(all(vehicleRun.U > 0));
assert(all([vehicleRun.omegaFront vehicleRun.omegaRear] >= 0, 'all'));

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

%% TEST case: small steering matches the 2-DOF model
figNum = 20001;
titleString = sprintf('TEST case: small steering matches st2dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% With small slip the brush tire is linear (same cornering stiffness as
% st2dof), and with no drag and no torque the speed barely changes, so
% the two models must agree.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
U0 = 55*0.44704;
steering = fcn_VD_steeringFillTestCase(1, {0.05, 3, 1}, (0:0.01:6)', -1);   % 0.05 deg
st2dofStates = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 6], steering, vehicleParameters, U0, -1);
st5dofStates = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, [0 6], [steering zeros(size(steering,1),1)], vehicle, ...
	FrictionCoefficient=1.0, FigNum=-1);
% Each model keeps its states in its own order (Y is column 4 in st2dof,
% 7 in st5dof): name them, so the right ones are compared
st2dofRun = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);
st5dofRun = fcn_VD_statesToStruct(st5dofStates, 'st5dof', FigNum=-1);
peakYawRate = max(abs(st2dofRun.r));
yawRateMiss = max(abs(st2dofRun.r - st5dofRun.r));
fprintf(1,'   yaw rate: peak %.5f rad/s, largest difference %.2g rad/s (%.2f%%)\n', peakYawRate, yawRateMiss, 100*yawRateMiss/peakYawRate);
assert(yawRateMiss < 0.01*peakYawRate);
assert(abs(st2dofRun.Y(end) - st5dofRun.Y(end)) < 0.01*abs(st2dofRun.Y(end)));

%% TEST case: locked wheels stop in U^2/(2 mu g)
figNum = 20002;
titleString = sprintf('TEST case: locked-wheel stopping distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Brake torque far above what the tires can take, from the first step,
% straight, no drag: the tires slide, and the distance to stop is the
% textbook U^2/(2 mu g), less the last bit below StopSpeed.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
U0 = 25; mu = 0.75; stopSpeed = 0.5;
[~, ~, ~, results] = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, [0 10], [0 0 -20000; 10 0 -20000], vehicle, ...
	FrictionCoefficient=mu, StopSpeed=stopSpeed, FigNum=-1);
expectedDistance = (U0^2 - stopSpeed^2)/(2*mu*9.81);
fprintf(1,'   stopping distance %.2f m, expected %.2f m\n', results.StopDistance, expectedDistance);
assert(results.FlagStopped);
assert(abs(results.StopDistance - expectedDistance) < 0.03*expectedDistance);

%% TEST case: automatic substeps agree with many forced substeps
figNum = 20003;
titleString = sprintf('TEST case: substeps converge');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 -2500; 2 0.02 -2500];
[autoStates, ~, ~, autoResults] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, FigNum=-1);
fineStates = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, Substeps=400, FigNum=-1);
autoRun = fcn_VD_statesToStruct(autoStates, 'st5dof', FigNum=-1);
fineRun = fcn_VD_statesToStruct(fineStates, 'st5dof', FigNum=-1);
fprintf(1,'   auto (up to %d substeps) vs 400 substeps: largest speed difference %.2g m/s\n', autoResults.MaxSubsteps, max(abs(autoRun.U - fineRun.U)));
assert(max(abs(autoRun.U - fineRun.U)) < 1E-3);
assert(max(abs([autoRun.X autoRun.Y] - [fineRun.X fineRun.Y]), [], 'all') < 1E-3);

%% TEST case: one total torque is split by the ideal (load-proportional) rule
figNum = 20004;
titleString = sprintf('TEST case: ideal brake split');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
[~, ~, inputsUsed, results] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 2], [0 0 -2000; 2 0 -2000], vehicle, FigNum=-1);
% Each step's split uses the previous step's deceleration
deceleration = max(-results.Acceleration(1:end-1,1), 0);
expectedFrontShare = (vehicle.b + vehicle.h_cg*deceleration/9.81)/vehicle.L;
actualFrontShare = inputsUsed(2:end,2)./(inputsUsed(2:end,2) + inputsUsed(2:end,3));
assert(max(abs(actualFrontShare - expectedFrontShare)) < 1E-12);
% At rest (first step) it is the static share, b/L
assert(abs(inputsUsed(1,2)/sum(inputsUsed(1,2:3)) - vehicle.b/vehicle.L) < 1E-12);
% Driving torque goes to the front axle
[~, ~, inputsUsed] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 0.1], [0 0 500; 1 0 500], vehicle, FigNum=-1);
assert(all(inputsUsed(:,3)==0) && all(inputsUsed(:,2)==500));

%% TEST case: six starting states roll the wheels freely
figNum = 20005;
titleString = sprintf('TEST case: 1 x 6 starting states');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
stateTrajectory = fcn_VD_st5dofRK4([20 0 0 1 2 0.3], 0.01, [0 0.1], [0 0 0; 1 0 0], vehicle, FigNum=-1);
vehicleRun = fcn_VD_statesToStruct(stateTrajectory, 'st5dof', FigNum=-1);
assert(max(abs([vehicleRun.omegaFront(1) vehicleRun.omegaRear(1)] - 20./vehicle.Re')) < 1E-12);
assert(isequal([vehicleRun.X(1) vehicleRun.Y(1) vehicleRun.Phi(1)], [1 2 0.3]));

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
badCalls = { ...
	@() fcn_VD_st5dofRK4([20 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...      % 5 states
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0]', 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...   % column
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...       % zero step
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [1 0], [0 0 0; 1 0 0], vehicleParameters); ...    % end before start
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0; 1 0], vehicleParameters); ...        % 2 input columns
	@() fcn_VD_st5dofRK4([0.1 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...   % below StopSpeed
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, SteeringController=struct('Type','lookAheadP')); ... % controller without path
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, TorqueController=struct('Parameters',[])); ... % torque controller without a function
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0 0; 1 0 0 0], vehicleParameters, ...
		TorqueController=struct('Function',@fcn_VD_controllerDriverSpeedProportional,'Parameters',[])); ... % per-axle torques with a torque controller
	@() fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, ...
		SteeringSubsystem=struct('Function',@fcn_VD_controllerSubsystemSteeringFirstOrder))}; % steering actuator without Parameters
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: closed-loop steering (SteeringController) changes lanes
figNum = 20007;
titleString = sprintf('TEST case: closed-loop lane change, st5dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A steering controller follows a one-lane change at 55 mph (W045): with
% no braking, and with firm braking from where the lane change starts,
% the car ends one lane over; it matches st2dof's closed loop when not
% braking (small steering, so the brush tires act like linear tires).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
U0 = 55*0.44704;
lanePath = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=60, FigNum=-1);
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180);
laneController = struct('Type', 'stateFeedback', 'ReferencePath', lanePath, 'Parameters', controllerParameters);
st2dofStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 7], 'stateFeedback', ...
	lanePath, controllerParameters, vehicleParameters, U0, FigNum=-1);
[st5dofStates, t, ~, results] = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, [0 7], [0 0 0; 7 0 0], vehicle, ...
	FrictionCoefficient=1.0, SteeringController=laneController, FigNum=-1);
st2dofRun = fcn_VD_statesToStruct(st2dofStates, 'st2dof', FigNum=-1);
st5dofRun = fcn_VD_statesToStruct(st5dofStates, 'st5dof', FigNum=-1);
pathMiss = max(abs(st2dofRun.Y - st5dofRun.Y));
fprintf(1,'   no braking: ends %.3f m left (st2dof %.3f m); largest Y difference %.3f m; speed %.2f -> %.2f m/s\n', ...
	st5dofRun.Y(end), st2dofRun.Y(end), pathMiss, U0, st5dofRun.U(end));
assert(isequal(size(results.LateralOffset), [numel(t) 1]));
assert(abs(st5dofRun.Y(end) - 12*0.3048) < 0.05);
% Measured 2026-12-04: 0.069 m. Not zero: the brush tires are not quite
% linear at 1 to 2 deg of steering, and in st5dof the speed is a state
% (st2dof holds it fixed). Limit: 3% of a lane.
assert(pathMiss < 0.03*12*0.3048);

times = (0:0.01:8)';
brakeOn = -2500*(times >= 50/U0);
[brakingStates, ~, ~, brakingResults] = fcn_VD_st5dofRK4([U0 0 0 0 0 0], 0.01, times([1 end])', [times zeros(size(times)) brakeOn], ...
	vehicleParameters, FrictionCoefficient=0.75, SteeringController=laneController, FigNum=-1);
brakingRun = fcn_VD_statesToStruct(brakingStates, 'st5dof', FigNum=-1);
fprintf(1,'   braking 2500 N-m: ends %.3f m left, %s after %.1f m\n', brakingRun.Y(end), brakingResults.EndReason, brakingResults.StopDistance);
assert(brakingResults.FlagStopped);
% Measured 2026-12-11: 3.416 m. The car stops at X = 99.6 m, where the
% reference path itself has reached only 3.54 m of its 3.66 m, so it is
% still finishing the lane change. The test asks only that it gets most of
% the way over.
assert(brakingRun.Y(end) > 0.9*12*0.3048);
% dt7dof in the same case ends at the same place (W045). On 2026-12-04 it
% ended 3.66 m against st5dof's 3.42 m; measured again 2026-12-11 after
% the tire fixes since (D119, B007): 3.438 m against 3.416 m, both stopped
% after 99.7 m at 0.588 g, their paths within 0.055 m at the same X.
% Limit: 0.1 m (3 percent of a lane).
[dt7dofBrakingStates, ~, ~, dt7dofBrakingResults] = fcn_VD_dt7dofRK4([U0 0 0 0 0 0], 0.01, times([1 end])', ...
	[times zeros(size(times)) brakeOn], vehicleParameters, FrictionCoefficient=0.75, SteeringController=laneController, FigNum=-1);
dt7dofBrakingRun = fcn_VD_statesToStruct(dt7dofBrakingStates, 'dt7dof', FigNum=-1);
fprintf(1,'   dt7dof, same case: ends %.3f m left after %.1f m\n', dt7dofBrakingRun.Y(end), dt7dofBrakingResults.StopDistance);
assert(abs(dt7dofBrakingRun.Y(end) - brakingRun.Y(end)) < 0.1);
assert(abs(dt7dofBrakingResults.StopDistance - brakingResults.StopDistance) < 0.5);

%% TEST case: RoadSurface with one friction everywhere matches FrictionCoefficient
figNum = 20008;
titleString = sprintf('TEST case: RoadSurface, constant friction, matches FrictionCoefficient');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The road option must change nothing when the road is the same everywhere
% (W048): the same states, bit for bit.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0.02 0; 1 0.02 -2000; 3 0.02 -2000];
[statesOld, ~, ~, resultsOld] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, FrictionCoefficient=0.6, FigNum=-1);
roadSurface = fcn_VD_fillStandardRoadSurface('dry', HighFriction=0.6);
[statesRoad, ~, ~, resultsRoad] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, RoadSurface=roadSurface, FigNum=-1);
assert(isequal(statesOld, statesRoad));
assert(isequal(resultsOld.Acceleration, resultsRoad.Acceleration));
assert(isequal(size(resultsRoad.FrictionAtWheels), [size(statesRoad,1) 2]) && all(resultsRoad.FrictionAtWheels(:) == 0.6));
assert(~isfield(resultsOld, 'FrictionAtWheels'));

%% TEST case: braking across an ice patch: the front axle reaches it first, the stop is longer
figNum = 20009;
titleString = sprintf('TEST case: braking across an ice patch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Firm braking from 20 m/s starting at once; ice from X = 15 to 35 m
% (stations 65 to 85 on the default road).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 -2500; 10 0 -2500];
roadDry = fcn_VD_fillStandardRoadSurface('dry');
roadIce = fcn_VD_fillStandardRoadSurface('icePatch', PatchStart=65, PatchLength=20);
[~, ~, ~, resultsDry] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters, RoadSurface=roadDry, FigNum=-1);
[statesIce, ~, ~, resultsIce] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters, RoadSurface=roadIce, FigNum=-1);
fprintf(1,'   stops after %.1f m on dry road, %.1f m across the ice patch\n', resultsDry.StopDistance, resultsIce.StopDistance);
assert(resultsDry.FlagStopped && resultsIce.FlagStopped);
assert(resultsIce.StopDistance > resultsDry.StopDistance + 1);
firstFrontRowOnIce = find(resultsIce.FrictionAtWheels(:,1) < 0.5, 1);
firstRearRowOnIce = find(resultsIce.FrictionAtWheels(:,2) < 0.5, 1);
assert(firstFrontRowOnIce < firstRearRowOnIce);
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
iceRun = fcn_VD_statesToStruct(statesIce, 'st5dof', FigNum=-1);
assert(abs(iceRun.X(firstFrontRowOnIce) - (15 - vehicle.a)) < 0.01*20 + 1E-9);

%% TEST case: TorqueController: the same speed controller works on st5dof
figNum = 20010;
titleString = sprintf('TEST case: TorqueController speeds st5dof up to the target');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same P speed controller as in dt7dof's test 20011, unchanged: a
% driver controller does not care which chassis model it drives (D082).
% From 20 m/s to a 25 m/s target on a straight road; the torque column of
% inputsVsTime is ignored.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = 25;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);
[states, ~, inputsUsed] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 15], [0 0 0; 15 0 0], vehicleParameters, ...
	TorqueController=speedController, FigNum=-1);
ignoredStates = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 15], [0 0 3000; 15 0 3000], vehicleParameters, ...
	TorqueController=speedController, FigNum=-1);
speedRun = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
fprintf(1,'   speed %.3f m/s at 15 s; first torque %.0f N-m\n', speedRun.U(end), sum(inputsUsed(1,2:3)));
assert(isequal(states, ignoredStates));
assert(abs(sum(inputsUsed(1,2:3)) - speedParameters.ProportionalGain*5) < 1E-6);
% A P controller settles below the target by (steady torque) / gain, as in
% dt7dof (measured 2026-12-08: 24.48 m/s, the same as dt7dof's)
steadyError = 25 - speedRun.U(end);
assert(abs(steadyError - sum(inputsUsed(end,2:3))/speedParameters.ProportionalGain) < 1E-9);
assert(steadyError > 0 && steadyError < 1);
assert(max(speedRun.U) < 25);

%% TEST case: Grade along a road: one value everywhere matches the number; an icy downgrade cannot be braked
figNum = 20011;
titleString = sprintf('TEST case: Grade as a profile along a road (W115)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% (1) A profile with one grade over the whole road gives the same states,
% bit for bit, as that grade given as a number.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
straightRoad = [(0:1:300)' zeros(301,1)];
inputs = [0 0.01 -1500; 3 0.01 -1500];
statesNumber = fcn_VD_st5dofRK4([15 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, Grade=-0.05, FigNum=-1);
statesProfile = fcn_VD_st5dofRK4([15 0 0 0 0 0], 0.01, [0 3], inputs, vehicleParameters, ...
	Grade=struct('ReferencePath', straightRoad, 'Profile', [-10 400 -0.05]), FigNum=-1);
assert(isequal(statesNumber, statesProfile));
% (2) Level for 20 m, then a 12 degree downgrade, on ice (mu 0.15), braked
% hard from 10 m/s: it slows on the level and speeds up on the slope
% (D167: at most g(sin 12 - 0.15 cos 12) = 0.60 m/s^2, locked wheels)
slope = struct('ReferencePath', straightRoad, 'Profile', [20 300 -12*pi/180]);
states = fcn_VD_st5dofRK4([10 0 0 0 0 0], 0.01, [0 8], [0 0 -6000; 8 0 -6000], vehicleParameters, ...
	FrictionCoefficient=0.15, Grade=slope, FigNum=-1);
slopeRun = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
levelRate = mean(diff(slopeRun.U(slopeRun.X < 15)))/0.01;
slopeRate = mean(diff(slopeRun.U(slopeRun.X > 25)))/0.01;
fprintf(1,'   braked on ice: %.2f m/s^2 level, %+.2f m/s^2 on the 12 deg downgrade\n', levelRate, slopeRate);
assert(levelRate < 0);
assert(slopeRate > 0.3 && slopeRate < 0.9);

%% TEST case: InputSampling, held (default) or at each Runge-Kutta stage
figNum = 20012;
titleString = sprintf('TEST case: InputSampling="stage" (W129)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
% (1) "held" is the default, bit for bit
sineInputs = [(0:0.001:3)' 0.03*sin(2*pi/3*(0:0.001:3)') 50*ones(3001,1)];
statesDefault = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], sineInputs, vehicleParameters, FigNum=-1);
statesHeld = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], sineInputs, vehicleParameters, InputSampling="held", FigNum=-1);
assert(isequal(statesDefault, statesHeld));
% (2) With a changing steering input, "stage" moves the car a little
[statesStage, ~, inputsStage] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], sineInputs, vehicleParameters, InputSampling="stage", FigNum=-1);
heldRun = fcn_VD_statesToStruct(statesHeld, 'st5dof', FigNum=-1);
stageRun = fcn_VD_statesToStruct(statesStage, 'st5dof', FigNum=-1);
positionGap = max(hypot(heldRun.X - stageRun.X, heldRun.Y - stageRun.Y));
fprintf(1,'   sine steer: held and stage inputs end up %.4f m apart at most\n', positionGap);
assert(positionGap > 1E-4 && positionGap < 0.1);
% inputsUsed still reports each step's start
assert(max(abs(inputsStage(:,1) - interp1(sineInputs(:,1), sineInputs(:,2), (0:0.01:3)'))) < 1E-12);
% (3) Constant inputs: the same either way (to round-off)
constantInputs = [0 0.01 -500; 3 0.01 -500];
statesHeld = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], constantInputs, vehicleParameters, FigNum=-1);
statesStage = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], constantInputs, vehicleParameters, InputSampling="stage", FigNum=-1);
assert(max(abs(statesHeld - statesStage), [], 'all') < 1E-9);
% (4) Both inputs closed loop: nothing is sampled, bit for bit the same
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = 20;
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);
steeringController = struct('Type', 'lookAheadP', 'ReferencePath', [0 0; 100 1; 200 1], ...
	'Parameters', struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5));
statesHeld = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], sineInputs, vehicleParameters, ...
	SteeringController=steeringController, TorqueController=speedController, FigNum=-1);
statesStage = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 3], sineInputs, vehicleParameters, ...
	SteeringController=steeringController, TorqueController=speedController, InputSampling="stage", FigNum=-1);
assert(isequal(statesHeld, statesStage));
% (5) A bad value stops with an error
didError = false;
try
	fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], constantInputs, vehicleParameters, InputSampling="middle");
catch
	didError = true;
end
assert(didError);

%% TEST case: SteeringSubsystem: off changes nothing; an actuator makes the lane change later and its error larger
figNum = 20013;
titleString = sprintf('TEST case: SteeringSubsystem, a first-order steering actuator (W010)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same driver (state feedback, 5 m look-ahead) and lane change at
% 25 m/s, with no actuator and with first-order actuators of 0.1 and 0.2 s.
% Measured 2026-12-21: peak errors 0.52, 0.64, 0.94 m; at 0.3 s the same
% driver no longer settles (it spins out of the lane).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[lanePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=60, FigNum=-1);
lanePath = [lanePath; lanePath(end,:) + [150 0]];
laneController = struct('Type', 'stateFeedback', 'ReferencePath', lanePath, 'Parameters', ...
	struct('LookAheadDistance', 5, 'ProportionalGain', 0.05, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180));
% (1) Off (the default) is the same as no option, bit for bit
[statesPlain, ~, inputsPlain, resultsPlain] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 6], [0 0 0; 6 0 0], vehicleParameters, ...
	SteeringController=laneController, FigNum=-1);
[statesOff, ~, inputsOff, resultsOff] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 6], [0 0 0; 6 0 0], vehicleParameters, ...
	SteeringController=laneController, SteeringSubsystem=[], FigNum=-1);
assert(isequal(statesOff, statesPlain) && isequal(inputsOff, inputsPlain) && isequaln(resultsOff, resultsPlain));   % isequaln: StopTime is NaN
assert(~isfield(resultsOff, 'SteeringCommand'));
% (2) A slower actuator: the car reaches the middle of the two lanes later, and its
% peak error from the path is larger
timeConstants = [0 0.1 0.2];
halfwayTimes = nan(size(timeConstants));
peakErrors = nan(size(timeConstants));
for ith_lag = 1:numel(timeConstants)
	steeringActuator = [];   % no actuator
	if timeConstants(ith_lag) > 0
		actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
		actuatorParameters.TimeConstant = timeConstants(ith_lag);
		steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
	end
	[states, t, inputsUsed, results] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 8], [0 0 0; 8 0 0], vehicleParameters, ...
		SteeringController=laneController, SteeringSubsystem=steeringActuator, FigNum=-1);
	lagRun = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
	halfwayTimes(ith_lag) = t(find(lagRun.Y >= pathInfo.LaneWidth/2, 1));
	peakErrors(ith_lag) = max(abs(fcn_VD_pathTrackingError([lagRun.X lagRun.Y], lanePath, FigNum=-1)));
	fprintf(1,'   time constant %.1f s: mid-lanes at %.2f s, peak error %.3f m\n', timeConstants(ith_lag), halfwayTimes(ith_lag), peakErrors(ith_lag));
	if timeConstants(ith_lag) > 0
		% The command is recorded, the tires got the actuator's angle
		assert(isequal(size(results.SteeringCommand), [numel(t) 1]));
		assert(numel(results.SteeringSubsystemOutputs) == numel(t));
		% Each step starts where the last one ended (the actuator's state is carried)
		assert(isequal([results.SteeringSubsystemOutputs(1:end-1).AngleAtEnd], [results.SteeringSubsystemOutputs(2:end).AngleAtStart]));
		assert(max(abs(results.SteeringCommand - inputsUsed(:,1))) > 0);
	end
end
assert(all(diff(halfwayTimes) > 0));
assert(all(diff(peakErrors) > 0));
% (3) Open-loop steering goes through the actuator too: a step of 0.02 rad
% reaches 63 percent of itself one time constant (0.2 s) later
actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
actuatorParameters.TimeConstant = 0.2;
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
[~, t, inputsUsed, results] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 2], [0 0.02 0; 2 0.02 0], vehicleParameters, ...
	SteeringSubsystem=steeringActuator, FigNum=-1);
assert(all(results.SteeringCommand == 0.02));
endAngles = [results.SteeringSubsystemOutputs.AngleAtEnd]';
assert(abs(interp1(t + 0.01, endAngles, 0.2) - 0.02*(1 - exp(-1))) < 1E-12);
assert(inputsUsed(1,1) > 0 && inputsUsed(1,1) < 0.02*0.01/0.2);   % the first step's mean angle is small
% (4) The rate and angle limits act, and the actuator says so
actuatorParameters.TimeConstant = 0.05;
actuatorParameters.MaxSteeringRate = 0.05;    % rad/s
actuatorParameters.MaxSteeringAngle = 0.015;  % rad
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
[~, ~, inputsUsed, results] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 6], [0 0 0; 6 0 0], vehicleParameters, ...
	SteeringController=laneController, SteeringSubsystem=steeringActuator, FigNum=-1);
assert(max(abs(results.SteeringCommand)) > actuatorParameters.MaxSteeringAngle);
assert(max(abs(inputsUsed(:,1))) <= actuatorParameters.MaxSteeringAngle);
assert(max(abs(diff(inputsUsed(:,1))))/0.01 <= actuatorParameters.MaxSteeringRate*(1 + 1E-9));
assert(any([results.SteeringSubsystemOutputs.FlagRateLimited]) && any([results.SteeringSubsystemOutputs.FlagAngleLimited]));


%% TEST case: TireRelaxationLength: off changes nothing; on, the lateral forces relax and stay in the friction circle
figNum = 20014;
titleString = sprintf('TEST case: TireRelaxationLength, lateral forces that relax over a rolling distance (W131)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
sineTimes = (0:0.01:4)';
sineInputs = [sineTimes 0.03*sin(2*pi*0.5*sineTimes) zeros(size(sineTimes))];
% (1) Off (the default) is the same as no option, bit for bit
[statesPlain, ~, ~, resultsPlain] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 4], sineInputs, vehicleParameters, FigNum=-1);
[statesOff, ~, ~, resultsOff] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 4], sineInputs, vehicleParameters, TireRelaxationLength=[], FigNum=-1);
assert(isequal(statesOff, statesPlain) && isequaln(resultsOff, resultsPlain));   % isequaln: StopTime is NaN
assert(~isfield(resultsOff, 'TireForcesLateralSteady'));
% (2) A very short length is almost no relaxation
statesShort = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 4], sineInputs, vehicleParameters, TireRelaxationLength=0.005, FigNum=-1);
assert(max(abs(statesShort(:,3) - statesPlain(:,3))) < 0.005*max(abs(statesPlain(:,3))));
% (3) The force on the ground is the tire model's force passed through
% fcn_VD_tireRelaxation (a second source), at each wheel's rolling speed
for relaxationLength = {0.5, "rollingRadius"}
	[states, t, inputsUsed, results] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 4], sineInputs, vehicleParameters, ...
		TireRelaxationLength=relaxationLength{1}, FigNum=-1);
	vehicleUsed = results.Vehicle;
	run = fcn_VD_statesToStruct(states, 'st5dof', FigNum=-1);
	steering = inputsUsed(:,1);
	forwardSpeeds = run.U + run.r*[0 0];                       % m/s, at each wheel
	isFront = logical([1 0]);
	rollingSpeeds = forwardSpeeds;
	rollingSpeeds(:,isFront) = forwardSpeeds(:,isFront).*cos(steering) + (run.V + vehicleUsed.a*run.r).*sin(steering);
	for ith_tire = 1:numel(isFront)
		laggedForce = fcn_VD_tireRelaxation(t, results.TireForcesLateralSteady(:,ith_tire), ...
			vehicleUsed.TireRelaxationLength(ith_tire), rollingSpeeds(:,ith_tire));
		largestForce = max(abs(results.TireForcesLateral(:,ith_tire)));
		assert(max(abs(laggedForce - results.TireForcesLateral(:,ith_tire))) < 0.02*largestForce);
		assert(max(abs(results.TireForcesLateralSteady(:,ith_tire) - results.TireForcesLateral(:,ith_tire))) > 0.02*largestForce);   % it does relax
	end
end
assert(all(abs(vehicleUsed.TireRelaxationLength - vehicleUsed.Re(:)) < 1E-12));
% (4) Braking hard in a turn: the relaxed force is capped, so the total
% stays in the friction circle (without the cap: up to 1.43 mu Fz, Q337)
friction = 0.75;
turnTimes = (0:0.01:4)';
[~, ~, ~, results] = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 4], [turnTimes 0.04*(turnTimes >= 0.5) -6000*(turnTimes >= 2)], vehicleParameters, ...
	FrictionCoefficient=friction, LoadTransfer="none", TireRelaxationLength="rollingRadius", FigNum=-1);
staticLoads = [results.Vehicle.b results.Vehicle.a]*results.Vehicle.m*9.81/results.Vehicle.L;
totalForces = hypot(results.TireForcesLongitudinal, results.TireForcesLateral);
assert(all(totalForces <= friction*staticLoads*(1 + 1E-9), 'all'));
assert(max(totalForces./(friction*staticLoads), [], 'all') > 0.99);   % and the brakes do reach it
% (5) A bad length stops with an error
flagStopped = false;
try
	fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], sineInputs, vehicleParameters, TireRelaxationLength=-1);
catch badCall
	flagStopped = strcmp(badCall.identifier, 'fcn_VD_tireRelaxationLength:badLength');
end
assert(flagStopped);


%% TEST case: BrakeSubsystem (ABS) and TirePeakOverSliding
figNum = 20015;
titleString = sprintf('TEST case: anti-lock brakes, and a tire with a friction peak (W138)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
absParameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");
antiLockBrakes = struct('Function', @fcn_VD_controllerSubsystemABSSlipThreshold, 'Parameters', absParameters);
% The driver brakes harder than a wet road allows (about 1.6 times)
friction = 0.4;
hardBraking = [0 0 0; 0.5 0 0; 0.65 0 -3000; 20 0 -3000];   % [t steer totalTorque]
% (1) Off (the default) is the same as no option, bit for bit
[statesPlain, ~, inputsPlain, resultsPlain] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], hardBraking, vehicleParameters, FrictionCoefficient=friction, FigNum=-1);
[statesOff, ~, inputsOff, resultsOff] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], hardBraking, vehicleParameters, FrictionCoefficient=friction, ...
	BrakeSubsystem=[], TirePeakOverSliding=1, FigNum=-1);
assert(isequal(statesOff, statesPlain) && isequal(inputsOff, inputsPlain) && isequaln(resultsOff, resultsPlain));   % isequaln: StopTime is NaN
assert(~any(isfield(resultsOff, {'WheelSlips', 'TorqueCommand'})));
% (2) The friction peak: with no load transfer, each tire's force is the
% tire library's brush tire's (a second source), locked wheels included
[~, ~, ~, results] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], hardBraking, vehicleParameters, FrictionCoefficient=friction, ...
	LoadTransfer="none", TirePeakOverSliding=1.15, FigNum=-1);
staticLoads = [results.Vehicle.b; results.Vehicle.a]*results.Vehicle.m*9.81/results.Vehicle.L;
for ith_tire = 1:2
	slipsHere = results.WheelSlips(:,ith_tire);
	oneEach = ones(size(slipsHere));
	libraryForces = fcn_VD_tireBrush([0*oneEach slipsHere], results.Vehicle.Ca(ith_tire), results.Vehicle.Cx(ith_tire), friction, ...
		staticLoads(ith_tire)*oneEach, PeakOverSliding=1.15, FigNum=-1);
	assert(max(abs(libraryForces(:,1) - results.TireForcesLongitudinal(:,ith_tire))) < 1E-6*staticLoads(ith_tire));
end
assert(min(results.WheelSlips(:)) <= -0.98);   % without ABS the wheels do lock
% A vehicle structure from that run does not carry the peak along
statesAgain = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], hardBraking, results.Vehicle, FrictionCoefficient=friction, FigNum=-1);
assert(isequal(statesAgain, statesPlain));
% (3) With ABS no wheel locks while the car is faster than MinimumSpeed,
% and no wheel gets more braking than was asked for
stopDistances = zeros(2, 2);   % rows: no peak, peak; columns: locked, ABS
peaks = [1 1.15];
for ith_peak = 1:2
	[~, ~, ~, resultsLocked] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 20], hardBraking, vehicleParameters, FrictionCoefficient=friction, ...
		TirePeakOverSliding=peaks(ith_peak), FigNum=-1);
	[states, t, inputsUsed, resultsABS] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 20], hardBraking, vehicleParameters, FrictionCoefficient=friction, ...
		TirePeakOverSliding=peaks(ith_peak), BrakeSubsystem=antiLockBrakes, FigNum=-1);
	assert(resultsLocked.FlagStopped && resultsABS.FlagStopped);
	isFast = states(:,1) > absParameters.MinimumSpeed + 1;
	assert(min(resultsABS.WheelSlips(isFast,:), [], 'all') > -0.3);
	assert(all(inputsUsed(:,2:end) <= 1E-9, 'all') && all(inputsUsed(t > 0.7,2:end) >= resultsABS.TorqueCommand(t > 0.7,:) - 1E-6, 'all'));
	stopDistances(ith_peak,:) = [resultsLocked.StopDistance resultsABS.StopDistance];
end
% (4) ABS shortens the stop only on the tire with the peak (Q341). Measured
% 2026-12-22 on dt7dof: 89.0 to 89.3 m without, 88.3 to 80.5 m with it
fprintf(1,'   stops, locked and ABS: no peak %.1f, %.1f m; peak %.1f, %.1f m\n', stopDistances');
assert(stopDistances(1,2) > stopDistances(1,1) && stopDistances(1,2) < 1.03*stopDistances(1,1));
assert(stopDistances(2,2) < 0.95*stopDistances(2,1));
% (5) Gentle braking never wakes the ABS: the same run as without it
gentleBraking = [0 0 -500; 5 0 -500];
statesGentle = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], gentleBraking, vehicleParameters, Substeps=10, FigNum=-1);
[statesGentleABS, ~, ~, resultsGentle] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 3], gentleBraking, vehicleParameters, Substeps=10, BrakeSubsystem=antiLockBrakes, FigNum=-1);
assert(max(abs(statesGentleABS - statesGentle), [], 'all') < 1E-9 && all(resultsGentle.WheelSlips > -absParameters.CutSlip, 'all'));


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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
stateTrajectory = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 0.5], [0 0 0; 1 0 0], vehicleParameters, FigNum=[]);
assert(size(stateTrajectory,1)==51);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
stateTrajectory = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 0.5], [0 0 0; 1 0 0], vehicleParameters, FigNum=-1);
assert(size(stateTrajectory,1)==51);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
Niterations = 3;
tic;
for ith_test = 1:Niterations
	stateTrajectory = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	stateTrajectory = fcn_VD_st5dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d runs of 1 s): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% Starting below StopSpeed errors
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	fcn_VD_st5dofRK4([0.1 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters);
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
