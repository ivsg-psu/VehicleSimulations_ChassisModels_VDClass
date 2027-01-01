% script_test_fcn_VD_simulateModel.m
% tests fcn_VD_simulateModel

% REVISION HISTORY:
%
% As: script_test_fcn_VD_simulateModel
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateModel
%   % * First write (W071). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateModel
%   % * Per-wheel values in README C5's order, FL RL RR FR (W107): the
%   %   st2dof axle check follows it; new cases for the order (against
%   %   dt7dof's own FL FR RL RR) and for TireForces
%   % * New case 20008: SteeringController and HoldSpeed, all five rungs
%   %   on the lane change (W095)
%   % * New case 20009: SpeedProfile, one speed plan for all five rungs
%   %   (W116)
%   % * New case 20010: RoadSurface reaches st5dof and dt7dof (ice brakes
%   %   less); the kinematic rungs say they ignore it
%   % * New case 20011: a grade along the road (W115): fully braked on a 12
%   %   degree icy downgrade, st5dof and dt7dof still speed up (D167)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateModel
%   % * dt7dof's own outputs are in README C5's order since W018, so they
%   %   pass through unchanged (TEST 20006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

%% DEMO case: all five rungs on one sine steer at 20 m/s
figNum = 10001;
titleString = sprintf('DEMO case: all five rungs on one sine steer at 20 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
for ith_model = 1:numel(modelNames)
	thisFigNum = [];
	if modelNames(ith_model)=="dt7dof"
		thisFigNum = figNum;   % the function's own plot, for the last rung
	end
	thisRun = fcn_VD_simulateModel(modelNames(ith_model), testCase.SteeringInputsVsTime, ...
		testCase.VehicleParameters, 20, DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=thisFigNum);
	fprintf(1,'   %-18s ends at Y = %7.3f m, heading %6.2f deg, speed %.2f m/s\n', ...
		modelNames(ith_model), thisRun.Y(end), thisRun.Phi(end)*180/pi, thisRun.U(end));
	assert(thisRun.Model==modelNames(ith_model));
	assert(abs(thisRun.Y(end)) > 0.1);   % every rung moves sideways
end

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

%% TEST case: every rung gives the same fields, the same sizes
figNum = 20001;
titleString = sprintf('TEST case: the same structure from every rung');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
firstFields = [];
for ith_model = 1:numel(modelNames)
	thisRun = fcn_VD_simulateModel(modelNames(ith_model), testCase.SteeringInputsVsTime, ...
		testCase.VehicleParameters, 20, DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1);
	if isempty(firstFields)
		firstFields = fieldnames(thisRun);
	end
	assert(isequal(fieldnames(thisRun), firstFields));
	numberOfRows = numel(thisRun.Time);
	for fieldName = ["X" "Y" "Phi" "U" "V" "r"]
		assert(isequal(size(thisRun.(fieldName)), [numberOfRows 1]));
	end
	assert(isequal(size(thisRun.SteeringAngles), [numberOfRows 2]) && all(thisRun.SteeringAngles(:,2)==0));
	assert(isequal(size(thisRun.WheelTorques), [numberOfRows 4]));
	assert(isequal(size(thisRun.SlipAngles), [numberOfRows 4]));
	assert(isequal(size(thisRun.TireForces), [numberOfRows 4 2]));
	assert(size(thisRun.States,1)==numberOfRows);
	assert(all(isfield(thisRun.Parameters, {'Uses','Ignores','Derives'})));
	assert(abs(thisRun.Time(end) - testCase.TimeInterval(2)) < testCase.DeltaT);   % none stopped early
end

%% TEST case: each rung gives exactly what its own solver gives
figNum = 20002;
titleString = sprintf('TEST case: the same states as the solvers called directly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
deltaT = testCase.DeltaT;
timeInterval = testCase.TimeInterval;
steering = testCase.SteeringInputsVsTime;
speed = 20;

bicycleRun = fcn_VD_simulateModel("kinematicBicycle", steering, vehicleParameters, speed, DeltaT=deltaT, TimeInterval=timeInterval, FigNum=-1);
bicycleStates = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, steering, ...
	struct('U', speed, 'L', vehicleParameters.DistancesWheelbase), -1);
assert(isequal(bicycleRun.States, bicycleStates));

st2dofRun = fcn_VD_simulateModel("st2dof", steering, vehicleParameters, speed, DeltaT=deltaT, TimeInterval=timeInterval, FigNum=-1);
st2dofStates = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, steering, vehicleParameters, speed, -1);
assert(isequal(st2dofRun.States, st2dofStates));

dt7dofRun = fcn_VD_simulateModel("dt7dof", steering, vehicleParameters, speed, DeltaT=deltaT, TimeInterval=timeInterval, FigNum=-1);
dt7dofStates = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, timeInterval, [steering zeros(size(steering,1),1)], ...
	vehicleParameters, FigNum=-1);
assert(isequal(dt7dofRun.States, dt7dofStates));
dt7dofNamed = fcn_VD_statesToStruct(dt7dofStates, 'dt7dof', FigNum=-1);
assert(isequal(dt7dofRun.Y, dt7dofNamed.Y) && isequal(dt7dofRun.U, dt7dofNamed.U));

%% TEST case: the point mass lies on the kinematic bicycle
figNum = 20003;
titleString = sprintf('TEST case: point mass = kinematic bicycle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
pointMassRun = fcn_VD_simulateModel("kinematicPointMass", testCase.SteeringInputsVsTime, testCase.VehicleParameters, 20, ...
	DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1);
bicycleRun = fcn_VD_simulateModel("kinematicBicycle", testCase.SteeringInputsVsTime, testCase.VehicleParameters, 20, ...
	DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1);
largestGap = max(abs([pointMassRun.X - bicycleRun.X; pointMassRun.Y - bicycleRun.Y]));
fprintf(1,'   largest gap between the point mass and the kinematic bicycle: %.2g m\n', largestGap);
assert(largestGap < 0.01);
assert(max(abs(pointMassRun.r - bicycleRun.r)) < 1E-3);
% The point mass reports the steering its yaw rate was made from
assert(max(abs(pointMassRun.SteeringAngles(:,1) - bicycleRun.SteeringAngles(:,1))) < 1E-12);
assert(any(contains(pointMassRun.Parameters.Derives, 'yaw rate')));

%% TEST case: the constant-speed rungs ignore torque and friction, and say so
figNum = 20004;
titleString = sprintf('TEST case: constant speed; what is ignored is listed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 2*pi/180 -500; 3 2*pi/180 -500];   % steady left steer, light braking
for modelName = ["kinematicPointMass" "kinematicBicycle" "st2dof"]
	thisRun = fcn_VD_simulateModel(modelName, inputs, vehicleParameters, 15, FigNum=-1);
	assert(thisRun.FlagConstantSpeed);
	assert(all(thisRun.U == 15));
	assert(all(thisRun.WheelTorques == 0, 'all'));
	assert(any(contains(thisRun.Parameters.Ignores, 'wheel torque given')));
	assert(any(contains(thisRun.Parameters.Ignores, 'FrictionCoefficient')));
	assert(isempty(thisRun.Parameters.Derives) || modelName=="kinematicPointMass");
end
% The kinematic rungs have no tires: no slip angles, no sideways speed
bicycleRun = fcn_VD_simulateModel("kinematicBicycle", inputs, vehicleParameters, 15, FigNum=-1);
assert(all(isnan(bicycleRun.SlipAngles), 'all') && all(bicycleRun.V == 0));
% st2dof: left steer gives negative front slip (ISO, D105), the same on
% both wheels of an axle (C5 order FL RL RR FR: front is 1 and 4, rear 2
% and 3)
st2dofRun = fcn_VD_simulateModel("st2dof", inputs, vehicleParameters, 15, FigNum=-1);
assert(st2dofRun.SlipAngles(end,1) < 0);
assert(isequal(st2dofRun.SlipAngles(:,1), st2dofRun.SlipAngles(:,4)) && isequal(st2dofRun.SlipAngles(:,2), st2dofRun.SlipAngles(:,3)));
% The kinematic rungs have no tire forces; st2dof has lateral ones only,
% pushing left in a left turn (negative slip, positive force)
assert(all(isnan(bicycleRun.TireForces), 'all'));
assert(all(st2dofRun.TireForces(:,:,1) == 0, 'all'));
assert(all(st2dofRun.TireForces(end,:,2) > 0));

%% TEST case: the upper rungs use the torque and friction
figNum = 20005;
titleString = sprintf('TEST case: st5dof and dt7dof slow under braking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 -2000; 3 0 -2000];   % straight, braking
for modelName = ["st5dof" "dt7dof"]
	thisRun = fcn_VD_simulateModel(modelName, inputs, vehicleParameters, 20, FigNum=-1);
	fprintf(1,'   %s: 20 m/s to %.2f m/s in %.1f s\n', modelName, thisRun.U(end), thisRun.Time(end));
	assert(~thisRun.FlagConstantSpeed);
	assert(thisRun.U(end) < 20 - 1);
	assert(abs(sum(thisRun.WheelTorques(1,:)) - (-2000)) < 1E-6);   % all of the torque reaches the wheels
	assert(~isempty(thisRun.Parameters.Derives));
	assert(all(abs(thisRun.Y) < 1E-9));                            % straight: no sideways motion
end
% On ice the same braking slows it less (the wheels lock and slide)
dryRun = fcn_VD_simulateModel("dt7dof", [0 0 -6000; 2 0 -6000], vehicleParameters, 20, FigNum=-1);
iceRun = fcn_VD_simulateModel("dt7dof", [0 0 -6000; 2 0 -6000], vehicleParameters, 20, FrictionCoefficient=0.1, FigNum=-1);
assert(iceRun.U(end) > dryRun.U(end));

%% TEST case: per-wheel values in README C5's order, FL RL RR FR
figNum = 20006;
titleString = sprintf('TEST case: wheels in the C5 order FL RL RR FR');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A left turn while braking: dt7dof's own outputs list the wheels in the
% same C5 order since W018, so they pass through unchanged
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 2*pi/180 -800; 2 2*pi/180 -800];
dt7dofRun = fcn_VD_simulateModel("dt7dof", inputs, vehicleParameters, 15, FigNum=-1);
[~, ~, inputsUsed, results] = fcn_VD_dt7dofRK4([15 0 0 0 0 0], 0.01, [0 2], inputs, vehicleParameters, FigNum=-1);
assert(isequal(dt7dofRun.WheelTorques, inputsUsed(:,2:5)));
assert(isequal(dt7dofRun.TireForces(:,:,1), results.TireForcesLongitudinal));
assert(isequal(dt7dofRun.TireForces(:,:,2), results.TireForcesLateral));
% Turning left, the load moves to the right wheels, so the right front
% (FR, column 4) pushes sideways harder than the left front (FL, column 1)
assert(dt7dofRun.TireForces(end,4,2) > dt7dofRun.TireForces(end,1,2));
% Front wheels steer, rear do not: the front's slip angles differ from the
% rear's (columns 1 and 4 against 2 and 3)
assert(abs(dt7dofRun.SlipAngles(end,1) - dt7dofRun.SlipAngles(end,2)) > 1E-4);
% st5dof: each axle's torque split evenly, front on columns 1 and 4
st5dofRun = fcn_VD_simulateModel("st5dof", inputs, vehicleParameters, 15, FigNum=-1);
assert(isequal(st5dofRun.WheelTorques(:,1), st5dofRun.WheelTorques(:,4)) && isequal(st5dofRun.WheelTorques(:,2), st5dofRun.WheelTorques(:,3)));

%% TEST case: the tire forces are the ones that moved the vehicle
figNum = 20007;
titleString = sprintf('TEST case: tire forces add up to mass x acceleration');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Straight braking with no steering: every wheel's force is along X, so
% the sum of the longitudinal forces, less drag and rolling resistance,
% is mass x deceleration (to within those small resistances)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 -3000; 2 0 -3000];
for modelName = ["st5dof" "dt7dof"]
	thisRun = fcn_VD_simulateModel(modelName, inputs, vehicleParameters, 20, FigNum=-1);
	forceSum = sum(thisRun.TireForces(:,:,1), 2);
	rowsSteady = round(numel(thisRun.Time)/2):numel(thisRun.Time);
	decelerationFromForces = -forceSum(rowsSteady)/vehicleParameters.Mass;
	decelerationFromSpeed = -gradient(thisRun.U, thisRun.Time);
	decelerationFromSpeed = decelerationFromSpeed(rowsSteady);
	largestDifference = max(abs(decelerationFromForces - decelerationFromSpeed));
	fprintf(1,'   %s: braking %.2f m/s^2 from the forces, %.2f from the speed (largest gap %.3f)\n', ...
		modelName, mean(decelerationFromForces), mean(decelerationFromSpeed), largestDifference);
	assert(all(forceSum(rowsSteady) < 0));          % braking: forces point backward
	assert(largestDifference < 0.3);                % m/s^2: drag and rolling resistance
	assert(all(abs(thisRun.TireForces(:,:,2)) < 1, 'all'));   % straight: no sideways force
end

%% TEST case: one path-following driver for every rung (SteeringController)
figNum = 20008;
titleString = sprintf('TEST case: closed loop for all five rungs, speed held');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The standard lane change, then a straight; the same look-ahead driver
% steers every rung; st5dof and dt7dof hold 20 m/s (HoldSpeed)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + [100 0]];
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', 15, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
for ith_model = 1:numel(modelNames)
	thisRun = fcn_VD_simulateModel(modelNames(ith_model), [0 0; 10 0], vehicleParameters, 20, ...
		SteeringController=controller, HoldSpeed=true, FigNum=-1);
	pathErrors = fcn_VD_pathTrackingError([thisRun.X thisRun.Y], referencePath, FigNum=-1);
	fprintf(1,'   %-18s largest error %.2f m, ends %.3f m off, speed %.2f to %.2f m/s\n', modelNames(ith_model), ...
		max(abs(pathErrors)), abs(pathErrors(end)), min(thisRun.U), max(thisRun.U));
	assert(max(abs(pathErrors)) < 1.5);              % follows the lane change
	assert(abs(pathErrors(end)) < 0.1);              % and settles on the new lane
	assert(min(thisRun.U) > 19.5);                    % the speed is held
	assert(any(contains(thisRun.Parameters.Uses, 'path-following driver')));
	assert(any(thisRun.SteeringAngles(:,1) > 0) && any(thisRun.SteeringAngles(:,1) < 0));   % it steered both ways
end
% The point mass and the kinematic bicycle are the same model here too
pointMassRun = fcn_VD_simulateModel("kinematicPointMass", [0 0; 10 0], vehicleParameters, 20, SteeringController=controller, FigNum=-1);
bicycleRun = fcn_VD_simulateModel("kinematicBicycle", [0 0; 10 0], vehicleParameters, 20, SteeringController=controller, FigNum=-1);
assert(max(abs([pointMassRun.X - bicycleRun.X; pointMassRun.Y - bicycleRun.Y])) < 0.01);

%% TEST case: one speed plan for every rung (SpeedProfile)
figNum = 20009;
titleString = sprintf('TEST case: one speed plan for all five rungs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A straight 400 m road; the plan: 20 m/s, slowing to 12 m/s from 100 to
% 150 m, then 12 m/s. The first three rungs drive it exactly; st5dof and
% dt7dof follow it with their speed controller (W116)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
referencePath = [(0:2:400)' zeros(201,1)];
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', 15, 'ProportionalGain', 10^(-1.25), 'MaxSteeringAngle', 30*pi/180));
speedProfile = [0 20; 100 20; 150 12; 400 12];
modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
for ith_model = 1:numel(modelNames)
	thisRun = fcn_VD_simulateModel(modelNames(ith_model), [0 0 0; 15 0 0], vehicleParameters, 20, ...
		SteeringController=controller, SpeedProfile=speedProfile, FigNum=-1);
	planned = interp1(speedProfile(:,1), speedProfile(:,2), min(max(thisRun.X, 0), 400));
	beforeSlowing = thisRun.X < 90;
	afterSlowing = thisRun.X > 180;
	fprintf(1,'   %-18s speed %.2f m/s before, %.2f m/s after (plan 20, 12); largest gap from the plan %.2f m/s\n', ...
		modelNames(ith_model), mean(thisRun.U(beforeSlowing)), mean(thisRun.U(afterSlowing)), max(abs(thisRun.U - planned)));
	if ismember(modelNames(ith_model), ["kinematicPointMass" "kinematicBicycle" "st2dof"])
		assert(max(abs(thisRun.U - planned)) < 0.05);        % driven exactly (one sample's travel at most)
	else
		assert(abs(mean(thisRun.U(afterSlowing)) - 12) < 0.5);   % followed by the speed controller
		assert(abs(mean(thisRun.U(beforeSlowing)) - 20) < 0.5);
	end
	assert(any(contains(thisRun.Parameters.Uses, 'speed plan')));
end
% Bad plans stop with clear errors
errorID = '';
try
	fcn_VD_simulateModel("kinematicBicycle", [0 0; 1 0], vehicleParameters, 20, SpeedProfile=[0 20; 0 10], SteeringController=controller);
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_simulateModel:speedProfile'));
errorID = '';
try
	fcn_VD_simulateModel("kinematicBicycle", [0 0; 1 0], vehicleParameters, 20, SpeedProfile=speedProfile);
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_simulateModel:speedProfileNeedsPath'));

%% TEST case: st5dof and dt7dof take their friction from a road surface
figNum = 20010;
titleString = sprintf('TEST case: RoadSurface reaches the upper rungs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same braking run on dry road, then on a road whose friction box
% (0.15, ice) covers everything: on ice the brakes can stop the car only
% slowly, so it is still fast at the end. The first three rungs ignore it.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
icyRoad = struct('Type', 'flat', 'ReferencePath', [0 0; 1000 0], 'Friction', struct('Type', 'stRegions', ...
	'Regions', [-Inf Inf -Inf Inf 0.15], 'DefaultValue', 0.75));
brakingInputs = [0 0 -2000; 3 0 -2000];
for modelName = ["st5dof" "dt7dof"]
	dryRun = fcn_VD_simulateModel(modelName, brakingInputs, vehicleParameters, 20, FigNum=-1);
	icyRun = fcn_VD_simulateModel(modelName, brakingInputs, vehicleParameters, 20, RoadSurface=icyRoad, FigNum=-1);
	fprintf(1,'   %-7s speed after 3 s of braking: %.1f m/s dry, %.1f m/s on ice\n', modelName, dryRun.U(end), icyRun.U(end));
	assert(icyRun.U(end) > dryRun.U(end) + 2);
	assert(any(contains(icyRun.Parameters.Uses, 'RoadSurface')));
end
bicycleRun = fcn_VD_simulateModel("kinematicBicycle", brakingInputs, vehicleParameters, 20, RoadSurface=icyRoad, FigNum=-1);
assert(any(contains(bicycleRun.Parameters.Ignores, 'RoadSurface')));

%% TEST case: a grade along the road; on a steep icy downgrade braking cannot slow the car
figNum = 20011;
titleString = sprintf('TEST case: Grade along the road (W115, D167)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A straight road, level for 20 m, then a 12 degree downgrade on ice
% (friction 0.15). Braked hard all the way, from 10 m/s: on the level ice
% it slows; on the slope it speeds up, as D167 says: by at most
% g(sin 12 - 0.15 cos 12) = 0.60 m/s^2 with the wheels locked (the brush
% tire gives a little more than mu while slipping: measured about 0.49).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
straightRoad = [(0:1:300)' zeros(301,1)];
slopeGrade = struct('ReferencePath', straightRoad, 'Profile', [20 300 -12*pi/180]);
icyRoad = struct('Type', 'flat', 'ReferencePath', straightRoad, 'Friction', struct('Type', 'stRegions', ...
	'Regions', [-Inf Inf -Inf Inf 0.15], 'DefaultValue', 0.75));
hardBraking = [0 0 -6000; 8 0 -6000];
for modelName = ["st5dof" "dt7dof"]
	slopeRun = fcn_VD_simulateModel(modelName, hardBraking, vehicleParameters, 10, RoadSurface=icyRoad, Grade=slopeGrade, FigNum=-1);
	onLevel = slopeRun.X < 15;
	onSlope = slopeRun.X > 25;
	levelRate = mean(diff(slopeRun.U(onLevel)))/0.01;
	slopeRate = mean(diff(slopeRun.U(onSlope)))/0.01;
	fprintf(1,'   %-7s braked on ice: %.2f m/s^2 level, %+.2f m/s^2 on the 12 deg downgrade (about +0.60 locked)\n', ...
		modelName, levelRate, slopeRate);
	assert(levelRate < 0);                              % slows on the level
	assert(slopeRate > 0.3 && slopeRate < 0.9);         % speeds up on the slope, fully braked
	assert(any(contains(slopeRun.Parameters.Uses, 'Grade')));
end
% A level road (no grade given) is unchanged: the same run without Grade
% slows throughout
levelRun = fcn_VD_simulateModel("st5dof", hardBraking, vehicleParameters, 10, RoadSurface=icyRoad, FigNum=-1);
assert(all(diff(levelRun.U) <= 1E-9));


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
slowRun = fcn_VD_simulateModel("st2dof", [0 0.02; 2 0.02], vehicleParameters, 20, FigNum=[]);
assert(slowRun.Y(end) > 0);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastRun = fcn_VD_simulateModel("st2dof", [0 0.02; 2 0.02], vehicleParameters, 20, FigNum=-1);
assert(isequal(fastRun.States, slowRun.States));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');

	%% A model that is not a rung
	fcn_VD_simulateModel("st3dof", [0 0; 1 0], vehicleParameters, 20);

	%% Inputs with four columns
	fcn_VD_simulateModel("st2dof", [0 0 0 0; 1 0 0 0], vehicleParameters, 20);

	%% A speed of zero
	fcn_VD_simulateModel("st2dof", [0 0; 1 0], vehicleParameters, 0);

	%% An end time before the start
	fcn_VD_simulateModel("st2dof", [0 0; 1 0], vehicleParameters, 20, TimeInterval=[2 1]);

	%% A steering controller without a path
	fcn_VD_simulateModel("st2dof", [0 0; 1 0], vehicleParameters, 20, SteeringController=struct('Type','lookAheadP'));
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
