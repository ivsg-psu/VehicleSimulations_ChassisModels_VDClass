% script_test_fcn_VD_dt14dofRK4.m
% tests fcn_VD_dt14dofRK4.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofRK4
%   % * First write (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofRK4
%   % * TEST 20011: braking and accelerating with swing arms (W157)
%   % * TEST 20012: the lean with the roll axis at three heights (W197)
%   % * TEST 20013 and 20014: TireRelaxationLength, on level ground and on a
%   %   washboard; TEST 20015: SteeringController (W194)

% TO-DO:
%
% (none)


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

%% DEMO case: a left turn at 20 m/s
figNum = 10001;
titleString = sprintf('DEMO case: a left turn at 20 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% 1. The car: a 2013 Prius
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);

% 2. Where it starts: [X Y Phi U V r], here at the origin, heading along X, 20 m/s
initialStates = [0 0 0 20 0 0];

% 3. The steering over time: [t steering torque], in s, rad and N*m. Straight for
%    1 s, then 2 degrees to the left
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];

% The call, exactly as you would type it: results every 0.01 s, from 0 to 5 s
[states, t, inputsUsed, results] = fcn_VD_dt14dofRK4(initialStates, 0.01, [0 5], steering, vehicleParameters, SpeedToHold=20, FigNum=figNum);

named = fcn_VD_statesToStruct(states, "dt14dof");
fprintf(1,'Sideways %.1f m/s^2, roll %.1f degrees, left tires %.1f kN, right tires %.1f kN\n', results.Acceleration(end,2), ...
	180/pi*named.roll(end), sum(results.TireForces(end,1:2))/1000, sum(results.TireForces(end,3:4))/1000);

% For automatic testing only: check the results
assert(isequal(size(states), [501 24]) && isequal(size(t), [501 1]) && isequal(size(inputsUsed), [501 5]));
assert(named.Y(end) > 1 && named.roll(end) > 0 && results.EndReason == "end of time");
assert(~isempty(findall(groot, 'Type', 'figure', 'Number', figNum)));

%% DEMO case: a pothole under the right wheels
figNum = 10002;
titleString = sprintf('DEMO case: a pothole under the right wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% 1. The road: heights on a grid, one row per line across the road (here -5, -0.1,
%    0.1 and 5 m left of the centerline), one column per station
road = struct('Type', 'stGrid', 'ReferencePath', [0 0; 200 0], 'Stations', [0 20 20.1 20.6 20.7 200], 'Transverse', [-5 -0.1 0.1 5], ...
	'Heights', [1; 1; 0; 0]*[0 0 -0.05 -0.05 0 0]);

% 2. Straight ahead: no steering, no torque
straight = [0 0 0; 10 0 0];

% The call, exactly as you would type it:
[states, t, ~, results] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.005, [0 3], straight, vehicleParameters, RoadSurface=road, FigNum=figNum);

% For automatic testing only: check the results
named = fcn_VD_statesToStruct(states, "dt14dof");
assert(min(results.RoadHeights(:,3)) < -0.049 && all(results.RoadHeights(:,1) == 0));
assert(max(named.roll) > 0.005 && max(abs(named.zRR)) > 0.02 && max(abs(named.zRL)) < 0.01);
assert(abs(named.z(end)) < 0.002);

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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: on level ground, straight ahead, nothing moves but the car
figNum = 20001;
titleString = sprintf('TEST case: on level ground, straight ahead, nothing moves but the car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[states, t] = fcn_VD_dt14dofRK4([3 4 0.5 20 0 0], 0.01, [0 2], straight, vehicleParameters);
assert(max(abs(states(:,[5 6 11:24])), [], 'all') < 1E-9);
assert(max(abs(states(:,1:2) - [3 4] - 20*t*[cos(0.5) sin(0.5)]), [], 'all') < 1E-9);
% Raised level ground raises everything
raised = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 1], straight, vehicleParameters, RoadSurface=struct('Type', 'flat', 'Height', 0.3));
assert(max(abs(raised(:,[11 17:2:23]) - 0.3), [], 'all') < 1E-9);

%% TEST case: with very stiff springs and tires, it drives as dt7dof
figNum = 20002;
titleString = sprintf('TEST case: with very stiff springs and tires, it drives as dt7dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
vehicle = rmfield(vehicle, {'AeroDragFactor','RollingResistanceCoefficient'});       % dt14dof leaves these out
stiffCar = fcn_VD_dt14dofParameters(vehicle, NaturalFrequencies=12, TireStiffnesses=2E6, TravelLimits=[-Inf Inf]);
turn = [0 0 0; 0.5 0 0; 1 0.04 0; 4 0.04 0];
[states14, t] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.005, [0 4], turn, stiffCar, InternalStep=2.5E-4);
states7 = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.005, [0 4], turn, vehicle);
car14 = fcn_VD_statesToStruct(states14, "dt14dof");
car7 = fcn_VD_statesToStruct(states7, "dt7dof");
pathGap = max(hypot(car14.X - car7.X, car14.Y - car7.Y));
fprintf(1,'After %.0f m: at most %.3f m apart, yaw rates within %.4f of %.3f rad/s, speeds within %.4f m/s\n', sum(hypot(diff(car7.X), diff(car7.Y))), ...
	pathGap, max(abs(car14.r - car7.r)), max(car7.r), max(abs(car14.U - car7.U)));
assert(pathGap < 0.2 && max(abs(car14.r - car7.r)) < 0.02*max(car7.r) && max(abs(car14.U - car7.U)) < 0.05);

%% TEST case: in a steady turn, the loads are the load-transfer formula plus the lean
figNum = 20003;
titleString = sprintf('TEST case: in a steady turn, the loads are the load-transfer formula plus the lean');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

car = fcn_VD_dt14dofParameters(vehicleParameters);
[states, ~, ~, results] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 12], [0 0 0; 1 0.04 0; 12 0.04 0], car, SpeedToHold=20);
named = fcn_VD_statesToStruct(states, "dt14dof");
assert(max(abs(states(end,[12 14 16])) ) < 1E-4);                       % the body has come to rest on its springs
ay = results.Acceleration(end,2);
loads = results.TireForces(end,:)';
formula = -car.Vehicle.m*car.Vehicle.h_cg*(ay + 9.81*named.roll(end));  % moment of the loads about the car's center line
fprintf(1,'At %.2f m/s^2 the car leans %.2f degrees; moment of the loads %.1f N*m, by the formula %.1f\n', ay, 180/pi*named.roll(end), sum(car.Layout.Y.*loads), formula);
assert(ay > 3 && abs(sum(car.Layout.Y.*loads) - formula) < 1E-3*abs(formula));
assert(abs(sum(loads) - car.Vehicle.m*9.81) < 1);
assert(abs(named.U(end) - 20) < 0.3);                                   % the speed is held
% The lean by hand: springs and tires in series, against the turn and the lean
corners = car.Corners;
rollStiffness = sum(car.Layout.Y.^2./(1./corners.SpringRates + 1./corners.TireStiffnesses));
leanByHand = car.Vehicle.m*car.Vehicle.h_cg*ay/(rollStiffness - car.Vehicle.m*car.Vehicle.h_cg*9.81);
assert(abs(named.roll(end) - leanByHand) < 0.01*leanByHand);

%% TEST case: the four ways to move, on waves, equal the exact steady solution
figNum = 20004;
titleString = sprintf('TEST case: the four ways to move, on waves, equal the exact steady solution');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A car with its center of mass midway between the axles, on ice so smooth that
% the tires do not push along the ground. Then each pattern moves the body in
% one way only: a mass at each corner on a spring and a wheel, two equations
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
vehicle.a = vehicle.L/2; vehicle.b = vehicle.L/2;
car = fcn_VD_dt14dofParameters(vehicle);
corners = car.Corners; m = vehicle.m; H = m*vehicle.h_cg; g = 9.81;
halfTrack = vehicle.d/2; halfBase = vehicle.L/2;
turnedPart = car.Body.Mass*car.Body.HeightOfMassCenter^2 + sum(corners.WheelMasses.*corners.TireRadii.^2) - H^2/m;
% name, waves between the axles, right side's sign, mass at a corner, lean's push at a corner
patterns = { ...
	'heave', 1,   1,  car.Body.Mass/4, 0; ...
	'roll',  1,   -1, (car.Body.RollInertia + turnedPart)/(4*halfTrack^2), H*g/(4*halfTrack^2); ...
	'pitch', 0.5, 1,  (car.Body.PitchInertia + turnedPart)/(4*halfBase^2), H*g/(4*halfBase^2); ...
	'warp',  0.5, -1, Inf, 0};
speed = 10; amplitude = 0.004;
k = corners.SpringRates(1); c = corners.DamperRates(1); kt = corners.TireStiffnesses(1); ct = corners.TireDamperRates(1); mt = corners.WheelMasses(1);
stations = 0:0.02:80;
for ith_pattern = 1:4
	waveNumber = 2*pi*patterns{ith_pattern,2}/vehicle.L;
	wave = amplitude*sin(waveNumber*stations);
	road = struct('Type', 'stGrid', 'ReferencePath', [0 0; 80 0], 'Stations', stations, 'Transverse', [-2 -0.5 0.5 2], ...
		'Heights', [patterns{ith_pattern,3}*[1; 1]; 1; 1]*wave);
	[states, t, ~, results] = fcn_VD_dt14dofRK4([5 0 0 speed 0 0], 0.005, [0 6], straight, car, RoadSurface=road, TireShape="point", FrictionCoefficient=1E-9);
	% The front left corner by hand: body and wheel, for exp(i*w*t)
	w = waveNumber*speed; s = 1i*w;
	spring = k + c*s; tire = kt + ct*s;
	cornerMass = patterns{ith_pattern,4};
	if isinf(cornerMass)
		byHand = [0; tire/(mt*s^2 + spring + tire)];
	else
		byHand = [cornerMass*s^2 + spring - patterns{ith_pattern,5}, -spring; -spring, mt*s^2 + spring + tire] \ [0; tire];
	end
	% The simulation, once the start has faded: how much and when each moves with the
	% road under this wheel. X is where the car is: without grip its speed changes a bit
	isSettled = t > 4;
	phase = waveNumber*(states(isSettled,1) + halfBase);
	columns = [sin(phase) cos(phase) ones(size(phase))];
	bodyFit = columns\results.BodyHeights(isSettled,1);
	wheelFit = columns\states(isSettled,17);
	simulated = [bodyFit(1) + 1i*bodyFit(2); wheelFit(1) + 1i*wheelFit(2)]/amplitude;
	fprintf(1,'%5s: body %.4f by hand, %.4f simulated; wheel %.4f, %.4f; largest difference %.1e\n', patterns{ith_pattern,1}, ...
		abs(byHand(1)), abs(simulated(1)), abs(byHand(2)), abs(simulated(2)), max(abs(simulated - byHand)));
	assert(max(abs(simulated - byHand)) < 0.01);
	% Only this way to move: z, roll*halfTrack, pitch*halfBase
	sizes = max(abs(states(isSettled,[11 13 15]).*[1 halfTrack halfBase]));
	isThisOne = strcmp(patterns{ith_pattern,1}, {'heave','roll','pitch'});
	assert(all(sizes(~isThisOne) < 0.01*amplitude));
end

%% TEST case: mirrored steering and road give the mirrored drive
figNum = 20005;
titleString = sprintf('TEST case: mirrored steering and road give the mirrored drive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

road = struct('Type', 'stGrid', 'ReferencePath', [0 0; 200 0], 'Stations', [0 12 12.5 13 200], 'Transverse', [-9 -0.1 0.1 9], ...
	'Heights', [1; 1; 0; 0]*[0 0 0.05 0 0]);
mirroredRoad = road; mirroredRoad.Heights = flipud(road.Heights);
steering = [0 0 0; 0.3 0 0; 0.5 0.03 0; 2 0.03 0];
[states, ~, ~, results] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 2], steering, vehicleParameters, RoadSurface=road, SpeedToHold=15);
[mirrored, ~, ~, mirroredResults] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 2], steering.*[1 -1 1], vehicleParameters, RoadSurface=mirroredRoad, SpeedToHold=15);
signs = ones(1,16); signs([2 3 5 6 13 14]) = -1;
assert(max(abs(mirrored(:,[1:6 11:16]) - states(:,[1:6 11:16]).*signs([1:6 11:16])), [], 'all') < 1E-8);
assert(max(abs(mirroredResults.TireForces - results.TireForces(:,[4 3 2 1])), [], 'all') < 1E-4);

%% TEST case: a tall car lifts its inner wheels; their loads reach 0 and never go below
figNum = 20006;
titleString = sprintf('TEST case: a tall car lifts its inner wheels; their loads reach 0 and never go below');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

tallVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
tallVehicle.h_cg = 0.95;
[states, ~, ~, results] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.005, [0 1.5], [0 0 0; 0.2 0.1 0; 5 0.1 0], tallVehicle, SpeedToHold=20, FrictionCoefficient=0.9);
assert(all(results.TireForces >= 0, 'all') && all(isfinite(states), 'all'));
assert(sum(results.IsAirborne(:,1) | results.IsAirborne(:,2)) > 10);     % a left turn: the left wheels
assert(~any(results.IsAirborne(:,[3 4]), 'all'));

%% TEST case: a step half as long gives the same drive
figNum = 20007;
titleString = sprintf('TEST case: a step half as long gives the same drive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[coarse, ~, ~, coarseResults] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 2], steering, vehicleParameters, RoadSurface=road, SpeedToHold=15);
[fine, ~, ~, fineResults] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 2], steering, vehicleParameters, RoadSurface=road, SpeedToHold=15, InternalStep=2.5E-4);
fprintf(1,'Steps of 1 and 0.25 ms: place %.1e m, body and wheels %.1e m or rad, loads %.1f N apart\n', max(abs(coarse(:,1:2) - fine(:,1:2)), [], 'all'), ...
	max(abs(coarse(:,11:2:23) - fine(:,11:2:23)), [], 'all'), max(abs(coarseResults.TireForces - fineResults.TireForces), [], 'all'));
assert(max(abs(coarse(:,1:2) - fine(:,1:2)), [], 'all') < 1E-3);
assert(max(abs(coarse(:,11:2:23) - fine(:,11:2:23)), [], 'all') < 2E-4);

%% TEST case: on a curved road, the car reads the heights where it is
figNum = 20008;
titleString = sprintf('TEST case: on a curved road, the car reads the heights where it is');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The bump road again, but its centerline goes north: driven north, all is the same
northRoad = road; northRoad.ReferencePath = [0 0; 0 200];
[north, ~, ~, northResults] = fcn_VD_dt14dofRK4([0 0 pi/2 15 0 0], 0.01, [0 1.5], straight, vehicleParameters, RoadSurface=northRoad);
[east, ~, ~, eastResults] = fcn_VD_dt14dofRK4([0 0 0 15 0 0], 0.01, [0 1.5], straight, vehicleParameters, RoadSurface=road);
assert(max(abs(north(:,[4:6 11:24]) - east(:,[4:6 11:24])), [], 'all') < 1E-6);
assert(max(abs(northResults.RoadHeights - eastResults.RoadHeights), [], 'all') < 1E-6 && max(eastResults.RoadHeights, [], 'all') > 0.03);

%% TEST case: braked to a stop, the run ends early, and all results have the same length
figNum = 20009;
titleString = sprintf('TEST case: braked to a stop, the run ends early, and all results have the same length');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[states, t, inputsUsed, results] = fcn_VD_dt14dofRK4([0 0 0 5 0 0], 0.01, [0 5], [0 0 -300 -200 -200 -300; 5 0 -300 -200 -200 -300], vehicleParameters);
assert(results.EndReason == "stopped" && t(end) < 5 && states(end,4) < 0.5);
assert(size(states,1) == numel(t) && size(inputsUsed,1) == numel(t) && size(results.TireForces,1) == numel(t) && size(results.Acceleration,1) == numel(t));
assert(max(states(:,15)) > 0.002);                                      % the nose dips

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20010;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodCall = {[0 0 0 20 0 0], 0.01, [0 0.1], straight, vehicleParameters};
badCalls = { ...
	{[20 0 0], goodCall{2:5}}, 'initialStates'; ...
	{[20 0 0 0 0 0], goodCall{2:5}}, 'tooSlow'; ...
	{goodCall{1}, 0, goodCall{3:5}}, 'deltaT'; ...
	{goodCall{1:2}, [1 0], goodCall{4:5}}, 'timeInterval'; ...
	{goodCall{1:3}, [0 0], goodCall{5}}, 'inputsVsTime'; ...
	{goodCall{1:4}, 5}, 'vehicleParameters'; ...
	[goodCall, {'SpeedToHold', -1}], 'speedToHold'; ...
	[goodCall, {'TireShape', "square"}], 'tireShape'; ...
	[goodCall, {'FrictionCoefficient', 0}], 'frictionCoefficient'; ...
	[goodCall, {'SteeringController', struct('Type', 'lookAheadP')}], 'steeringController'; ...
	[goodCall, {'InternalStep', 0}], 'positive'; ...
	[goodCall, {'FigNum', 1.5}], 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_dt14dofRK4(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_dt14dofRK4:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
end

%% TEST case: with arms designed for 100%, braking leaves the springs as they were
figNum = 20011;
titleString = sprintf('TEST case: with arms designed for 100%, braking leaves the springs as they were');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% By hand: braking moves m*ax*h/L from the rear axle to the front one. At 100% the
% arms carry all of it, so the pivots' ratios are h/(share*L) for an axle that has
% that share of the brakes: 2/3 in front, 1/3 at the rear
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
plainCar = fcn_VD_dt14dofParameters(vehicleParameters);
h = plainCar.Vehicle.h_cg; L = plainCar.Vehicle.L; m = plainCar.Vehicle.m;
armCar = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=[1 h/(2/3*L); 1 h/(1/3*L)]);
wheelTorques = -0.5*m*9.81*mean(plainCar.Vehicle.Re)/2*[2/3 1/3 1/3 2/3];
braking = [0 0 0 0 0 0; 0.5 0 0 0 0 0; 0.7 0 wheelTorques; 9 0 wheelTorques];
[~, ~, ~, plainResults] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 2.5], braking, plainCar);
[armStates, ~, ~, armResults] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 2.5], braking, armCar);
transfer = -m*armResults.Acceleration(end,1)*h/L;                       % N, by hand
assert(abs(transfer - 0.5*m*9.81*h/L) < 0.03*transfer);
frontLoad = @(results) sum(results.TireForces(end,[1 4]) - results.TireForces(1,[1 4]));
assert(abs(frontLoad(armResults) - transfer) < 0.02*transfer && abs(frontLoad(plainResults) - transfer) < 0.06*transfer);
% The arms carry it, and the springs do not move; without arms the springs do
assert(abs(sum(armResults.ArmForces(end,[1 4])) - transfer) < 0.03*transfer && ~any(plainResults.ArmForces(:)));
assert(max(abs(armResults.SpringElongations(end,:))) < 0.001 && min(abs(plainResults.SpringElongations(end,:))) > 0.01);   % m
% What is left of the pitch is the tires': they compress in front and extend behind
tiresPitch = (armStates(end,19) - armStates(end,17))/L;
assert(armStates(end,15) > 0 && abs(armStates(end,15) - tiresPitch) < 0.1*tiresPitch);

%% TEST case: in a steady turn, the lean follows from the lever above the roll axis
figNum = 20012;
titleString = sprintf('TEST case: in a steady turn, the lean follows from the lever above the roll axis');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% By hand: the springs hold m*ay times the lever, hc less the height of the roll
% axis, and the moment of the leaning body's weight, m*g*hc*roll. The tires add
% their own lean, by compressing at the outside
turning = [0 0 0; 0.5 0 0; 1 2*pi/180 0; 9 2*pi/180 0];
largestLean = Inf;
for axisHeight = [0 0.1 0.2]
	centerCar = fcn_VD_dt14dofParameters(vehicleParameters, RollCenterHeights=axisHeight);
	[turnStates, ~, ~, turnResults] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.02, [0 5], turning, centerCar, SpeedToHold=20);
	y = centerCar.Layout.Y;
	springsLean = mean(turnResults.SpringElongations(end,:)'./y);                    % rad
	byHand = m*(turnResults.Acceleration(end,2)*(h - axisHeight) + 9.81*h*turnStates(end,13))/sum(centerCar.Corners.SpringRates.*y.^2);
	assert(abs(springsLean - byHand) < 0.02*byHand, 'axis at %g m: %.4f rad, by hand %.4f', axisHeight, springsLean, byHand);
	assert(turnStates(end,13) < largestLean - 0.005);                                 % higher axis, less lean
	largestLean = turnStates(end,13);
end

%% TEST case: TireRelaxationLength: side forces that build up over a rolled distance
figNum = 20013;
titleString = sprintf('TEST case: TireRelaxationLength: side forces that build up over a rolled distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stepSteering = [0 0 0; 0.5 0 0; 0.501 0.03 0; 8 0.03 0];
turnCall = {[0 0 0 20 0 0], 0.005, [0 5], stepSteering, vehicleParameters};
[plainStates, t, ~, plainResults] = fcn_VD_dt14dofRK4(turnCall{:}, SpeedToHold=20);
% (1) Off is the same as no option, bit for bit
[offStates, ~, ~, offResults] = fcn_VD_dt14dofRK4(turnCall{:}, SpeedToHold=20, TireRelaxationLength=[], SteeringController=[]);
assert(isequal(offStates, plainStates) && isequal(offResults, plainResults) && ~isfield(offResults, 'TireForcesLateralSteady'));
% (2) A very short length is almost the same
shortStates = fcn_VD_dt14dofRK4(turnCall{:}, SpeedToHold=20, TireRelaxationLength=0.01);
assert(max(abs(shortStates(:,6) - plainStates(:,6))) < 0.01*max(abs(plainStates(:,6))));
% (3) The steady turn is the same
[states, ~, ~, results] = fcn_VD_dt14dofRK4(turnCall{:}, SpeedToHold=20, TireRelaxationLength="rollingRadius");
assert(max(abs(states(end,[5 6 13]) - plainStates(end,[5 6 13]))) < 1E-3*abs(plainStates(end,6)));
assert(isequal(results.Car.Vehicle.TireRelaxationLength, results.Car.Vehicle.Re(:)));
% (4) The force on the ground is the tire model's force passed through
% fcn_VD_tireRelaxation (a second source), at each wheel's rolling speed
rollingSpeeds = states(:,4) - states(:,6)*results.Car.Layout.Y';
for ith_wheel = [2 3]                                                   % the rear: not steered, so they roll along the car
	builtUp = fcn_VD_tireRelaxation(t, results.TireForcesLateralSteady(:,ith_wheel), results.Car.Vehicle.Re(ith_wheel), rollingSpeeds(:,ith_wheel));
	largestForce = max(abs(results.TireForcesLateral(:,ith_wheel)));
	assert(max(abs(builtUp - results.TireForcesLateral(:,ith_wheel))) < 0.01*largestForce);
end
% And in front it is behind: 63% of the way after one length, as the wheels are steered
[~, lengthRow] = min(abs(states(:,1) - states(101,1) - 0.32));
builtShare = results.TireForcesLateral(lengthRow,1)/results.TireForcesLateralSteady(102,1);
fprintf(1,'Front left, after 0.32 m: %.0f%% of the first steady force\n', 100*builtShare);
assert(builtShare > 0.5 && builtShare < 0.75);

%% TEST case: TireRelaxationLength on a washboard: no side force in the air, and it must be built up again
figNum = 20014;
titleString = sprintf('TEST case: TireRelaxationLength on a washboard: no side force in the air, and it must be built up again');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

washboard = fcn_VD_fillStandardRoadSurface('washboard', ReferencePath=[0 0; 120 0], PatchStart=10, PatchLength=80);
washboard.Friction = [];
washCall = {[5 0 0 35 0 0], 0.001, [0 2], [0 0 0; 0.5 0 0; 0.6 0.01 0; 8 0.01 0], vehicleParameters, 'RoadSurface', washboard, 'SpeedToHold', 35, ...
	'FrictionCoefficient', 0.5, 'TireRelaxationLength', "rollingRadius"};
[states, t, ~, results] = fcn_VD_dt14dofRK4(washCall{:});
assert(mean(results.IsAirborne(t > 0.7,:), 'all') > 0.1);               % the tires do leave the road
assert(~any(results.TireForcesLateral(results.IsAirborne)));
assert(all(hypot(results.TireForcesLateral, results.TireForcesLongitudinal) <= 0.5*results.TireForces*(1 + 1E-9) + 1E-9, 'all'));
% Right after a landing the tire model's force is there at once, the force on the ground is not
landings = find(diff(results.IsAirborne(:,1)) == -1 & t(2:end) > 1) + 2;
assert(numel(landings) > 20 && mean(abs(results.TireForcesLateral(landings,1))) < 0.5*mean(abs(results.TireForcesLateralSteady(landings,1))));
% A time step half as long changes little, at 35 m/s. (The waves pass 44 times a second)
fineStates = fcn_VD_dt14dofRK4(washCall{:}, 'InternalStep', 5E-4);
fprintf(1,'Steps of 1 and 0.5 ms: place %.1e m apart, yaw rate %.1e of %.3f rad/s\n', max(abs(states(:,1:2) - fineStates(:,1:2)), [], 'all'), ...
	max(abs(states(:,6) - fineStates(:,6))), max(states(:,6)));
assert(max(abs(states(:,1:2) - fineStates(:,1:2)), [], 'all') < 0.02);
assert(max(abs(states(:,6) - fineStates(:,6))) < 0.02*max(states(:,6)));

%% TEST case: SteeringController: a driver keeps the car on a path
figNum = 20015;
titleString = sprintf('TEST case: SteeringController: a driver keeps the car on a path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A lane change of 3 m. The same driver drives dt7dof much the same way
pathX = (0:0.5:200)';
lanePath = [pathX, 1.5*(1 + tanh((pathX - 50)/10))];
driver = struct('Type', 'lookAheadPID', 'ReferencePath', lanePath, 'Parameters', ...
	struct('LookAheadDistance', 15, 'ProportionalGain', 0.02, 'IntegralGain', 0.002, 'DerivativeGain', 0.002, 'MaxSteeringAngle', 0.5));
ignoredSteering = [0 0.3 0; 9 0.3 0];
[states, ~, inputsUsed, results] = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 8], ignoredSteering, vehicleParameters, SteeringController=driver, SpeedToHold=20);
% (This simple driver first overshoots by half a meter, and then comes back)
assert(abs(states(end,2) - 3) < 0.15 && max(abs(inputsUsed(:,1))) < 0.1);
assert(isequal(size(results.LateralOffset), [801 1]) && isequal(size(results.ControllerStates), [801 3]));
states7 = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 8], ignoredSteering, vehicleParameters, SteeringController=driver);
fprintf(1,'The same driver in dt7dof: at most %.3f m apart sideways\n', max(abs(states(:,2) - states7(:,9))));
assert(max(abs(states(:,2) - states7(:,9))) < 0.2);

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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

startTime = tic;
fastStates = fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 1], steering, vehicleParameters, FigNum=-1);
fprintf(1,'One simulated second takes %.2f s\n', toc(startTime));
assert(isequal(fastStates, fcn_VD_dt14dofRK4([0 0 0 20 0 0], 0.01, [0 1], steering, vehicleParameters)));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

	%% Fails because the states are in dt7dof's order, so the speed is 0
	fcn_VD_dt14dofRK4([20 0 0 0 0 0], 0.01, [0 1], straight, vehicleParameters);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
