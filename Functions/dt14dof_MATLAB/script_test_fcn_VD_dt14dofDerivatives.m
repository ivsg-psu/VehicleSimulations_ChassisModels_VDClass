% script_test_fcn_VD_dt14dofDerivatives.m
% tests fcn_VD_dt14dofDerivatives.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofDerivatives
%   % * First write (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofDerivatives
%   % * TEST 20009: the swing arms, against the work they do (W157)
%   % * TEST 20010: the roll centers, the same way (W197)
%   % * TEST 20011: side forces that build up over a rolled distance (W194)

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

%% DEMO case: 20 m/s, and the front wheels have just been steered to the left: what starts to move?
figNum = 10001;
titleString = sprintf('DEMO case: the front wheels have just been steered to the left: what starts to move?');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. The car: a 2013 Prius, with the default springs, dampers and wheels
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
car = fcn_VD_dt14dofParameters(vehicleParameters);

% 2. The states, 24 of them (fcn_VD_getStateNames("dt14dof")): all 0, but for the
%    speed U and the four wheels, which roll at that speed
states = zeros(24,1);
states(4) = 20;                                  % U, m/s
states(7:10) = 20./car.Vehicle.Re;               % each wheel's spin, rad/s

% 3. The inputs: the steering angle in rad, and a torque for each wheel in N*m
inputs = [2*pi/180 0 0 0 0];

% The call, exactly as you would type it (the road is level: zeros):
[dStatesDt, forces] = fcn_VD_dt14dofDerivatives(states, inputs, zeros(4,1), zeros(4,1), car);

fprintf(1,'Yaw acceleration %.1f rad/s^2 (to the left), roll acceleration %.1f rad/s^2 (right side down)\n', dStatesDt(6), dStatesDt(14));

% For automatic testing only: check the results
assert(isequal(size(dStatesDt), [24 1]));
assert(dStatesDt(5) > 0 && dStatesDt(6) > 0 && dStatesDt(14) > 0);
assert(all(forces.LateralForces([1 4]) > 0) && all(abs(forces.LateralForces([2 3])) < 1E-9));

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

%% TEST case: in a turn, the accelerations equal those from the car's energies in the fixed map frame
figNum = 20001;
titleString = sprintf('TEST case: in a turn, the accelerations equal those from the car''s energies in the fixed map frame');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A second derivation (Lagrange), with exact sines and cosines, in axes that do
% not turn (Sean, D350: the car's axes turn, so the equations need -r*V and
% +r*U, in the roll and pitch rows too). No grip and no dampers, since energies
% know neither; a = b, so that all centers of mass lie above each other
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
vehicle.a = vehicle.L/2; vehicle.b = vehicle.L/2;
car = fcn_VD_dt14dofParameters(vehicle, DampingRatios=0, TireDampingRatios=0, TravelLimits=[-Inf Inf]);
U = 20; V = -0.5; r = 0.4; Phi = 0.7;
% z, roll, pitch, the four wheels: large but real. No wheel is more than 1.6 cm up:
% there its tire would leave the road, and the energies let it pull instead
motion = [0.02 0.10 0.03 0.01 -0.01 0.01 0.01]';
rates  = [0.10 0.50 0.20 0.10 -0.20 0.10 0.20]';
sizes = [1 0.1 0.01];
largestDifferences = zeros(1,3);
wheelDifferences = zeros(1,3);
withoutFrameTerms = zeros(1,3);
for ith_size = 1:3
	q = [0; 0; Phi; sizes(ith_size)*motion];
	turn = [cos(Phi) -sin(Phi); sin(Phi) cos(Phi)];
	qDot = [turn*[U; V]; r; sizes(ith_size)*rates];
	mapAccelerations = fcn_INTERNAL_lagrange(q, qDot, car);
	along = turn'*mapAccelerations(1:2);
	exact = [along(1) + r*V; along(2) - r*U; mapAccelerations(3:10)];     % dU dV dr, then z roll pitch zt1..4
	states = [0; 0; Phi; U; V; r; U./vehicle.Re; reshape([q(4:10) qDot(4:10)]', 14, 1)];
	dStatesDt = fcn_VD_dt14dofDerivatives(states, zeros(1,5), zeros(4,1), zeros(4,1), car, FrictionCoefficient=1E-12);
	found = dStatesDt([4 5 6 12:2:24]);
	largestDifferences(ith_size) = max(abs(found(1:6) - exact(1:6)));
	wheelDifferences(ith_size) = max(abs(found(7:10) - exact(7:10)));
	% The same with r = 0 and V = 0: what the equations would give without the terms
	statesNoTurn = states; statesNoTurn(5:6) = 0;
	noTurn = fcn_VD_dt14dofDerivatives(statesNoTurn, zeros(1,5), zeros(4,1), zeros(4,1), car, FrictionCoefficient=1E-12);
	withoutFrameTerms(ith_size) = max(abs(noTurn([4 5 6 12:2:16]) - exact(1:6)));
end
fprintf(1,'Largest difference of the body''s accelerations from the energies: %.4f, %.4f, %.4f (m/s^2, rad/s^2); without the turning terms %.1f, %.1f, %.1f\n', largestDifferences, withoutFrameTerms);
fprintf(1,'The same of the wheels, up and down: %.4f, %.4f, %.5f m/s^2\n', wheelDifferences);
% What is left for the body are products of a rate and the yaw rate: they shrink
% with the motion
assert(largestDifferences(1) < 0.3 && largestDifferences(2) < 0.03 && largestDifferences(3) < 0.003);
% For the wheels, only that a leaning body comes 3 mm lower, 1 - cos of the
% angle, which presses on 39 kg: it shrinks with the square of the motion
assert(wheelDifferences(1) < 3 && wheelDifferences(2) < 0.03 && wheelDifferences(3) < 0.0003);
assert(all(withoutFrameTerms > 7.9));

%% TEST case: with the suspension at rest, the car accelerates as dt7dof
figNum = 20002;
titleString = sprintf('TEST case: with the suspension at rest, the car accelerates as dt7dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
vehicle = rmfield(vehicle, {'AeroDragFactor','RollingResistanceCoefficient'});       % dt14dof leaves these out
% Wheel masses in the same shares as the weight, so both cars have the same loads
car = fcn_VD_dt14dofParameters(vehicle, WheelMasses=78*[vehicle.b; vehicle.a; vehicle.a; vehicle.b]/vehicle.L);
omega = 20./vehicle.Re.*[0.98; 1; 1.01; 0.99];
inputs = [0.05 -100 50 20 -80];
states = zeros(24,1); states(3:10) = [0.3; 20; -0.4; 0.25; omega];
dStatesDt = fcn_VD_dt14dofDerivatives(states, inputs, zeros(4,1), zeros(4,1), car);
noSlope = struct('grade', 0, 'bank_angle', 0);
rates7 = fcn_VD_dt7dofDerivatives([20; -0.4; 0.25; omega; 0; 0; 0.3], inputs', vehicle, [0; 0], 0.75, noSlope, 'none');
hc = vehicle.h_cg;
% Along and across: of the whole car's center of mass, hc above the ground
assert(abs(dStatesDt(4) + hc*dStatesDt(16) - rates7(1)) < 1E-9);
assert(abs(dStatesDt(5) - hc*dStatesDt(14) - rates7(2)) < 1E-9);
assert(max(abs(dStatesDt(6:10) - rates7(3:7))) < 1E-9);
assert(max(abs(dStatesDt(1:3) - rates7(8:10))) < 1E-12);
% A steering angle per wheel gives the same as one for the front
eightInputs = [0.05 0 0 0.05 -100 50 20 -80];
assert(isequal(dStatesDt, fcn_VD_dt14dofDerivatives(states, eightInputs, zeros(4,1), zeros(4,1), car)));

%% TEST case: with small slips, the car turns as st2dof
figNum = 20003;
titleString = sprintf('TEST case: with small slips, the car turns as st2dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

steering = 2E-5; V = 1E-4; r = 1E-5;
% Each wheel rolls at the speed of the ground under it, slower on the inside of
% the turn: st2dof knows no spin, so no tire may push along the car here
states = zeros(24,1); states(4:10) = [20; V; r; (20 - car.Layout.Y*r)./vehicle.Re];
dStatesDt = fcn_VD_dt14dofDerivatives(states, [steering 0 0 0 0], zeros(4,1), zeros(4,1), car);
rates2 = fcn_VD_st2dofDerivatives([V r 0 0 0], steering, vehicleParameters, 20, -1);
assert(abs(dStatesDt(5) - hc*dStatesDt(14) - rates2(1)) < 0.01*abs(rates2(1)));
assert(abs(dStatesDt(6) - rates2(2)) < 0.01*abs(rates2(2)));

%% TEST case: left and right alike, it is the half-car that pitches
figNum = 20004;
titleString = sprintf('TEST case: left and right alike, it is the half-car that pitches');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The half-car has no lean term and does not move along: take the center of mass
% to the ground, and give the half-car half of the inertia the equations use
car = fcn_VD_dt14dofParameters(vehicleParameters);
car.Vehicle.h_cg = 0;
wheelsPart = car.Body.Mass*car.Body.HeightOfMassCenter^2 + sum(car.Corners.WheelMasses.*car.Corners.TireRadii.^2);
frontAndRear = [0.004; 0.3; -0.003; -0.2];
states = zeros(24,1);
states(4) = 20; states(7:10) = 20./car.Vehicle.Re;
states(11:16) = [0.01; -0.1; 0; 0; 0.015; 0.2];
states(17:24) = [frontAndRear; frontAndRear([3 4 1 2])];
road = [0.006; -0.002]; roadRates = [0.4; 0.1];
dStatesDt = fcn_VD_dt14dofDerivatives(states, zeros(1,5), road([1 2 2 1]), roadRates([1 2 2 1]), car);
halfCorners = fcn_VD_fillSuspensionCorners(car.Corners.BodyMasses(1:2));
halfBody = struct('Mass', car.Body.Mass/2, 'Inertia', (car.Body.PitchInertia + wheelsPart)/2, 'Arms', [-car.Vehicle.a; car.Vehicle.b]);
halfRates = fcn_VD_suspensionHalfCarDerivatives([0.01; -0.1; 0.015; 0.2; frontAndRear], road, roadRates, halfCorners, halfBody);
assert(max(abs(dStatesDt([11 12 15:20]) - halfRates)) < 1E-9);
assert(max(abs(dStatesDt([5 6 13 14]))) < 1E-9);                        % no turning, no roll

%% TEST case: front and rear alike, it is the half-car that rolls, with its anti-roll bar
figNum = 20005;
titleString = sprintf('TEST case: front and rear alike, it is the half-car that rolls, with its anti-roll bar');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
vehicle.a = vehicle.L/2; vehicle.b = vehicle.L/2;
car = fcn_VD_dt14dofParameters(vehicle, AntiRollStiffnesses=12000);
car.Vehicle.h_cg = 0;
leftAndRight = [0.004; 0.3; -0.003; -0.2];
states = zeros(24,1);
states(4) = 20; states(7:10) = 20./car.Vehicle.Re;
states(11:16) = [0.01; -0.1; 0.015; 0.2; 0; 0];
states(17:24) = leftAndRight([1 2 1 2 3 4 3 4]);
[dStatesDt, forces] = fcn_VD_dt14dofDerivatives(states, zeros(1,5), road([1 1 2 2]), roadRates([1 1 2 2]), car);
halfCorners = fcn_VD_fillSuspensionCorners(car.Corners.BodyMasses([1 4]));
halfBody = struct('Mass', car.Body.Mass/2, 'Inertia', (car.Body.RollInertia + wheelsPart)/2, 'Arms', vehicle.d/2*[1; -1], 'AntiRollStiffness', 12000);
[halfRates, halfForces] = fcn_VD_suspensionHalfCarDerivatives([0.01; -0.1; 0.015; 0.2; leftAndRight], road, roadRates, halfCorners, halfBody);
assert(max(abs(dStatesDt([11:14 17 18 23 24]) - halfRates)) < 1E-9);
assert(max(abs(forces.AntiRollForces - halfForces.AntiRollForces([1 1 2 2]))) < 1E-9);
% With bars that differ, each acts on its own axle: front at wheels 1 and 4
car.Body.AntiRollStiffnesses = [1000 5000];
[~, forces] = fcn_VD_dt14dofDerivatives(states, zeros(1,5), road([1 1 2 2]), roadRates([1 1 2 2]), car);
assert(max(abs(forces.AntiRollForces([2 3]) - 5*forces.AntiRollForces([1 4]))) < 1E-9);

%% TEST case: a mirrored car moves in the mirrored way
figNum = 20006;
titleString = sprintf('TEST case: a mirrored car moves in the mirrored way');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

car = fcn_VD_dt14dofParameters(vehicleParameters, AntiRollStiffnesses=[8000 4000]);
rng(3);
states = [0; 0; 0.2; 20; -0.4; 0.25; 20./car.Vehicle.Re.*(1 + 0.02*randn(4,1)); [0.01; 0.1; 0.03; 0.2; 0.01; 0.1].*randn(6,1); repmat([0.005; 0.2], 4, 1).*randn(8,1)];
roadHeights = 0.005*randn(4,1); roadRates = 0.2*randn(4,1); torques = 100*randn(1,4);
swap = [4 3 2 1];                                                       % FL with FR, RL with RR
signs = [1; -1; -1; 1; -1; -1; ones(6,1); -1; -1; 1; 1];
mirrored = signs.*states(1:16);
mirrored(7:10) = states(6 + swap);
wheels = reshape(states(17:24), 2, 4);
mirrored = [mirrored; reshape(wheels(:,swap), 8, 1)];
rates = fcn_VD_dt14dofDerivatives(states, [0.03 torques], roadHeights, roadRates, car);
mirroredRates = fcn_VD_dt14dofDerivatives(mirrored, [-0.03 torques(swap)], roadHeights(swap), roadRates(swap), car);
expected = signs.*rates(1:16);
expected(7:10) = rates(6 + swap);
wheels = reshape(rates(17:24), 2, 4);
expected = [expected; reshape(wheels(:,swap), 8, 1)];
assert(max(abs(mirroredRates - expected)) < 1E-9);

%% TEST case: a tire in the air has no grip, and gives no NaN
figNum = 20007;
titleString = sprintf('TEST case: a tire in the air has no grip, and gives no NaN');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for slipFactor = [1 0.9]                                                % rolling freely, and braked
	states = zeros(24,1); states(4) = 20; states(7:10) = slipFactor*20./car.Vehicle.Re;
	states(17) = 0.1;                                                   % the front left wheel, 10 cm up
	[rates, forces] = fcn_VD_dt14dofDerivatives(states, zeros(1,5), zeros(4,1), zeros(4,1), car);
	assert(all(isfinite(rates)));
	assert(forces.TireForces(1) == 0 && abs(forces.LongitudinalForces(1)) < 1E-9 && abs(forces.LateralForces(1)) < 1E-9);
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20008;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodCall = {states, zeros(1,5), zeros(4,1), zeros(4,1), car};
badInputs = {1, zeros(10,1), 'states'; 2, zeros(1,4), 'inputs'; 3, 0, 'road'; 5, struct('Vehicle', 1), 'car'};
for ith_call = 1:size(badInputs, 1)
	badCall = goodCall;
	badCall{badInputs{ith_call,1}} = badInputs{ith_call,2};
	foundIdentifier = 'no error';
	try
		fcn_VD_dt14dofDerivatives(badCall{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_dt14dofDerivatives:' badInputs{ith_call,3}]), ...
		'Bad call %d gave "%s"', ith_call, foundIdentifier);
end

%% TEST case: the swing arms push as the work of a small turn about their pivot says
figNum = 20009;
titleString = sprintf('TEST case: the swing arms push as the work of a small turn about their pivot says');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A second way to the ratios: turn the arm by a tiny angle about its pivot. The
% point where the tire's force works moves along the car by dx, and the wheel up by
% dz. The arm is stiff and loses no energy, so force*dx = (force up on the wheel)*dz.
% Braked, and on a solid axle, the wheel turns with the arm: the point is on the
% road. A shaft-driven wheel does not: the point is the wheel's center
pivots = [1.5 0.45; 1.2 0.5];
kinds = ["independent" "solid"];
car = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=pivots, AxleKinds=kinds);
carWithout = fcn_VD_dt14dofParameters(vehicleParameters);
tinyAngle = 1E-7;
turnArm = [cos(tinyAngle) -sin(tinyAngle); sin(tinyAngle) cos(tinyAngle)];
axles = [1 2 2 1];                                                      % of the wheels FL RL RR FR
for slipFactor = [0.98 1.02]                                            % braked, then driven
	states = zeros(24,1); states(4) = 20; states(7:10) = slipFactor*20./car.Vehicle.Re;
	[rates, forces] = fcn_VD_dt14dofDerivatives(states, zeros(1,5), zeros(4,1), zeros(4,1), car);
	[ratesWithout, forcesWithout] = fcn_VD_dt14dofDerivatives(states, zeros(1,5), zeros(4,1), zeros(4,1), carWithout);
	expectedForces = zeros(4,1);                                        % up on the body
	for ith_wheel = 1:4
		axle = axles(ith_wheel);
		towardMiddle = 2*axle - 3;                                      % -1: front, the pivot is behind
		pivot = [towardMiddle*pivots(axle,1); pivots(axle,2)];          % from the point on the road
		forcePoint = [0; 0];
		if slipFactor > 1 && kinds(axle) == "independent"
			forcePoint = [0; car.Vehicle.Re(ith_wheel)];
		end
		moved = turnArm*(forcePoint - pivot) - (forcePoint - pivot);
		expectedForces(ith_wheel) = -forces.LongitudinalForces(ith_wheel)*moved(1)/moved(2);
	end
	assert(all(abs(forces.ArmForces) > 50) && max(abs(forces.ArmForces - expectedForces)) < 1E-3);
	% They push the body and the wheels against each other, and change nothing along
	% the ground but through the pitch: with them, body and wheels together rise alike
	masses = [car.Body.Mass; car.Corners.WheelMasses];
	assert(abs(masses'*(rates([12 18:2:24]) - ratesWithout([12 18:2:24]))) < 1E-8);
	assert(max(abs(rates(6:10) - ratesWithout(6:10))) < 1E-12 && ~any(forcesWithout.ArmForces));
end
% A car structure without the field Arms, as from before it, has none
assert(isequal(ratesWithout, fcn_VD_dt14dofDerivatives(states, zeros(1,5), zeros(4,1), zeros(4,1), rmfield(carWithout, 'Arms'))));

%% TEST case: roll centers above the road: the arms push, and do no work
figNum = 20010;
titleString = sprintf('TEST case: roll centers above the road: the arms push, and do no work');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A rear axle's arms with their roll center 0.2 m up, in front 0.1 m. Whatever the
% car does, the arms only pass forces on. So what they do on body and wheel (their
% push times the rate at which the spring gets longer) is what the tire's side force
% does over the extra sideways motion they give it
heights = [0.1 0.2];
centerCar = fcn_VD_dt14dofParameters(vehicleParameters, RollCenterHeights=heights);
plainCar = fcn_VD_dt14dofParameters(vehicleParameters);
rng(5);
states = zeros(24,1); states(3:10) = [0.2; 20; -0.3; 0.2; 20./plainCar.Vehicle.Re];
states(11:16) = [0.01; 0.1; 0.02; 0.2; 0.01; 0.1].*randn(6,1);
states(17:24) = repmat([0.003; 0.2], 4, 1).*randn(8,1);
[centerRates, centerForces] = fcn_VD_dt14dofDerivatives(states, [0.03 0 0 0 0], zeros(4,1), zeros(4,1), centerCar);
[~, plainForces] = fcn_VD_dt14dofDerivatives(states, [0.03 0 0 0 0], zeros(4,1), zeros(4,1), plainCar);
x = plainCar.Layout.X; y = plainCar.Layout.Y;
rateLonger = states(12) + y*states(14) - x*states(16) - states(18:2:24);
sidewaysSpeed = -20*(plainForces.SlipAngles - centerForces.SlipAngles);                 % m/s to the left, at 20 m/s
steering = [0.03; 0; 0; 0.03];
forceAcross = centerForces.LongitudinalForces.*sin(steering) + centerForces.LateralForces.*cos(steering);
assert(max(abs(sidewaysSpeed)) > 0.01 && max(abs(centerForces.ArmForces)) > 50);
assert(max(abs(centerForces.ArmForces.*rateLonger - forceAcross.*sidewaysSpeed)) < 1E-9);
% The side force of a left and a right wheel passes through the axle's roll center:
% about a point there, the force and the push together have no moment
centers = [0.1; 0.2; 0.2; 0.1];
assert(max(abs(centerForces.ArmForces.*y + forceAcross.*centers)) < 1E-9);
assert(all(isfinite(centerRates)));

%% TEST case: side forces as states: they push the car, and change by the rolled distance
figNum = 20011;
titleString = sprintf('TEST case: side forces as states: they push the car, and change by the rolled distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% In a turn, with every tire on the road and a little drive at the front
plainCar = fcn_VD_dt14dofParameters(vehicleParameters);
relaxedCar = plainCar;
relaxedCar.Vehicle.TireRelaxationLength = 0.4;                          % m
turning = zeros(24,1); turning(4:6) = [20; -0.3; 0.2]; turning(7:10) = [20.2; 20; 20; 20.2]./plainCar.Vehicle.Re;
turnInputs = [0.03 0 0 0 0];
level = {zeros(4,1), zeros(4,1)};
[plainRates, plainForces] = fcn_VD_dt14dofDerivatives(turning, turnInputs, level{:}, plainCar);
% (1) With side forces that have already built up, the same rates, and they stay
[rates, forces] = fcn_VD_dt14dofDerivatives([turning; plainForces.LateralForces], turnInputs, level{:}, relaxedCar);
assert(isequal(size(rates), [28 1]) && isequal(rates(1:24), plainRates) && ~any(rates(25:28)));
assert(isequal(forces.LateralForcesSteady, plainForces.LateralForces) && ~isfield(plainForces, 'LateralForcesSteady'));
% (2) From nothing, no side force yet, and each grows by rolling speed/length times what
% is missing (each wheel's own rolling speed, by hand)
[rates, forces] = fcn_VD_dt14dofDerivatives([turning; zeros(4,1)], turnInputs, level{:}, relaxedCar);
rollingSpeeds = 20 - plainCar.Layout.Y*0.2;
rollingSpeeds([1 4]) = rollingSpeeds([1 4])*cos(0.03) + (-0.3 + plainCar.Vehicle.a*0.2)*sin(0.03);
assert(~any(forces.LateralForces) && max(abs(rates(25:28) - rollingSpeeds/0.4.*plainForces.LateralForces)) < 1E-8);
% (3) Never more than friction and load leave beside the force along the wheel, and none in the air
turning(17) = 0.1;                                                      % the front left wheel, 10 cm up
[rates, forces] = fcn_VD_dt14dofDerivatives([turning; 1E5*ones(4,1)], turnInputs, level{:}, relaxedCar, FrictionCoefficient=0.5);
assert(forces.TireForces(1) == 0 && forces.LateralForces(1) == 0 && abs(rates(25)) < 1E-9);
assert(max(abs(hypot(forces.LateralForces, forces.LongitudinalForces) - 0.5*forces.TireForces)) < 1E-9);
% (4) Without the length, a message says what is missing
foundIdentifier = 'no error';
try
	fcn_VD_dt14dofDerivatives([turning; zeros(4,1)], turnInputs, level{:}, plainCar);
catch errorStruct
	foundIdentifier = errorStruct.identifier;
end
assert(strcmp(foundIdentifier, 'fcn_VD_dt14dofDerivatives:relaxation'));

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

fastRates = fcn_VD_dt14dofDerivatives(goodCall{:}, 'FigNum', -1);
assert(isequal(fastRates, fcn_VD_dt14dofDerivatives(goodCall{:})));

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

	%% Fails because the states are those of dt7dof
	fcn_VD_dt14dofDerivatives(zeros(10,1), zeros(1,5), zeros(4,1), zeros(4,1), car);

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

%% fcn_INTERNAL_lagrange
function accelerations = fcn_INTERNAL_lagrange(q, qDot, car)
% The accelerations of q = [X Y Phi z roll pitch zt1..zt4] from the car's kinetic
% and potential energy: M*accelerations = dL/dq - (how the momenta change because
% q changes). The energies' slopes come from small steps
smallStep = 1E-5;
numCoordinates = 10;
M = zeros(numCoordinates);
slopes = zeros(numCoordinates,1);
momentumRates = zeros(numCoordinates,1);
I = eye(numCoordinates);
T = @(q, qDot) fcn_INTERNAL_kineticEnergy(q, qDot, car);
L = @(q) T(q, qDot) - fcn_INTERNAL_potentialEnergy(q, car);
for i = 1:numCoordinates
	slopes(i) = (L(q + smallStep*I(:,i)) - L(q - smallStep*I(:,i)))/(2*smallStep);
	momentum = @(q) (T(q, qDot + I(:,i)) - T(q, qDot - I(:,i)))/2;       % exact: T is quadratic in qDot
	momentumRates(i) = (momentum(q + smallStep*qDot) - momentum(q - smallStep*qDot))/(2*smallStep);
	for j = 1:numCoordinates
		M(i,j) = T(q, I(:,i) + I(:,j)) - T(q, I(:,i)) - T(q, I(:,j));
	end
end
accelerations = M\(slopes - momentumRates);
end % Ends fcn_INTERNAL_lagrange

%% fcn_INTERNAL_kineticEnergy
function energy = fcn_INTERNAL_kineticEnergy(q, qDot, car)
% Of the body and the four wheels, which lean with it, in the fixed map frame
roll = q(5); pitch = q(6); yawRate = qDot(3);
turn = [cos(q(3)) -sin(q(3)); sin(q(3)) cos(q(3))];
speedSquared = @(x, y, h) sum((qDot(1:2) + turn*([h*cos(pitch)*qDot(6); -h*cos(roll)*qDot(5)] + yawRate*[-(y - h*sin(roll)); x + h*sin(pitch)])).^2);
wheelMasses = car.Corners.WheelMasses; x = car.Layout.X; y = car.Layout.Y;
bodyYawInertia = car.Vehicle.Izz - sum(wheelMasses.*(x.^2 + y.^2));
energy = car.Body.Mass/2*(speedSquared(0, 0, car.Body.HeightOfMassCenter) + qDot(4)^2) + car.Body.RollInertia/2*qDot(5)^2 ...
	+ car.Body.PitchInertia/2*qDot(6)^2 + bodyYawInertia/2*yawRate^2 + sum(wheelMasses/2.*qDot(7:10).^2);
for ith_wheel = 1:4
	energy = energy + wheelMasses(ith_wheel)/2*speedSquared(x(ith_wheel), y(ith_wheel), car.Corners.TireRadii(ith_wheel));
end
end % Ends fcn_INTERNAL_kineticEnergy

%% fcn_INTERNAL_potentialEnergy
function energy = fcn_INTERNAL_potentialEnergy(q, car)
% Of the weights, the springs and the tires. A leaning body comes lower by its
% height times (1 - cos), and so do the wheels, which lean with it
corners = car.Corners; roll = q(5); pitch = q(6); wheelHeights = q(7:10);
g = corners.Gravity;
lower = (1 - cos(roll)) + (1 - cos(pitch));
elongations = q(4) + car.Layout.Y*sin(roll) - car.Layout.X*sin(pitch) + car.Body.HeightOfMassCenter*lower - wheelHeights;
energy = car.Body.Mass*g*q(4) + sum(corners.WheelMasses*g.*(wheelHeights - corners.TireRadii*lower)) ...
	+ sum(corners.SpringRates/2.*elongations.^2 - corners.SuspensionRestForces.*elongations) ...
	+ sum(corners.TireStiffnesses/2.*wheelHeights.^2 - corners.TireRestForces.*wheelHeights);
end % Ends fcn_INTERNAL_potentialEnergy
