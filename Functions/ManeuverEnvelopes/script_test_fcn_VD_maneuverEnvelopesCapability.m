% script_test_fcn_VD_maneuverEnvelopesCapability.m
% tests fcn_VD_maneuverEnvelopesCapability.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverCapability
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverCapability
%   % * First write (W040 step 3)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCapability
%   % * Renamed from script_test_fcn_VD_maneuverCapability (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCapability
%   % * Model="st2dof" cases 20005-20007 (hand calculation; the Prius
%   %   against the st2dof steady state and an RK4 run; oversteer);
%   %   bad calls for Model (W041)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCapability
%   % * The RK4 run's yaw rate read by name (heldRun.r), not by column
%   %   number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesCapability
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% DEMO case: the 2013 Prius from 6 m/s to 55 mph
figNum = 10001;
titleString = sprintf('DEMO case: Prius capability');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speeds = [5 6 20 30 55*0.44704];
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, FigNum=figNum);

% Check variable types
assert(isstruct(capability));
assert(isstring(capability.LimitedBy));

% Check variable sizes
assert(isequal(size(capability.MaxCurvature), [numel(speeds) 1]));
assert(isequal(size(capability.TimeToMaxCurvature), [numel(speeds) 1]));

% Check variable values
assert(capability.Wheelbase==vehicleParameters.DistancesWheelbase);
assert(all(capability.MaxCurvature <= capability.MaxCurvatureSteering));
assert(all(capability.MaxCurvature <= capability.MaxCurvatureFriction));
for ith_speed = 1:numel(speeds)
	fprintf(1,'   %6.2f m/s: largest curvature %.5f 1/m (radius %.1f m), limited by %s, %.2f deg, %.3f s to reach it\n', ...
		speeds(ith_speed), capability.MaxCurvature(ith_speed), 1/capability.MaxCurvature(ith_speed), ...
		capability.LimitedBy(ith_speed), capability.MaxUsableSteeringAngle(ith_speed)*180/pi, capability.TimeToMaxCurvature(ith_speed));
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

%% TEST case: hand calculation, L = 2.70 m, 30 deg, 30 deg/s, mu = 0.75
figNum = 20001;
titleString = sprintf('TEST case: hand calculation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% By hand (calculator, g = 9.81):
%   steering limit  tan(30 deg)/2.70           = 0.577350/2.70 = 0.213833 1/m
%   friction limit  0.75*9.81/U^2 = 7.3575/U^2:
%     U =  5 m/s:   7.3575/25        = 0.294300  -> steering wins: 0.213833
%     U =  6 m/s:   7.3575/36        = 0.204375  -> friction wins (just)
%     U = 20 m/s:   7.3575/400       = 0.018394
%     U = 30 m/s:   7.3575/900       = 0.008175
%     U = 55 mph = 24.5872 m/s: 7.3575/604.530 = 0.012171 (radius 82.2 m)
%   The two limits cross at U = sqrt(7.3575/0.213833) = 5.866 m/s.
%   Curvature rate  (30 deg/s)/2.70 = 0.523599/2.70 = 0.193925 1/m/s
%   At 55 mph: usable angle atan(2.70*0.0121707) = atan(0.0328609)
%   = 0.0328491 rad = 1.8821 deg, reached in 1.8821/30 = 0.06274 s.
testVehicle = struct('L', 2.70);
speeds = [5 6 20 30 24.5872];
capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, speeds);
expectedCurvature = [0.213833; 0.204375; 0.018394; 0.008175; 0.012171];
assert(max(abs(capability.MaxCurvature - expectedCurvature)) < 1E-6);
assert(isequal(capability.LimitedBy, ["steering";"friction";"friction";"friction";"friction"]));
assert(max(abs(capability.MaxCurvatureRate - 0.193925)) < 1E-6);
assert(abs(capability.MaxUsableSteeringAngle(5)*180/pi - 1.8821) < 1E-4);
assert(abs(capability.TimeToMaxCurvature(5) - 0.06274) < 1E-5);
% Lateral acceleration at the friction limit is mu g
assert(max(abs(capability.MaxLateralAcceleration(2:5) - 7.3575)) < 1E-9);

%% TEST case: a slower steering rate takes longer to reach the same curvature
figNum = 20002;
titleString = sprintf('TEST case: steering rate');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

capabilityFast = fcn_VD_maneuverEnvelopesCapability(testVehicle, 24.5872);
capabilitySlow = fcn_VD_maneuverEnvelopesCapability(testVehicle, 24.5872, MaxSteeringRate=3*pi/180);
assert(capabilityFast.MaxCurvature==capabilitySlow.MaxCurvature);
assert(abs(capabilitySlow.TimeToMaxCurvature - 10*capabilityFast.TimeToMaxCurvature) < 1E-12);
% By hand: 1.8821 deg at 3 deg/s = 0.6274 s
assert(abs(capabilitySlow.TimeToMaxCurvature - 0.6274) < 1E-4);

%% TEST case: a wet road lowers the friction limit, not the steering limit
figNum = 20003;
titleString = sprintf('TEST case: wet road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

capabilityWet = fcn_VD_maneuverEnvelopesCapability(testVehicle, [3 20], FrictionCoefficient=0.45);
assert(abs(capabilityWet.MaxCurvature(1) - 0.213833) < 1E-6);           % 0.45*9.81/9 = 0.4905: steering wins
assert(abs(capabilityWet.MaxCurvature(2) - 0.45*9.81/400) < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesCapability(struct('a',1), 10); ...
	@() fcn_VD_maneuverEnvelopesCapability(testVehicle, 0); ...
	@() fcn_VD_maneuverEnvelopesCapability(testVehicle, 10, MaxSteeringRate=-1); ...
	@() fcn_VD_maneuverEnvelopesCapability(testVehicle, 10, MaxSteeringAngle=pi/2); ...
	@() fcn_VD_maneuverEnvelopesCapability(testVehicle, 10, Model="dt7dof"); ...                 % not a model this function knows
	@() fcn_VD_maneuverEnvelopesCapability(testVehicle, 10, Model="st2dof"); ...                 % no cornering coefficients
	@() fcn_VD_maneuverEnvelopesCapability(struct('L',2.7,'TireFrontCorneringCoefficient',0, ...
		'TireRearCorneringCoefficient',10), 10, Model="st2dof")};                                 % a zero coefficient
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: st2dof by hand, L = 2.70 m, cf = 10, cr = 12.5 (understeer)
figNum = 20005;
titleString = sprintf('TEST case: st2dof hand calculation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% By hand (g = 9.81):
%   K = (1/9.81)(1/10 - 1/12.5) = 0.02/9.81 = 0.00203874 rad per m/s^2
%   At 20 m/s: L + K U^2 = 2.70 + 0.815494 = 3.515494 m
%     steering limit  (30 deg = 0.523599 rad)/3.515494 = 0.148940 1/m
%     friction limit  7.3575/400 = 0.01839375 1/m  -> friction wins
%     usable angle    3.515494 x 0.01839375 = 0.0646631 rad = 3.7049 deg
%     (kinematic: atan(2.70 x 0.01839375) = 0.0496224 rad = 2.8432 deg)
%   At 2 m/s: L + K U^2 = 2.70 + 0.008155 = 2.708155 m
%     steering limit 0.523599/2.708155 = 0.193342 1/m; friction 1.839 1/m -> steering wins
st2dofVehicle = struct('L', 2.70, 'TireFrontCorneringCoefficient', 10, 'TireRearCorneringCoefficient', 12.5);
capabilitySt2dof = fcn_VD_maneuverEnvelopesCapability(st2dofVehicle, [2 20], Model="st2dof");
assert(capabilitySt2dof.Model=="st2dof");
assert(abs(capabilitySt2dof.UndersteerGradient - 0.00203874) < 1E-8);
assert(isequal(capabilitySt2dof.LimitedBy, ["steering";"friction"]));
assert(abs(capabilitySt2dof.MaxCurvature(1) - 0.193342) < 1E-6);
assert(abs(capabilitySt2dof.MaxCurvature(2) - 0.01839375) < 1E-9);
assert(abs(capabilitySt2dof.MaxUsableSteeringAngle(2) - 0.0646631) < 1E-7);
assert(abs(capabilitySt2dof.MaxCurvatureRate(2) - 0.523599/3.515494) < 1E-6);
% The same vehicle as a kinematic bicycle needs less steering for the same curvature
capabilityKinematic = fcn_VD_maneuverEnvelopesCapability(st2dofVehicle, 20);
assert(capabilityKinematic.Model=="kinematic" && capabilityKinematic.UndersteerGradient==0);
assert(abs(capabilityKinematic.MaxUsableSteeringAngle - 0.0496224) < 1E-7);

%% TEST case: st2dof agrees with the model's own steady state and with an RK4 run (Prius, 55 mph)
figNum = 20006;
titleString = sprintf('TEST case: st2dof steady turn of the Prius at 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
U = 55*0.44704;
capabilityPrius = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, U, Model="st2dof");
capabilityPriusKinematic = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, U);
assert(capabilityPrius.LimitedBy=="friction");
steeringAngle = capabilityPrius.MaxUsableSteeringAngle;

% 1. The state-space model's steady state: 0 = A x + B(:,1) delta, curvature = r/U
[A, B] = fcn_VD_st2dofStateSpace(vehicleParameters, U);
steadyStates = -A\(B(:,1)*steeringAngle);
assert(abs(steadyStates(2)/U - capabilityPrius.MaxCurvature)/capabilityPrius.MaxCurvature < 1E-9);

% 2. A simulated run, steering held at that angle: the lateral acceleration settles at mu g
deltaT = 0.01;
[stateTrajectory, timeVector] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, [0 8], [0 steeringAngle; 8 steeringAngle], vehicleParameters, U, -1);
heldRun = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
lateralAccelerationEnd = U*heldRun.r(end);   % in a steady turn dV/dt = 0, so ay = U r
assert(abs(timeVector(end) - 8) < deltaT);
assert(abs(lateralAccelerationEnd - 0.75*9.81)/(0.75*9.81) < 0.01);

% 3. The kinematic angle is not enough for st2dof (its tires need slip)
steeringRatio = steeringAngle/capabilityPriusKinematic.MaxUsableSteeringAngle;
assert(steeringRatio > 1);
fprintf(1,'   K = %.5f rad per m/s^2; st2dof needs %.3f deg to reach mu g = %.2f m/s^2 (kinematic %.3f deg, x%.2f); RK4 ends at %.3f m/s^2\n', ...
	capabilityPrius.UndersteerGradient, steeringAngle*180/pi, 0.75*9.81, ...
	capabilityPriusKinematic.MaxUsableSteeringAngle*180/pi, steeringRatio, lateralAccelerationEnd);

%% TEST case: an oversteering vehicle has no steady turn above its critical speed
figNum = 20007;
titleString = sprintf('TEST case: st2dof oversteer and the critical speed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% By hand: cf = 12.5, cr = 10: K = -0.00203874; critical speed sqrt(2.70/0.00203874) = 36.39 m/s.
% At 20 m/s: L + K U^2 = 2.70 - 0.815494 = 1.884506 m, usable angle 1.884506 x 0.01839375 = 0.0346631 rad
oversteerVehicle = struct('L', 2.70, 'TireFrontCorneringCoefficient', 12.5, 'TireRearCorneringCoefficient', 10);
capabilityOversteer = fcn_VD_maneuverEnvelopesCapability(oversteerVehicle, [20 40], Model="st2dof");
assert(isequal(capabilityOversteer.LimitedBy, ["friction";"unstable"]));
assert(abs(capabilityOversteer.MaxUsableSteeringAngle(1) - 0.0346631) < 1E-7);
assert(isnan(capabilityOversteer.MaxCurvature(2)) && isnan(capabilityOversteer.MaxUsableSteeringAngle(2)));
% The friction limit itself does not depend on the model
assert(capabilityOversteer.MaxCurvatureFriction(2) == 0.75*9.81/1600);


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

capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, 20, FigNum=[]);
assert(abs(capability.MaxCurvature - 0.018394) < 1E-6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, 20, FigNum=-1);
assert(abs(capability.MaxCurvature - 0.018394) < 1E-6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, 20, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	capability = fcn_VD_maneuverEnvelopesCapability(testVehicle, 20, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% No wheelbase in the structure
	fcn_VD_maneuverEnvelopesCapability(struct('a',1), 10);
	% A speed of zero
	fcn_VD_maneuverEnvelopesCapability(struct('L',2.7), 0);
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
