% script_test_fcn_VD_planSpeedFrictionLimited.m
% tests fcn_VD_planSpeedFrictionLimited: the fastest speed along a path
% that the tires allow (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_planSpeedFrictionLimited
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_planSpeedFrictionLimited
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a straight, a 50 m half circle, a straight back
figNum = 10001;
titleString = sprintf('DEMO case: brake before the curve, speed up out of it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
radius = 50;
theta = (1:1:floor(pi*radius))'/radius;
referencePath = [(-300:0)' zeros(301,1); radius*[sin(theta) 1-cos(theta)]; (0:-1:-300)' 2*radius*ones(301,1)];
speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, FigNum=figNum);
fprintf(1,'   %.1f s, top %.1f m/s, %.1f m/s in the curve (tire limit %.1f m/s)\n', speedPlan.PlanTime, max(speedPlan.Speed), ...
	min(speedPlan.Speed(speedPlan.Station > 320 & speedPlan.Station < 430)), sqrt(speedPlan.AccelerationLimit*radius));
middleOfCurve = speedPlan.Station > 340 & speedPlan.Station < 410;
assert(all(abs(speedPlan.Speed(middleOfCurve) - sqrt(0.85*0.75*9.81*radius)) < 0.5));   % sqrt(aGrip * R)
assert(max(speedPlan.Speed) > 25);                                                      % faster on the straights
assert(speedPlan.Speed(1) == 2 && speedPlan.Speed(end) == 2);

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
close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: on a straight, the plan is a known triangle or trapezoid
figNum = 20001;
titleString = sprintf('TEST case: a straight 400 m: speed up at the grip, then brake at the grip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicleParameters.EnginePeakHorsepower = 1E6;   % power never limits here
straightPath = [(0:400)' zeros(401,1)];
plan = fcn_VD_planSpeedFrictionLimited(straightPath, vehicleParameters, FrictionCoefficient=0.5, FrictionUse=1, StartSpeed=0, EndSpeed=0, MaxSpeed=100);
aGrip = 0.5*9.81;
assert(abs(plan.AccelerationLimit - aGrip) < 1E-12);
assert(abs(max(plan.Speed) - sqrt(2*aGrip*200)) < 0.5);          % peak at the middle, v^2 = 2 a s
assert(abs(plan.PlanTime - 2*sqrt(2*200/aGrip)) < 0.5);          % t = 2 sqrt(2 s / a)
assert(max(abs(plan.Curvature)) < 1E-9 && plan.SmoothingShift < 1E-9);
assert(max(abs(plan.Path - straightPath), [], 'all') < 1E-9);     % smoothing moves nothing on a straight, ends included
% Capped in the middle by MaxSpeed
cappedPlan = fcn_VD_planSpeedFrictionLimited(straightPath, vehicleParameters, FrictionCoefficient=0.5, FrictionUse=1, StartSpeed=0, EndSpeed=0, MaxSpeed=20);
assert(max(cappedPlan.Speed) == 20 && cappedPlan.PlanTime > plan.PlanTime);
% The engine limits the speeding up at high speed: P = F U
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
powerPlan = fcn_VD_planSpeedFrictionLimited(straightPath, vehicleParameters, FrictionCoefficient=1, FrictionUse=1, StartSpeed=0, EndSpeed=0, MaxSpeed=100);
assert(max(powerPlan.Speed) < sqrt(2*9.81*200) - 1);             % less than grip alone would give

%% TEST case: speed limits are kept; less friction is slower everywhere
figNum = 20002;
titleString = sprintf('TEST case: speed limits and friction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
theta = (0:300)'/100;
curvePath = 100*[sin(theta) 1-cos(theta)];
limits = nan(301,1);
limits(1:150) = 10;
limitedPlan = fcn_VD_planSpeedFrictionLimited(curvePath, vehicleParameters, SpeedLimits=limits);
assert(all(limitedPlan.Speed(1:150) <= 10 + 1E-9) && max(limitedPlan.Speed(151:end)) > 10);
dryPlan = fcn_VD_planSpeedFrictionLimited(curvePath, vehicleParameters);
icePlan = fcn_VD_planSpeedFrictionLimited(curvePath, vehicleParameters, FrictionCoefficient=0.1);
assert(all(icePlan.Speed <= dryPlan.Speed + 1E-9) && icePlan.PlanTime > 1.5*dryPlan.PlanTime);
assert(all(dryPlan.Curvature(50:250) > 0.009 & dryPlan.Curvature(50:250) < 0.011));   % 1/100 m, turning left

%% TEST case: agrees with the older planner, fcn_VD_computeSpeedProfile
figNum = 20003;
titleString = sprintf('TEST case: the same plan as fcn_VD_computeSpeedProfile (Gao), where both apply');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Written separately (A. Batchu, RK4 in distance), so it is a second
% source: flat road, one friction, and engine power made too large to matter
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicleParameters.EnginePeakHorsepower = 1E6;
radius = 50;
theta = (1:1:floor(pi*radius))'/radius;
referencePath = [(-300:0)' zeros(301,1); radius*[sin(theta) 1-cos(theta)]; (0:-1:-300)' 2*radius*ones(301,1)];
plan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, MaxSpeed=40);
road = struct('s', plan.Station, 'kappa', plan.Curvature);
plannerSettings = struct('U_posted', 40, 'U_initial', 2, 'U_terminal', 2, 'lambda', 0.85, 'g', 9.81);
olderSpeed = fcn_VD_computeSpeedProfile(road, 0.75*ones(size(plan.Station)), plannerSettings, -1);
largestGap = max(abs(plan.Speed - olderSpeed));
fprintf(1,'   largest gap between the two planners: %.3f m/s (speeds up to %.1f m/s)\n', largestGap, max(plan.Speed));
assert(largestGap < 0.5);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
straightPath = [(0:200)' zeros(201,1)];
slowPlan = fcn_VD_planSpeedFrictionLimited(straightPath, vehicleParameters, FigNum=[]);
fastPlan = fcn_VD_planSpeedFrictionLimited(straightPath, vehicleParameters, FigNum=-1);
assert(isequal(slowPlan.Speed, fastPlan.Speed));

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% Fail conditions
if 1==0
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');

	%% Friction use above 1
	fcn_VD_planSpeedFrictionLimited([(0:20)' zeros(21,1)], vehicleParameters, FrictionUse=1.2);

	%% A path with a NaN row
	fcn_VD_planSpeedFrictionLimited([(0:20)' [NaN; zeros(20,1)]], vehicleParameters);

	%% Speed limits that do not match the path
	fcn_VD_planSpeedFrictionLimited([(0:20)' zeros(21,1)], vehicleParameters, SpeedLimits=[10 10]);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
