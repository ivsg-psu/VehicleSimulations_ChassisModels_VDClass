% script_test_fcn_VD_controllerDriverSpeedPlan.m
% tests fcn_VD_controllerDriverSpeedPlan: a driver speed controller that
% follows a speed plan along a path (W096).

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedPlan
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedPlan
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

%% DEMO case: one step, just before a slow stretch
figNum = 10001;
titleString = sprintf('DEMO case: looking ahead to a slow stretch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
station = (0:200)';
speedPlan = struct('Path', [station zeros(201,1)], 'Station', station, 'Speed', [20*ones(100,1); 10*ones(101,1)]);
parameters = fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan);
[totalTorque, states, outputs] = fcn_VD_controllerDriverSpeedPlan(struct('X', 85, 'Y', 1, 'U', 20), 80, parameters, 0.01, FigNum=figNum);
fprintf(1,'   at %.0f m and 20 m/s, 15 m before the slow stretch: target %.0f m/s, torque %.0f N-m (braking)\n', outputs.Station, outputs.TargetSpeed, totalTorque);
assert(states == 86 && outputs.Station == 85 && outputs.PathIndex == 86);
assert(outputs.TargetSpeed == 10 && totalTorque < 0);   % 20 m of preview sees the slow stretch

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

%% TEST case: preview, search forward only, and the end of the path
figNum = 20001;
titleString = sprintf('TEST case: the target and the place on the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
station = (0:200)';
speedPlan = struct('Path', [station zeros(201,1)], 'Station', station, 'Speed', [20*ones(100,1); 10*ones(101,1)]);
parameters = fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan, PreviewTime=0.5);
[~, ~, early] = fcn_VD_controllerDriverSpeedPlan(struct('X', 85, 'Y', 0, 'U', 20), 1, parameters, 0.01);
assert(early.TargetSpeed == 20);                        % 10 m of preview does not reach it yet
[~, farBack] = fcn_VD_controllerDriverSpeedPlan(struct('X', 10, 'Y', 0, 'U', 20), 50, parameters, 0.01);
assert(farBack == 50);                                  % never searches backward
[~, all_] = fcn_VD_controllerDriverSpeedPlan(struct('X', 150, 'Y', 0, 'U', 20), [], parameters, 0.01);
assert(all_ == 151);                                    % [] searches the whole path
[endTorque, ~, ending] = fcn_VD_controllerDriverSpeedPlan(struct('X', 199.8, 'Y', 0, 'U', 2), 195, parameters, 0.01);
assert(ending.TargetSpeed == 0 && endTorque < 0);       % stop at the end
% The "defaults" call needs a plan
try
	fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters);
	error('script_test:noError', 'A missing plan was accepted.');
catch thisError
	assert(strcmp(thisError.identifier, 'fcn_VD_controllerDriverSpeedPlan:defaults'));
end

%% TEST case: dt7dof drives a straight and a curve as fast as the tires allow
figNum = 20002;
titleString = sprintf('TEST case: dt7dof follows the plan through a 50 m curve');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
radius = 50;
theta = (1:1:floor(pi*radius))'/radius;
referencePath = [(-200:0)' zeros(201,1); radius*[sin(theta) 1-cos(theta)]; (0:-1:-100)' 2*radius*ones(101,1)];
speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters);
torqueController = struct('Function', @fcn_VD_controllerDriverSpeedPlan, 'InitialStates', 1, ...
	'Parameters', fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan));
steeringController = struct('Type', 'lookAheadP', 'ReferencePath', speedPlan.Path, ...
	'Parameters', struct('LookAheadDistance', 15, 'ProportionalGain', 0.08, 'MaxSteeringAngle', 30*pi/180));
endTime = ceil(1.3*speedPlan.PlanTime + 15);
[states, times, ~, results] = fcn_VD_dt7dofRK4([2 0 0 speedPlan.Path(1,:) 0], 0.01, [0 endTime], [0 0 0; endTime 0 0], ...
	vehicleParameters, StopSpeed=0.3, SteeringController=steeringController, TorqueController=torqueController, FigNum=-1);
car = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
pathDistance = zeros(numel(times),1);
for ith_row = 1:10:numel(times)
	pathDistance(ith_row) = min(hypot(speedPlan.Path(:,1) - car.X(ith_row), speedPlan.Path(:,2) - car.Y(ith_row)));
end
fprintf(1,'   plan %.1f s, driven %.1f s; top %.1f m/s; at most %.2f m off the path; end: %s\n', speedPlan.PlanTime, times(end), ...
	max(car.U), max(pathDistance), results.EndReason);
assert(max(pathDistance) < 1.5);
assert(hypot(car.X(end) - speedPlan.Path(end,1), car.Y(end) - speedPlan.Path(end,2)) < 10);   % got there, and stopped
assert(times(end) < 1.4*speedPlan.PlanTime + 5);
assert(max(car.U) > 15);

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
station = (0:50)';
speedPlan = struct('Path', [station zeros(51,1)], 'Station', station, 'Speed', 15*ones(51,1));
parameters = fcn_VD_controllerDriverSpeedPlan("defaults", vehicleParameters, speedPlan);
vehicleState = struct('X', 10, 'Y', 0, 'U', 14, 'V', 0, 'r', 0, 'Phi', 0);
slowTorque = fcn_VD_controllerDriverSpeedPlan(vehicleState, 1, parameters, 0.01, FigNum=[]);
fastTorque = fcn_VD_controllerDriverSpeedPlan(vehicleState, 1, parameters, 0.01, FigNum=-1);
assert(slowTorque == fastTorque && slowTorque > 0);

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
	%% A vehicle state without a position
	fcn_VD_controllerDriverSpeedPlan(struct('U', 10), 1, struct(), 0.01);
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
