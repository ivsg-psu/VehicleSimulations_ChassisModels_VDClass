% script_test_fcn_VD_controllerDriverSpeedPlannedTorque.m
% tests fcn_VD_controllerDriverSpeedPlannedTorque: the torque that cancels
% a coasting pilot run's slowing (W058, D082, D083).

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedPlannedTorque
%   % * First write (W058). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedPlannedTorque
%   % * States read by name (pilotRun.U), not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverSpeedPlannedTorque
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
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
% Figures start with 1 (1XXXXXX: DEMO cases)
%% DEMO case: hold 25 m/s through the sharp lane change of Workflow 3a/3b
figNum = 10001;
titleString = sprintf('DEMO case: hold 25 m/s through a sharp lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The case of Workflow 3a and 3b (D075): 45 m lane change at 25 m/s,
% dt7dof, mu 0.75, the look-ahead P setting of 3a. Coasting, the car loses
% about 2 m/s; with the planned torque it holds within 0.2 m/s.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speed = 25;
times = (0:0.01:8)';
referencePath = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=45, FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 120*[1 0]];
laneController = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', speed*0.75, 'ProportionalGain', 10^-1.25, 'MaxSteeringAngle', 30*pi/180));
[pilotStates, pilotTimes, ~, pilotResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], 0.01, [0 8], ...
	[times zeros(size(times)) zeros(size(times))], vehicleParameters, SteeringController=laneController, FigNum=-1);
pilotRun = fcn_VD_statesToStruct(pilotStates, 'dt7dof', FigNum=-1);   % the states by name
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(pilotTimes, pilotRun.U, pilotResults.Vehicle, ...
	OutputTimes=times, FigNum=figNum);
heldStates = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], 0.01, [0 8], ...
	[torqueSchedule(:,1) zeros(size(times)) torqueSchedule(:,2)], vehicleParameters, SteeringController=laneController, FigNum=-1);
heldRun = fcn_VD_statesToStruct(heldStates, 'dt7dof', FigNum=-1);
fprintf(1,'   coasting: %.2f to %.2f m/s; with the planned torque: %.2f to %.2f m/s (peak torque %.0f N-m)\n', ...
	min(pilotRun.U), max(pilotRun.U), min(heldRun.U), max(heldRun.U), max(torqueSchedule(:,2)));
assert(isequal(size(torqueSchedule), [numel(times) 2]));
assert(min(pilotRun.U) < speed - 1);          % coasting loses more than 1 m/s
assert(max(abs(heldRun.U - speed)) < 0.2);    % the plan holds within 0.2 m/s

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
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: a steady slowing gives a steady torque, m * Re * deceleration
figNum = 20001;
titleString = sprintf('TEST case: steady slowing gives m Re a');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1400, 'Re', [0.3; 0.3; 0.3; 0.3]);
times = (0:0.01:4)';
pilotSpeeds = 25 - 0.5*times;    % slowing at 0.5 m/s^2
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, pilotSpeeds, vehicle);
% Away from the ends (where the moving average is one-sided), exact
inner = 14:numel(times)-13;
assert(max(abs(torqueSchedule(inner,2) - 1400*0.3*0.5)) < 1E-6);
assert(isequal(torqueSchedule(:,1), times));

%% TEST case: a steady speed needs no torque
figNum = 20002;
titleString = sprintf('TEST case: steady speed, no torque');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

times = (0:0.01:2)';
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, 20*ones(size(times)), struct('m', 1400, 'Re', 0.3));
assert(all(torqueSchedule(:,2) == 0));

%% TEST case: the standard vehicle structure gives the same as the brush structure
figNum = 20003;
titleString = sprintf('TEST case: standard structure = brush structure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
brushVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
times = (0:0.01:2)';
pilotSpeeds = 25 - 0.3*times.^2;
fromStandard = fcn_VD_controllerDriverSpeedPlannedTorque(times, pilotSpeeds, vehicleParameters);
fromBrush = fcn_VD_controllerDriverSpeedPlannedTorque(times, pilotSpeeds, brushVehicle);
assert(isequal(fromStandard, fromBrush));

%% TEST case: output times; a pilot run that ended early is carried on in a straight line
figNum = 20004;
titleString = sprintf('TEST case: output times and a short pilot run');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1000, 'Re', 0.25);
pilotTimes = (0:0.01:3)';
pilotSpeeds = 20 - 1*pilotTimes;     % 1 m/s^2
outputTimes = (0:0.01:5)';           % two seconds past the pilot run
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(pilotTimes, pilotSpeeds, vehicle, OutputTimes=outputTimes);
assert(isequal(torqueSchedule(:,1), outputTimes));
inner = 14:numel(outputTimes)-13;
assert(max(abs(torqueSchedule(inner,2) - 1000*0.25*1)) < 1E-6);

% No smoothing: the plain derivative
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(pilotTimes, pilotSpeeds, vehicle, SmoothingTime=0);
assert(max(abs(torqueSchedule(:,2) - 250)) < 1E-6);

%% TEST case: the same numbers as the demos' own code before W058
figNum = 20005;
titleString = sprintf('TEST case: same arithmetic as the old fcn_INTERNAL_holdSpeed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The old code in script_demo_VD_trackOneSetting and _tuneLookAhead was:
%   forwardSpeed = interp1(timeHistory, states(:,1), timeGrid, 'linear', 'extrap');
%   massTimesRadius = runResults.Vehicle.m*mean(runResults.Vehicle.Re(:));
%   torqueSchedule = -massTimesRadius*gradient(movmean(forwardSpeed, 25), timeGrid);
% The library must give the same numbers bit for bit, so the demos do not
% change.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
brushVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
timeGrid = (0:0.01:8)';
timeHistory = timeGrid(1:700);                       % a pilot run that ended at 6.99 s
pilotSpeeds = 25 - 0.2*sin(timeHistory) - 0.05*timeHistory;
forwardSpeed = interp1(timeHistory, pilotSpeeds, timeGrid, 'linear', 'extrap');
oldTorque = -brushVehicle.m*mean(brushVehicle.Re(:))*gradient(movmean(forwardSpeed, 25), timeGrid);
newSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(timeHistory, pilotSpeeds, brushVehicle, OutputTimes=timeGrid);
assert(isequal(newSchedule(:,2), oldTorque));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8 (8XXXXXX: FAST cases)
%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);
times = (0:0.01:2)';
torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, 25 - times, struct('m', 1400, 'Re', 0.3), FigNum=[]);
assert(isequal(size(torqueSchedule), [numel(times) 2]));
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);
fastSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, 25 - times, struct('m', 1400, 'Re', 0.3), FigNum=-1);
assert(isequal(fastSchedule, torqueSchedule));
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
Niterations = 50;
tic;
for ith_test = 1:Niterations
	torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, 25 - times, struct('m', 1400, 'Re', 0.3));
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	torqueSchedule = fcn_VD_controllerDriverSpeedPlannedTorque(times, 25 - times, struct('m', 1400, 'Re', 0.3), FigNum=-1);
end
fastMethod = toc;
fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)

%% Fail conditions
if 1==0
	%% Times not increasing
	fcn_VD_controllerDriverSpeedPlannedTorque([0 2 1]', [20 20 20]', struct('m', 1400, 'Re', 0.3));
	%% One speed per time
	fcn_VD_controllerDriverSpeedPlannedTorque((0:0.1:1)', [20 20]', struct('m', 1400, 'Re', 0.3));
	%% Negative smoothing
	fcn_VD_controllerDriverSpeedPlannedTorque((0:0.1:1)', 20*ones(11,1), struct('m', 1400, 'Re', 0.3), SmoothingTime=-1);
end

%% Functions follow
