% script_test_fcn_VD_body2GlobalCoordinatesRK4.m
% tests fcn_VD_body2GlobalCoordinatesRK4.m

% REVISION HISTORY:
%
% 2026_09_10 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_body2GlobalCoordinateRK4
%   % * Wrote the code originally, using breakDataIntoLaps as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_body2GlobalCoordinateRK4
%   % * New TEST 20001: constant yaw rate matches the exact circle
%   % * New TEST 20002: the same trajectory as the earlier step-by-step
%   %   loop (written out here), after the move to
%   %   fcn_VD_simulateRungeKutta (W057)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_body2GlobalCoordinatesRK4
%   % * Renamed from script_test_fcn_VD_body2GlobalCoordinateRK4 (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_body2GlobalCoordinatesRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: basic call
figNum = 10001;
titleString = sprintf('DEMO case: basic call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set the simulation time/state arguments
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 178;
timeInterval = [startTime endTime];  % Units are [sec]

simulationTimes = (startTime:deltaT:endTime)';

% Set up parameters
clear parameters
parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)

% Set up inputs
% Sinewave input
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

yawrate = 2*pi/180;
inputsVsTime = [simulationTimes yawrate*ones(length(simulationTimes),1)];
predictedRadius = parameters.U/yawrate;

% Call the function
[stateTrajectory, t, steeringUsed] = ...
fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, ...
timeInterval, inputsVsTime, parameters, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1); 
assert(size(stateTrajectory,2)==3); 
assert(size(t,1)==size(stateTrajectory,1)); 
assert(size(t,2)==1); 
assert(size(steeringUsed,1)==size(stateTrajectory,1)); 
assert(size(steeringUsed,2)==1); 

% Check variable values
% Pull out the diameter (approximately) by finding the max global Y value
estimatedDiameter = max(stateTrajectory(:,2));
estimatedRadius = estimatedDiameter/2;
assert(isequal(round(estimatedRadius,2),round(predictedRadius,2))) % Do they agree to 2 decimal places?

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

%% TEST case: constant yaw rate gives the exact circle
figNum = 20001;
titleString = sprintf('TEST case: constant yaw rate gives the exact circle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Driving at U with yaw rate r from the origin, heading along X:
% X = (U/r) sin(r t), Y = (U/r)(1 - cos(r t)), Phi = r t
parameters = struct('U', 20);
yawrate = 2*pi/180;
simulationTimes = (0:0.01:20)';
inputsVsTime = [simulationTimes yawrate*ones(size(simulationTimes))];
[stateTrajectory, t] = fcn_VD_body2GlobalCoordinatesRK4([0 0 0], 0.01, [0 20], inputsVsTime, parameters, (-1));
radius = parameters.U/yawrate;
exactStates = [radius*sin(yawrate*t), radius*(1-cos(yawrate*t)), yawrate*t];
assert(max(abs(stateTrajectory - exactStates), [], 'all') < 1E-8);

%% TEST case: same answer as the earlier step-by-step loop (W057)
figNum = 20002;
titleString = sprintf('TEST case: same answer as the earlier loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A yaw rate that changes in time (a sine), so the zero-order hold matters
parameters = struct('U', 20);
deltaT = 0.01;
simulationTimes = (0:deltaT:6)';
inputsVsTime = [simulationTimes 0.2*sin(2*pi*simulationTimes/3)];
stateTrajectory = fcn_VD_body2GlobalCoordinatesRK4([1 -2 0.3], deltaT, [0 6], inputsVsTime, parameters, (-1));

% The loop this function used before it moved to
% fcn_VD_simulateRungeKutta (2026_12_02 W062 version), written out here
% as the reference
yawRates = interp1(inputsVsTime(:,1), inputsVsTime(:,2), simulationTimes, 'linear', 0);
referenceStates = nan(numel(simulationTimes),3);
currentStates = [1 -2 0.3];
for ith_time = 1:numel(simulationTimes)
	referenceStates(ith_time,:) = currentStates;
	xdot = [parameters.U; 0; yawRates(ith_time)];
	[~, y] = fcn_VD_RungeKutta(@(t,y) fcn_VD_body2GlobalCoordinatesDerivatives(y, xdot, -1), ...
		currentStates', simulationTimes(ith_time), deltaT, -1);
	currentStates = y';
end
assert(max(abs(stateTrajectory - referenceStates), [], 'all') < 1E-12);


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
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 178;
timeInterval = [startTime endTime];  % Units are [sec]

simulationTimes = (startTime:deltaT:endTime)';

% Set up parameters
clear parameters
parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)

% Set up inputs
% Sinewave input
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

yawrate = 2*pi/180;
inputsVsTime = [simulationTimes yawrate*ones(length(simulationTimes),1)];
predictedRadius = parameters.U/yawrate;

% Call the function
[stateTrajectory, t, steeringUsed] = ...
fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, ...
timeInterval, inputsVsTime, parameters, ([]));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1); 
assert(size(stateTrajectory,2)==3); 
assert(size(t,1)==size(stateTrajectory,1)); 
assert(size(t,2)==1); 
assert(size(steeringUsed,1)==size(stateTrajectory,1)); 
assert(size(steeringUsed,2)==1); 

% Check variable values
% Pull out the diameter (approximately) by finding the max global Y value
estimatedDiameter = max(stateTrajectory(:,2));
estimatedRadius = estimatedDiameter/2;
assert(isequal(round(estimatedRadius,2),round(predictedRadius,2))) % Do they agree to 2 decimal places?

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 178;
timeInterval = [startTime endTime];  % Units are [sec]

simulationTimes = (startTime:deltaT:endTime)';

% Set up parameters
clear parameters
parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)

% Set up inputs
% Sinewave input
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

yawrate = 2*pi/180;
inputsVsTime = [simulationTimes yawrate*ones(length(simulationTimes),1)];
predictedRadius = parameters.U/yawrate;

% Call the function
[stateTrajectory, t, steeringUsed] = ...
fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, ...
timeInterval, inputsVsTime, parameters, (-1));

% sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1); 
assert(size(stateTrajectory,2)==3); 
assert(size(t,1)==size(stateTrajectory,1)); 
assert(size(t,2)==1); 
assert(size(steeringUsed,1)==size(stateTrajectory,1)); 
assert(size(steeringUsed,2)==1); 

% Check variable values
% Pull out the diameter (approximately) by finding the max global Y value
estimatedDiameter = max(stateTrajectory(:,2));
estimatedRadius = estimatedDiameter/2;
assert(isequal(round(estimatedRadius,2),round(predictedRadius,2))) % Do they agree to 2 decimal places?

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0]; % [X Y phi] in [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 178;
timeInterval = [startTime endTime];  % Units are [sec]

simulationTimes = (startTime:deltaT:endTime)';

% Set up parameters
clear parameters
parameters.U = 20;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 1 mph ~= 2* m/s)

% Set up inputs
% Sinewave input
% steering_amplitude_degrees = 2; % 2 degrees of steering amplitude for input sinewave
% Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
% inputsVsTime = [simulationTimes steering_amplitude_degrees*sin((2*pi/Period)*simulationTimes)]; % [times steering angles]

yawrate = 2*pi/180;
inputsVsTime = [simulationTimes yawrate*ones(length(simulationTimes),1)];
predictedRadius = parameters.U/yawrate;

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	[stateTrajectory, t, steeringUsed] = ...
		fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, ...
		timeInterval, inputsVsTime, parameters, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	[stateTrajectory, t, steeringUsed] = ...
		fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, ...
		timeInterval, inputsVsTime, parameters, (-1));
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
