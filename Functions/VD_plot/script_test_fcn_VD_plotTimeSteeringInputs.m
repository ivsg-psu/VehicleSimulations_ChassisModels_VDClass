% script_test_fcn_VD_plotTimeSteeringInputs.m
% tests fcn_VD_plotTimeSteeringInputs.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotTimeSteeringInputs
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_plotTimeSteeringInputs
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_plotTimeLateralTireForce as starter
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTimeSteeringInputs
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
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

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;

% Call the function
hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(hPlots));

% Check variable sizes
assert(isequal(size(hPlots,1),size(steeringInputs,2)));
assert(isequal(size(hPlots,2),1));

% Check variable values
% Too many to test

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: basic call, 2 inputs
figNum = 10002;
titleString = sprintf('DEMO case: basic call, 2 inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;
steeringInputs(:,2) = steeringInputs(:,1)*0;

% Call the function
hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(hPlots));

% Check variable sizes
assert(isequal(size(hPlots,1),size(steeringInputs,2)));
assert(isequal(size(hPlots,2),1));

% Check variable values
% Too many to test

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: basic call, 4 inputs
figNum = 10003;
titleString = sprintf('DEMO case: basic call, 4 inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;
steeringInputs(:,2) = steeringInputs(:,1)*(-0.1);
steeringInputs(:,3) = steeringInputs(:,1)*(-0.15);
steeringInputs(:,4) = steeringInputs(:,1)*0.9;

% Call the function
hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(hPlots));

% Check variable sizes
assert(isequal(size(hPlots,1),size(steeringInputs,2)));
assert(isequal(size(hPlots,2),1));

% Check variable values
% Too many to test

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

% %% TEST case: This one returns nothing since there is no portion of the path in criteria
% figNum = 20001;
% titleString = sprintf('TEST case: This one returns nothing since there is no portion of the path in criteria');
% fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
% figure(figNum); clf;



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

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;

% Call the function
hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, ([]));

% Check variable types
assert(iscell(hPlots));

% Check variable sizes
assert(isequal(size(hPlots),[1 1]));

% Check variable values
% Too many to test

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;

% Call the function
hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, (-1));

% Check variable types
assert(iscell(hPlots));

% Check variable sizes
assert(isequal(size(hPlots),[1 1]));

% Check variable values
% Too many to test

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Load some test data
[time, steeringInputs] = fcn_INTERNAL_loadExampleData;

Niterations = 1;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    hPlots = fcn_VD_plotTimeSteeringInputs(time, steeringInputs, (-1));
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


%% fcn_INTERNAL_loadExampleData
function [time, steeringInputs] = fcn_INTERNAL_loadExampleData
    
% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 1;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = 200;
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1)); %#ok<ASGLU>

time = t;
steeringInputs = steeringUsed;
end % Ends fcn_INTERNAL_loadExampleData
