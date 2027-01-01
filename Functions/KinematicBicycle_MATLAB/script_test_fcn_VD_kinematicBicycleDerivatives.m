% script_test_fcn_VD_kinematicBicycleDerivatives.m
% tests fcn_VD_kinematicBicycleDerivatives.m

% REVISION HISTORY:
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_derivativesKinematicBicycleModel
%   % * Wrote the code originally, using breakDataIntoLaps as starter
%
% 2026_10_21 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_derivativesKinematicBicycleModel
%   % * Updated comments
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_derivativesKinematicBicycleModel
%   % * TEST 20001 to 20003: K vehicles at once (W040 step 2, D044)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_kinematicBicycleDerivatives
%   % * Renamed from script_test_fcn_VD_derivativesKinematicBicycleModel (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_kinematicBicycleDerivatives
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

% Set the input arguments
y = [1; 1; pi/4]; % meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
U = 20; % meters per second
L = 2.5; % meters

% Call the function
dydt = fcn_VD_kinematicBicycleDerivatives( y, inputFrontRoadWheelAngleRadians, U, L, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(dydt));

% Check variable sizes
assert(size(dydt,1)==3); 
assert(size(dydt,2)==1); 

% Check variable values
assert(isequal(dydt, [U*cos(y(3)); U*sin(y(3)); (U/L)*tan(inputFrontRoadWheelAngleRadians)]));  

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

%% TEST case: K vehicles at once equal K single calls
figNum = 20001;
titleString = sprintf('TEST case: K columns at once (W040, D044)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar','Seed',4);
Nvehicles = 9;
poses = [10*randn(randomStream,2,Nvehicles); pi*rand(randomStream,1,Nvehicles)];
steering = 0.3*(rand(randomStream,1,Nvehicles) - 0.5);
U = 24.5872; L = 2.7;
dydtAll = fcn_VD_kinematicBicycleDerivatives(poses, steering, U, L);
assert(isequal(size(dydtAll), [3 Nvehicles]));
for ith_vehicle = 1:Nvehicles
	dydtOne = fcn_VD_kinematicBicycleDerivatives(poses(:,ith_vehicle), steering(ith_vehicle), U, L);
	assert(isequal(dydtAll(:,ith_vehicle), dydtOne));
end
% Steering as a column works the same
assert(isequal(fcn_VD_kinematicBicycleDerivatives(poses, steering', U, L), dydtAll));

%% TEST case: one steering angle for every vehicle
figNum = 20002;
titleString = sprintf('TEST case: one steering angle shared by K vehicles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

poses = [0 5 -3; 0 1 2; 0 pi/2 -pi/3];
dydtAll = fcn_VD_kinematicBicycleDerivatives(poses, 0.1, 20, 2.5);
assert(isequal(dydtAll(3,:), (20/2.5)*tan(0.1)*[1 1 1]));
assert(max(abs(dydtAll(1:2,:) - 20*[cos(poses(3,:)); sin(poses(3,:))]), [], 'all') < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_kinematicBicycleDerivatives([0 0 0], 0.1, 20, 2.5); ...              % pose as a row
	@() fcn_VD_kinematicBicycleDerivatives(zeros(3,4), [0.1 0.2], 20, 2.5); ...     % 2 steering values for 4 vehicles
	@() fcn_VD_kinematicBicycleDerivatives(zeros(2,1), 0.1, 20, 2.5)};              % 2 rows
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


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

% Set the input arguments
y = [1; 1; pi/4]; % meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
U = 20; % meters per second
L = 2.5; % meters

% Call the function
dydt = fcn_VD_kinematicBicycleDerivatives( y, inputFrontRoadWheelAngleRadians, U, L, ([]));

% Check variable types
assert(isnumeric(dydt));

% Check variable sizes
assert(size(dydt,1)==3); 
assert(size(dydt,2)==1); 

% Check variable values
assert(isequal(dydt, [U*cos(y(3)); U*sin(y(3)); (U/L)*tan(inputFrontRoadWheelAngleRadians)]));  

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set the input arguments
y = [1; 1; pi/4]; % meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
U = 20; % meters per second
L = 2.5; % meters

% Call the function
dydt = fcn_VD_kinematicBicycleDerivatives( y, inputFrontRoadWheelAngleRadians, U, L, (-1));

% Check variable types
assert(isnumeric(dydt));

% Check variable sizes
assert(size(dydt,1)==3); 
assert(size(dydt,2)==1); 

% Check variable values
assert(isequal(dydt, [U*cos(y(3)); U*sin(y(3)); (U/L)*tan(inputFrontRoadWheelAngleRadians)]));  

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set the input arguments
y = [1; 1; pi/4]; % meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
U = 20; % meters per second
L = 2.5; % meters

Niterations = 500;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	dydt = fcn_VD_kinematicBicycleDerivatives( y, inputFrontRoadWheelAngleRadians, U, L, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	dydt = fcn_VD_kinematicBicycleDerivatives( y, inputFrontRoadWheelAngleRadians, U, L, (-1));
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
