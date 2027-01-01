% script_test_fcn_VD_st2dofDerivatives.m
% tests fcn_VD_st2dofDerivatives.m

% REVISION HISTORY:
%
% As script_test_fcn_VD_derivatives2DOFBicycleModel
% 
% 2026_10_21 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_derivatives2DOFBicycleModel
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
%
% As: script_test_fcn_VD_st2dofDerivatives
%
% 2026_11_10 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Renamed function
%   % * Used to be called script_test_fcn_VD_derivatives2DOFBicycleModel
%
% 2026_11_12 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Updated test cases to finish testing
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofDerivatives
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Calls functions by their new names (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_10_21 by Sean Brennan, sbrennan@psu.edu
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
X = [1, 10*pi/180, 1, 1, pi/4]; %[V, r, X, Y, Phi] in m/s, m/s, meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
dXdt = fcn_VD_st2dofDerivatives( X, inputFrontRoadWheelAngleRadians, vehicleParameters, U, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==1); 
assert(size(dXdt,2)==5); 

% Check variable values
V = X(1);
r = X(2);
yaw = X(5);
assert(isequal(dXdt(3:5), [U*cos(yaw)-V*sin(yaw) U*sin(yaw)+V*cos(yaw) r]));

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
X = [1, 10*pi/180, 1, 1, pi/4]; %[V, r, X, Y, Phi] in m/s, m/s, meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
dXdt = fcn_VD_st2dofDerivatives( X, inputFrontRoadWheelAngleRadians, vehicleParameters, U, ([]));


% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==1); 
assert(size(dXdt,2)==5); 

% Check variable values
V = X(1);
r = X(2);
yaw = X(5);
assert(isequal(dXdt(3:5), [U*cos(yaw)-V*sin(yaw) U*sin(yaw)+V*cos(yaw) r]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set the input arguments
X = [1, 10*pi/180, 1, 1, pi/4]; %[V, r, X, Y, Phi] in m/s, m/s, meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
dXdt = fcn_VD_st2dofDerivatives( X, inputFrontRoadWheelAngleRadians, vehicleParameters, U, (-1));


% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==1); 
assert(size(dXdt,2)==5); 

% Check variable values
V = X(1);
r = X(2);
yaw = X(5);
assert(isequal(dXdt(3:5), [U*cos(yaw)-V*sin(yaw) U*sin(yaw)+V*cos(yaw) r]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set the input arguments
% Set the input arguments
X = [1, 10*pi/180, 1, 1, pi/4]; %[V, r, X, Y, Phi] in m/s, m/s, meters, meters, radians
inputFrontRoadWheelAngleRadians = 10*pi/180; % radians
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s


Niterations = 500;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations

	% Call the function
	dXdt = fcn_VD_st2dofDerivatives( X, inputFrontRoadWheelAngleRadians, vehicleParameters, U, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations

	% Call the function
	dXdt = fcn_VD_st2dofDerivatives( X, inputFrontRoadWheelAngleRadians, vehicleParameters, U, (-1));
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
