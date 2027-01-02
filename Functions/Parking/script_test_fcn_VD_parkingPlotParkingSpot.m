% script_test_fcn_VD_parkingPlotParkingSpot
% tests fcn_VD_parkingPlotParkingSpot.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_parkingPlotParkingSpot
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingPlotParkingSpot
%   % * First write of script
%   % * Used script_test_fcn_VD_plotStick+Figure2DOFBicycleModel as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingPlotParkingSpot
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingPlotParkingSpot
%   % * Two cases no longer share one figure number (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingPlotParkingSpot
%   % * New cases (W198):
%   %   BUG 90001 to 90004: the spot is 9 feet wide; the whole car stands in it;
%   %     a wheelbase that is given is used; no empty figure

% TO-DO:
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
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

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = false;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
assert(size(h_fig,1)==1);
assert(size(h_fig,2)==1);
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));



%% DEMO case: basic call, plot from rear
figNum = 10002;
titleString = sprintf('DEMO case: basic call, plot from rear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = true;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
assert(size(h_fig,1)==1);
assert(size(h_fig,2)==1);
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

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

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = true;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), ([]));


% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
assert(size(h_fig,1)==1);
assert(size(h_fig,2)==1);
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = true;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), (-1));


% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
assert(size(h_fig,1)==1);
assert(size(h_fig,2)==1);
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));



%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = true;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), (-1));


% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
assert(size(h_fig,1)==1);
assert(size(h_fig,2)==1);
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80004;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set up inputs
clear vehicleParameters

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

X = 10;  % X is global position of vehicle CG in X, [m]
Y = 5;   % Y is global position of vehicle CG in Y, [m]
r = 0*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

flagPlotFromRear = true;

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), ([]));
	clf;
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	[h_fig, xyPlottingPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, vehicleGlobalStates, (flagPlotFromRear), (-1));
	clf;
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

%% BUG 90001: the spot is 9 feet wide and 18 feet long
vehicleParameters = struct('a', 1.07, 'b', 1.63);
[~, spotPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, [0 0 0], true, -1);
% rows 4 and 5: right line, rear then front; 7 and 8: left line
assert(abs(spotPoints(7,2) - spotPoints(4,2) - 9*0.3048) < 1E-3);
assert(abs(spotPoints(5,1) - spotPoints(4,1) - 18*0.3048) < 1E-3);
assert(abs(spotPoints(5,1) - (2.7 + 0.5)) < 1E-9);      % no overhang given: 0.5 m ahead of the front axle, as before

%% BUG 90002: with the front overhang given, the whole car stands in the spot
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
prius = vehicleParameters;
spotVehicle = struct('a', prius.DistancesWheelbase - prius.DistancesCGFromRearAxle, 'b', prius.DistancesCGFromRearAxle, ...
	'DistancesFrontOverhang', prius.DistancesFrontOverhang);
[~, spotPoints] = fcn_VD_parkingPlotParkingSpot(spotVehicle, [0 0 0], true, -1);
noseToLine = spotPoints(5,1) - (prius.DistancesWheelbase + prius.DistancesFrontOverhang);
tailToEnd = -prius.DistancesRearOverhang - spotPoints(4,1);
assert(abs(noseToLine - 0.5) < 1E-9);
assert(tailToEnd > 0.4);
clear vehicleParameters

%% BUG 90003: a wheelbase that is given is used
vehicleParameters = struct('a', 1, 'b', 1, 'L', 3);    % L differs from a + b on purpose
[~, spotPoints] = fcn_VD_parkingPlotParkingSpot(vehicleParameters, [0 0 0], true, -1);
assert(abs(spotPoints(5,1) - 3.5) < 1E-9);
assert(abs(spotPoints(5,1) - spotPoints(4,1) - 18/3.281) < 1E-9);

%% BUG 90004: no empty figure when no plot is asked for
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_VD_parkingPlotParkingSpot(struct('a', 1, 'b', 1), [0 0 0], true, -1);
fcn_VD_parkingPlotParkingSpot(struct('a', 1, 'b', 1), [0 0 0], true, []);
assert(numel(findall(groot,'Type','figure')) == figuresBefore);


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
