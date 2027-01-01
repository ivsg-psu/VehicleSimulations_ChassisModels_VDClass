% script_test_fcn_VD_plotStickFigure2DOFBicycleModel
% tests fcn_VD_plotStickFigure2DOFBicycleModel.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%
% 2026_10_26 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%   % * First write of script
%   % * Used script_test_fcn_VD_slipAngles+BicycleModel as starter
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Updated test script to test new inputs and formats
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%   % * BUG 90002: a given wheelbase L is used (VDClass W057)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_10_26 by Sean Brennan, sbrennan@psu.edu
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = [];

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
if ishandle(h_fig)
	assert(size(h_fig,1)==1);
	assert(size(h_fig,2)==1);
else
	assert(size(h_fig,1)==3);
	assert(size(h_fig,2)==1);
end
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: basic call, no figure number
figNum = 10002;
titleString = sprintf('DEMO case: basic call, no figure number');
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = [];

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), ([]));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
if ishandle(h_fig)
	assert(size(h_fig,1)==1);
	assert(size(h_fig,2)==1);
else
	assert(size(h_fig,1)==3);
	assert(size(h_fig,2)==1);
end
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: basic call, plot from rear
figNum = 10003;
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = true;

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
if ishandle(h_fig)
	assert(size(h_fig,1)==1);
	assert(size(h_fig,2)==1);
else
	assert(size(h_fig,1)==3);
	assert(size(h_fig,2)==1);
end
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = [];

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), ([]));


% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
if ishandle(h_fig)
	assert(size(h_fig,1)==1);
	assert(size(h_fig,2)==1);
else
	assert(size(h_fig,1)==3);
	assert(size(h_fig,2)==1);
end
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = [];

% Call the function
[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), (-1));


% Check variable types
assert(all(ishandle(h_fig)) | iscell(h_fig));
assert(isnumeric(xyPlottingPoints));

% Check variable sizes
if ishandle(h_fig)
	assert(size(h_fig,1)==1);
	assert(size(h_fig,2)==1);
else
	assert(size(h_fig,1)==3);
	assert(size(h_fig,2)==1);
end
assert(size(xyPlottingPoints,1)>=2);
assert(size(xyPlottingPoints,2)==2);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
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
r = 40*pi/180; % Units are rad
vehicleGlobalStates = [X Y r];

steeringAnglesInRadians = [25; 0]*pi/180; % Steering inputs, units are radians

flagPlotFromRear = [];

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), ([]));
	clf;
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	[h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), (-1));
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

%% BUG 90001: a 3x1 (column) pose must work like a 1x3 row
% Found 2026_12_02 (W062): the parking functions pass a column pose, which
% the input check rejected, so 3 parking tests stopped.
figNum = 90001;
titleString = sprintf('BUG 90001: column pose gives the same picture as a row pose');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

clear vehicleParameters
vehicleParameters(1).a = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b = 1.5621; % Distance from rear axle to CG, in meters
steeringAnglesInRadians = [25; 0]*pi/180;

[~, xyPointsRow]    = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, [10 5 40*pi/180],  steeringAnglesInRadians, (true), (figNum));
[~, xyPointsColumn] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, [10; 5; 40*pi/180], steeringAnglesInRadians, (true), (figNum));
assert(isequaln(xyPointsRow, xyPointsColumn));

%% BUG 90002: a given wheelbase L is used when drawing from the rear axle
% Found 2026_12_08 (VDClass W057): isfield('L',vehicleParameters) had its
% inputs reversed, so it was always false and a given L was replaced by
% a + b. Drawn from the rear axle at the origin, heading along +X, the
% front axle must sit at [L 0].
figNum = 90002;
titleString = sprintf('BUG 90002: a given wheelbase L is used');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear vehicleParameters
vehicleParameters(1).a = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b = 1.5621; % Distance from rear axle to CG, in meters
vehicleParameters(1).L = 3.0;    % Not a + b (2.4892), so the test can tell them apart

[~, xyPointsGivenL] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, [0 0 0], [0; 0], (true), (-1));
assert(isequal(xyPointsGivenL(1,:), [3.0 0]));
assert(isequal(xyPointsGivenL(2,:), [0 0]));

% With no L given, L = a + b, as before
vehicleParameters = rmfield(vehicleParameters, 'L');
[~, xyPointsNoL] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, [0 0 0], [0; 0], (true), (-1));
assert(abs(xyPointsNoL(1,1) - (0.9271 + 1.5621)) < 1E-12);
assert(xyPointsNoL(1,2) == 0);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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
