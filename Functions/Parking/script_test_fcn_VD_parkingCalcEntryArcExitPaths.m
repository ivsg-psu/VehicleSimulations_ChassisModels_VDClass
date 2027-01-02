% script_test_fcn_VD_parkingCalcEntryArcExitPaths
% tests fcn_VD_parkingCalcEntryArcExitPaths.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_parkingCalcEntryArcExitPaths
%
% 2026_10_29 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * First write of script
%   % * Used script_test_fcn_VD_parking+XYPhiToTU as starter
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * Created test cases for negative solutions
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * New cases (W198):
%   %   DEMO 10004: backing up before, and after, the turn
%   %   BUG 90001 to 90005: backing up is refused unless allowed; a heading
%   %     across 180 degrees; straight ahead; a parallel goal; no empty figure

% TO-DO:
%
% 2026_10_29 by Sean Brennan, sbrennan@psu.edu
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
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run fcn_VD_parkingFillStandardParkingTurnPath to generate the data file');
end

% Generate a true solution
initialXYPhi = [4 6 30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = 40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; 40*pi/180];

[approachXYPsi, ~, exitXYPsi, hPlots] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (figNum));

for ith_plot = 1:3
    set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);

% Approximately a Ford Taurus
clear vehicleParameters
vehicleParameters(1).a          = 0.9271; % Distance from front axle to CG, in meters
vehicleParameters(1).b          = 1.5621;  % Distance from rear axle to CG, in meters

fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, startingPointInXYphi, [0; 0], true, (figNum));
fcn_VD_parkingPlotParkingSpot(vehicleParameters, goalPointInXYphi, (true), (figNum));


% Call the function
[approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
    standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(approachXYPsi));
assert(isnumeric(curveXYPsi));
assert(isnumeric(exitXYPsi));
assert(isnumeric(approachPathDistance));
assert(isnumeric(changeInArcAngleInRadians));
assert(isnumeric(exitPathDistance));

% Check variable sizes
assert(size(approachXYPsi,1)==2);
assert(size(approachXYPsi,2)==3);
assert(size(curveXYPsi,1)>=2);
assert(size(curveXYPsi,2)==3);
assert(size(exitXYPsi,1)==2);
assert(size(exitXYPsi,2)==3);
assert(size(approachPathDistance,1)==1);
assert(size(approachPathDistance,2)==1);
assert(size(changeInArcAngleInRadians,1)==1);
assert(size(changeInArcAngleInRadians,2)==1);
assert(size(exitPathDistance,1)==1);
assert(size(exitPathDistance,2)==1);

% Check variable values
assert(isequal(round(trueApproachPathDistance,4),round(approachPathDistance,4)));
assert(isequal(round(trueChangeInArcAngleInRadians,4),round(changeInArcAngleInRadians,4)));
assert(isequal(round(trueExitPathDistance,4),round(exitPathDistance,4)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: basic call, only plotting core function
figNum = 10002;
titleString = sprintf('DEMO case: basic call, only plotting core function');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run fcn_VD_parkingFillStandardParkingTurnPath to generate the data file');
end

initialXYPhi = [4 6 30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = 40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; 40*pi/180];

[approachXYPsi, ~, exitXYPsi, ~] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (-1));

% for ith_plot = 1:3
%     set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
% end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);

% Set up vehicle parameters
clear vehicleParameters
vehicleParameters.U = 2;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 5 mph ~= 2* m/s)
vehicleParameters.L = 2.700; % wheelbase in meters of a 2013 Prius, standard class
% How to get the a and b values? (used for plotting)
% Use the weight split!
% FOR PRIUS
% * Total Curb Weight: ~3,042 lbs (1,380 kg)
% * Estimated Front Weight: ~1,855 lbs (61%)
% * Estimated Rear Weight: ~1,187 lbs (39%)
vehicleParameters.a =  vehicleParameters.L * 1187/3042;
vehicleParameters.b =  vehicleParameters.L * 1855/3042;

fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, startingPointInXYphi, [0; 0], true, (figNum));
fcn_VD_parkingPlotParkingSpot(vehicleParameters, goalPointInXYphi, (true), (figNum));


% Call the function
[approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
    standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, (figNum));


fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, startingPointInXYphi, [0; 0], true, (figNum));


sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(approachXYPsi));
assert(isnumeric(curveXYPsi));
assert(isnumeric(exitXYPsi));
assert(isnumeric(approachPathDistance));
assert(isnumeric(changeInArcAngleInRadians));
assert(isnumeric(exitPathDistance));

% Check variable sizes
assert(size(approachXYPsi,1)==2);
assert(size(approachXYPsi,2)==3);
assert(size(curveXYPsi,1)>=2);
assert(size(curveXYPsi,2)==3);
assert(size(exitXYPsi,1)==2);
assert(size(exitXYPsi,2)==3);
assert(size(approachPathDistance,1)==1);
assert(size(approachPathDistance,2)==1);
assert(size(changeInArcAngleInRadians,1)==1);
assert(size(changeInArcAngleInRadians,2)==1);
assert(size(exitPathDistance,1)==1);
assert(size(exitPathDistance,2)==1);

% Check variable values
assert(isequal(round(trueApproachPathDistance,4),round(approachPathDistance,4)));
assert(isequal(round(trueChangeInArcAngleInRadians,4),round(changeInArcAngleInRadians,4)));
assert(isequal(round(trueExitPathDistance,4),round(exitPathDistance,4)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: negative angle
figNum = 10003;
titleString = sprintf('DEMO case: negative angle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run fcn_VD_parkingFillStandardParkingTurnPath to generate the data file');
end

initialXYPhi = [-4 -6 -30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = -40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; -40*pi/180];

[approachXYPsi, ~, exitXYPsi, ~] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (-1));

% for ith_plot = 1:3
%     set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
% end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);

% Set up vehicle parameters
clear vehicleParameters
vehicleParameters.U = 2;  % U is forward velocity of vehicle in longitudinal direction, [m/s] (rule of thumb: 5 mph ~= 2* m/s)
vehicleParameters.L = 2.700; % wheelbase in meters of a 2013 Prius, standard class
% How to get the a and b values? (used for plotting)
% Use the weight split!
% FOR PRIUS
% * Total Curb Weight: ~3,042 lbs (1,380 kg)
% * Estimated Front Weight: ~1,855 lbs (61%)
% * Estimated Rear Weight: ~1,187 lbs (39%)
vehicleParameters.a =  vehicleParameters.L * 1187/3042;
vehicleParameters.b =  vehicleParameters.L * 1855/3042;

fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, startingPointInXYphi, [0; 0], true, (figNum));
fcn_VD_parkingPlotParkingSpot(vehicleParameters, goalPointInXYphi, (true), (figNum));


% Call the function
[approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
    standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, (figNum));


fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, startingPointInXYphi, [0; 0], true, (figNum));


sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(approachXYPsi));
assert(isnumeric(curveXYPsi));
assert(isnumeric(exitXYPsi));
assert(isnumeric(approachPathDistance));
assert(isnumeric(changeInArcAngleInRadians));
assert(isnumeric(exitPathDistance));

% Check variable sizes
assert(size(approachXYPsi,1)==2);
assert(size(approachXYPsi,2)==3);
assert(size(curveXYPsi,1)>=2);
assert(size(curveXYPsi,2)==3);
assert(size(exitXYPsi,1)==2);
assert(size(exitXYPsi,2)==3);
assert(size(approachPathDistance,1)==1);
assert(size(approachPathDistance,2)==1);
assert(size(changeInArcAngleInRadians,1)==1);
assert(size(changeInArcAngleInRadians,2)==1);
assert(size(exitPathDistance,1)==1);
assert(size(exitPathDistance,2)==1);

% Check variable values
assert(isequal(round(trueApproachPathDistance,4),round(approachPathDistance,4)));
assert(isequal(round(trueChangeInArcAngleInRadians,4),round(changeInArcAngleInRadians,4)));
assert(isequal(round(trueExitPathDistance,4),round(exitPathDistance,4)));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: backing up, before or after the turn
figNum = 10004;
titleString = sprintf('DEMO case: backing up before the turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');

startingPointInXYphi = [0 0 0];             % [m m rad]
goalPointInXYphi     = [4 12 90*pi/180];    % too near ahead: the car must back up first
flagAllowBackingUp   = true;                % default is false

[approachXYPsi, curveXYPsi, exitXYPsi, approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = ...
    fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, (flagAllowBackingUp), (figNum));
sgtitle(titleString, 'Interpreter','none');

% By hand: the corner is 4 m ahead and 12 m before the goal; a 90 degree turn
% takes the radius, 2.7/tan(20 deg) = 7.418 m, before and after the corner
turnRadius = 2.7/tan(20*pi/180);
assert(abs(approachPathDistance - (4 - turnRadius)) < 1E-4);    % negative: backs up 3.418 m
assert(abs(exitPathDistance - (12 - turnRadius)) < 1E-4);
assert(abs(changeInArcAngleInRadians - pi/2) < 1E-12);
assert(max(abs(approachXYPsi(1,:) - startingPointInXYphi)) < 1E-9);
assert(max(abs(approachXYPsi(end,:) - curveXYPsi(1,:))) < 1E-9);  % the turn starts where the backing up ends
assert(approachXYPsi(end,1) < 0);                               % behind the start
assert(max(abs(exitXYPsi(end,:) - goalPointInXYphi)) < 1E-4);
assert(isequal(get(gcf,'Number'),figNum));

% And after the turn: the goal is only 4 m to the side
[~, curveXYPsi, exitXYPsi, approachPathDistance, ~, exitPathDistance] = ...
    fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, [14 4 90*pi/180], (flagAllowBackingUp), ([]));
assert(abs(approachPathDistance - (14 - turnRadius)) < 1E-4);
assert(abs(exitPathDistance - (4 - turnRadius)) < 1E-4);        % negative
assert(curveXYPsi(end,2) > 4 && abs(exitXYPsi(end,2) - 4) < 1E-4);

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
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run fcn_VD_parkingFillStandardParkingTurnPath to generate the data file');
end

initialXYPhi = [4 6 30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = 40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; 40*pi/180];

[approachXYPsi, ~, exitXYPsi, ~] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (-1));

% for ith_plot = 1:3
%     set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
% end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);

% Call the function
[approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
    standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, ([]));


% Check variable types
assert(isnumeric(approachXYPsi));
assert(isnumeric(curveXYPsi));
assert(isnumeric(exitXYPsi));
assert(isnumeric(approachPathDistance));
assert(isnumeric(changeInArcAngleInRadians));
assert(isnumeric(exitPathDistance));

% Check variable sizes
assert(size(approachXYPsi,1)==2);
assert(size(approachXYPsi,2)==3);
assert(size(curveXYPsi,1)>=2);
assert(size(curveXYPsi,2)==3);
assert(size(exitXYPsi,1)==2);
assert(size(exitXYPsi,2)==3);
assert(size(approachPathDistance,1)==1);
assert(size(approachPathDistance,2)==1);
assert(size(changeInArcAngleInRadians,1)==1);
assert(size(changeInArcAngleInRadians,2)==1);
assert(size(exitPathDistance,1)==1);
assert(size(exitPathDistance,2)==1);

% Check variable values
assert(isequal(round(trueApproachPathDistance,4),round(approachPathDistance,4)));
assert(isequal(round(trueChangeInArcAngleInRadians,4),round(changeInArcAngleInRadians,4)));
assert(isequal(round(trueExitPathDistance,4),round(exitPathDistance,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run fcn_VD_parkingFillStandardParkingTurnPath to generate the data file');
end

initialXYPhi = [4 6 30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = 40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; 40*pi/180];

[approachXYPsi, ~, exitXYPsi, ~] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (-1));

% for ith_plot = 1:3
%     set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
% end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);

% Call the function
[approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
    standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    startingPointInXYphi, goalPointInXYphi, (-1));


% Check variable types
assert(isnumeric(approachXYPsi));
assert(isnumeric(curveXYPsi));
assert(isnumeric(exitXYPsi));
assert(isnumeric(approachPathDistance));
assert(isnumeric(changeInArcAngleInRadians));
assert(isnumeric(exitPathDistance));

% Check variable sizes
assert(size(approachXYPsi,1)==2);
assert(size(approachXYPsi,2)==3);
assert(size(curveXYPsi,1)>=2);
assert(size(curveXYPsi,2)==3);
assert(size(exitXYPsi,1)==2);
assert(size(exitXYPsi,2)==3);
assert(size(approachPathDistance,1)==1);
assert(size(approachPathDistance,2)==1);
assert(size(changeInArcAngleInRadians,1)==1);
assert(size(changeInArcAngleInRadians,2)==1);
assert(size(exitPathDistance,1)==1);
assert(size(exitPathDistance,2)==1);

% Check variable values
assert(isequal(round(trueApproachPathDistance,4),round(approachPathDistance,4)));
assert(isequal(round(trueChangeInArcAngleInRadians,4),round(changeInArcAngleInRadians,4)));
assert(isequal(round(trueExitPathDistance,4),round(exitPathDistance,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
    load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = [4 6 30*pi/180];
trueApproachPathDistance = 10;
trueChangeInArcAngleInRadians = 40*pi/180;
trueExitPathDistance = 7;
anglesToPlotTangents = [0; 40*pi/180];

[approachXYPsi, ~, exitXYPsi, hPlots] = fcn_VD_parkingPlotSolution(...
	standardParkingTurnPath, initialXYPhi, ...
	trueApproachPathDistance, trueChangeInArcAngleInRadians, trueExitPathDistance, ...
	(anglesToPlotTangents), (-1));

% for ith_plot = 1:3
%     set(hPlots{ith_plot,1},'LineWidth',10,'Color',[0 0 1]);
% end

startingPointInXYphi = approachXYPsi(1,:);
goalPointInXYphi = exitXYPsi(end,:);


Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations

    % Call the function
    [approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
        standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
        startingPointInXYphi, goalPointInXYphi, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations

    % Call the function
    [approachXYPsi, curveXYPsi, exitXYPsi,...
    approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(...
        standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
        startingPointInXYphi, goalPointInXYphi, (-1));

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

%% BUG 90001: backing up is refused unless allowed, and the error says so
load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');
backingGoals = [4 12 90*pi/180; 14 4 90*pi/180];
errorNames = {'needsBackingUpBefore','needsBackingUpAfter'};
flagInputs = {{}, {false}, {[]}};   % no flag (six inputs), false, and empty
for ith_goal = 1:2
	for ith_flag = 1:3
		caughtError = [];
		try
			fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], backingGoals(ith_goal,:), flagInputs{ith_flag}{:}, -1);
		catch caughtError
		end
		assert(strcmp(caughtError.identifier, ['fcn_VD_parkingCalcEntryArcExitPaths:' errorNames{ith_goal}]));
		assert(contains(caughtError.message, 'flagAllowBackingUp') && contains(caughtError.message, '3.42 m'));
	end
end

% Where no backing up is needed, allowing it changes nothing, bit for bit
sixInputs = cell(1,6);
sevenInputs = cell(1,6);
[sixInputs{:}] = fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [12 10 90*pi/180], -1);
[sevenInputs{:}] = fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [12 10 90*pi/180], true, -1);
assert(isequal(sixInputs, sevenInputs));

%% BUG 90002: a turn across 180 degrees is taken the short way round
% The same task turned by 170 degrees, its goal heading written as -100, not 260
load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');
turnedBy = 170*pi/180;
rotation = [cos(turnedBy) sin(turnedBy); -sin(turnedBy) cos(turnedBy)];
[~, ~, exitXYPsi, approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = ...
    fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, ...
    [0 0 turnedBy], [[12 10]*rotation, -100*pi/180], -1);
turnRadius = 2.7/tan(20*pi/180);
assert(abs(changeInArcAngleInRadians - pi/2) < 1E-9);
assert(abs(approachPathDistance - (12 - turnRadius)) < 1E-4);
assert(abs(exitPathDistance - (10 - turnRadius)) < 1E-4);
assert(max(abs(exitXYPsi(end,1:2) - [12 10]*rotation)) < 1E-4);

%% BUG 90003: a goal straight ahead is reached by driving straight
load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');
startingPointInXYphi = [1 2 30*pi/180];
goalPointInXYphi = startingPointInXYphi + 10*[cos(pi/6) sin(pi/6) 0];
[approachXYPsi, curveXYPsi, exitXYPsi, approachPathDistance, changeInArcAngleInRadians, exitPathDistance] = ...
    fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, startingPointInXYphi, goalPointInXYphi, -1);
assert(abs(approachPathDistance - 10) < 1E-9 && changeInArcAngleInRadians==0 && exitPathDistance==0);
assert(~any(isnan([approachXYPsi; curveXYPsi; exitXYPsi]), 'all'));
assert(max(abs(approachXYPsi(1,:) - startingPointInXYphi)) < 1E-9);
assert(max(abs(exitXYPsi(end,:) - goalPointInXYphi)) < 1E-9);
% A turn smaller than the table's first step (0.08 degrees) gave NaN too
[~, ~, ~, approachPathDistance] = fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [10 0.005 0.001], -1);
assert(abs(approachPathDistance - (5 - 2.7/tan(20*pi/180)*tan(0.0005))) < 1E-3);

%% BUG 90004: a parallel goal to the side gives a clear error, not NaN
load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');
caughtError = [];
try
	fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [10 2 0], true, -1);
catch caughtError
end
assert(strcmp(caughtError.identifier, 'fcn_VD_parkingCalcEntryArcExitPaths:parallelGoal'));

%% BUG 90005: no empty figure when no plot is asked for
load(fullfile(pwd,'Data','parkingData.mat'),'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle');
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [12 10 90*pi/180], -1);
fcn_VD_parkingCalcEntryArcExitPaths(standardParkingTurnPath, tDistancesEachAngle, uDistancesEachAngle, [0 0 0], [12 10 90*pi/180], []);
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
