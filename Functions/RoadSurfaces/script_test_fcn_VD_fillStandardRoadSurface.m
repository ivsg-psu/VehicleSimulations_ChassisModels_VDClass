% script_test_fcn_VD_fillStandardRoadSurface.m
% tests fcn_VD_fillStandardRoadSurface: each named road gives the friction
% it promises where a car would drive, names match in any spelling, and
% Name=Value options change the numbers (design note
% Documents/Documentation_VDClass_RoadSurface.md, section 4.1; W048).

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardRoadSurface
%   % * First write (W048; D068, D069, D070)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

laneWidth = 3.6576;     % the default, 12 ft
muDry = fcn_VD_roadFrictionCoefficient('dry');   % default HighFriction (0.75, D052)
muIce = fcn_VD_roadFrictionCoefficient('ice');   % default LowFriction (0.075, D052)
% A car at the origin heading +X is centered in the right lane on the
% default road. Its wheels, about 0.8 m either side of its center line:
leftWheelsY = 0.8;
rightWheelsY = -0.8;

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
%% DEMO case: every standard road, plotted
figNum = 10001;
titleString = sprintf('DEMO case: every standard road, plotted');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

allNames = fcn_VD_fillStandardRoadSurface('list');
for ith_road = 1:numel(allNames)
	roadSurface = fcn_VD_fillStandardRoadSurface(allNames{ith_road}, FigNum=figNum + ith_road - 1);
	assert(strcmp(roadSurface.Name, allNames{ith_road}));
end

%% Code tests start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____          _        _______        _
%  / ____|        | |      |__   __|      | |
% | |     ___   __| | ___     | | ___  ___| |_ ___
% | |    / _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | |___| (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  \_____\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% TEST case: dry and icePatch
figNum = 20001;
titleString = sprintf('TEST case: dry and icePatch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, mu] = fcn_VD_roadSurface(fcn_VD_fillStandardRoadSurface('dry'), [0 0; 300 -20]);
assert(isequal(mu, [muDry; muDry]));

% Patch at stations 90 to 110 = X 40 to 60, across the whole road
roadSurface = fcn_VD_fillStandardRoadSurface('icePatch');
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [30 0; 50 leftWheelsY; 50 rightWheelsY; 50 10; 70 0]);
assert(isequal(mu, [muDry; muIce; muIce; muIce; muDry]));

%% TEST case: lanePatch is in the right lane only
figNum = 20002;
titleString = sprintf('TEST case: lanePatch is in the right lane only');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('lanePatch');
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [50 0; 50 laneWidth; 50 -laneWidth; 30 0]);
assert(isequal(mu, [muIce; muDry; muDry; muDry]));   % right lane / left lane / shoulder / before the patch

%% TEST case: splitMu puts the left wheels on the low side, everywhere
figNum = 20003;
titleString = sprintf('TEST case: splitMu puts the left wheels on the low side');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('splitMu');
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [0 leftWheelsY; 0 rightWheelsY; 400 leftWheelsY; 400 rightWheelsY]);
assert(isequal(mu, [muIce; muDry; muIce; muDry]));

%% TEST case: gravelShoulder is right of the right lane (Sean's example, D069)
figNum = 20004;
titleString = sprintf('TEST case: gravelShoulder is right of the right lane');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('gravelShoulder');
% Y = 0 is t = -1.5 lane widths; the shoulder is t = -3 to -2 lane widths
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [100 0; 100 -laneWidth; 100 -2*laneWidth]);
assert(isequal(mu, [muDry; 0.5; muDry]));   % right lane / shoulder middle (t -2.5) / past the shoulder (t -3.5)

%% TEST case: the name in any spelling (D068)
figNum = 20005;
titleString = sprintf('TEST case: the name in any spelling');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

spellings = {'splitMu', 'Split-mu', 'split mu', 'SPLIT_MU', 'split-μ', "split mu"};
for ith_spelling = 1:numel(spellings)
	roadSurface = fcn_VD_fillStandardRoadSurface(spellings{ith_spelling});
	assert(strcmp(roadSurface.Name, 'splitMu'));
end
roadSurface = fcn_VD_fillStandardRoadSurface('ice patch');
assert(strcmp(roadSurface.Name, 'icePatch'));
roadSurface = fcn_VD_fillStandardRoadSurface('gravel-shoulder');
assert(strcmp(roadSurface.Name, 'gravelShoulder'));

%% TEST case: Name=Value options change the road
figNum = 20006;
titleString = sprintf('TEST case: Name=Value options change the road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('icePatch', LowFriction=0.3, HighFriction=0.7, PatchStart=150, PatchLength=5);
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [50 0; 102 0]);
assert(isequal(mu, [0.7; 0.3]));   % X 102 = station 152

roadSurface = fcn_VD_fillStandardRoadSurface('splitMu', SplitAt=0);
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, [0 leftWheelsY; 0 1.5*laneWidth + 0.5]);
assert(isequal(mu, [muDry; muIce]));   % only points left of the centerline are low now

% A bent road: the patch follows it
stations = (0:2:400)';
bentPath = [stations, 15*sin(2*pi*stations/400)];
roadSurface = fcn_VD_fillStandardRoadSurface('gravelShoulder', ReferencePath=bentPath);
shoulderXY = real(fcn_Path_convertSt2XY(bentPath, [(20:20:380)' -2.5*laneWidth*ones(19,1)]));
[~, ~, mu] = fcn_VD_roadSurface(roadSurface, shoulderXY);
assert(all(mu == 0.5));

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
%% FAST mode: FigNum=-1 gives the same road and no plot
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
roadNormal = fcn_VD_fillStandardRoadSurface('lanePatch');
roadFast = fcn_VD_fillStandardRoadSurface('lanePatch', FigNum=-1);
assert(isequal(roadNormal, roadFast));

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
	%% Unknown road name
	fcn_VD_fillStandardRoadSurface('moonDust');
	%% A reference path with one point
	fcn_VD_fillStandardRoadSurface('dry', ReferencePath=[0 0]);
	%% A negative friction
	fcn_VD_fillStandardRoadSurface('icePatch', LowFriction=-0.1);
end

%% Functions follow
