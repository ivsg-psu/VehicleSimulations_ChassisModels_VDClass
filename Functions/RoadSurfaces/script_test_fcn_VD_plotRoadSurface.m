% script_test_fcn_VD_plotRoadSurface.m
% tests fcn_VD_plotRoadSurface: four views of one road, and the heights and
% frictions along the wheel tracks

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotRoadSurface
%   % * First write (W190)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotRoadSurface
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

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
%% DEMO case: a pothole under the right wheels, then ice
figNum = 10001;
titleString = sprintf('DEMO case: a pothole under the right wheels, then ice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('pothole');      % the hole starts at station 90 m
roadSurface.Friction = struct('Type','stRegions', 'Regions', [92 96 -11 -5.5 0.075]);   % [sStart sEnd tLow tHigh mu]
stationRange = [85 100];            % m, the stretch to draw
trackPositions = [-4.7 -6.3];       % m, where the left and the right wheels go
[axesHandles, trackProfiles] = fcn_VD_plotRoadSurface(roadSurface, StationRange=stationRange, TrackPositions=trackPositions, FigNum=figNum);

assert(numel(axesHandles) == 4 && all(isgraphics(axesHandles, 'axes')));
assert(isequal(axesHandles(1).Parent.Parent, findall(groot, 'Type', 'figure', 'Number', figNum)));
assert(max(abs(min(trackProfiles.Heights) - [0 -0.05])) < 1E-9);       % the hole is under the right wheels only
assert(isequal(min(trackProfiles.Frictions), [fcn_VD_roadFrictionCoefficient('dry') 0.075]));

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____          _        _______        _
%  / ____|        | |      |__   __|      | |
% | |     ___   __| | ___     | | ___  ___| |_ ___
% | |    / _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | |___| (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  \_____\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: every standard road can be drawn, flat ones too
figNum = 20001;
titleString = sprintf('TEST case: every standard road can be drawn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

allNames = fcn_VD_fillStandardRoadSurface('list');
for ith_road = 1:numel(allNames)
	axesHandles = fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface(allNames{ith_road}), FigNum=figNum);
	assert(numel(axesHandles) == 4);
end

%% TEST case: a narrow edge is not missed in a long view
figNum = 20002;
titleString = sprintf('TEST case: a narrow edge is not missed in a long view');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, trackProfiles] = fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface('pothole', FeatureLength=0.05), StationRange=[0 500], ...
	TrackPositions=-6.3, FigNum=-1);
assert(abs(min(trackProfiles.Heights) + 0.05) < 1E-9);

%% TEST case: the stretch asked for is the one drawn
figNum = 20003;
titleString = sprintf('TEST case: the stretch asked for is the one drawn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

axesHandles = fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface('offRoad'), StationRange=[10 30], TransverseRange=[-8 -3], ...
	TrackPositions=-5, HeightStretch=3, FigNum=figNum);
for ith_view = [1 2 4]
	assert(isequal(axesHandles(ith_view).XLim, [10 30]) && isequal(axesHandles(ith_view).YLim, [-8 -3]));
end
assert(contains(axesHandles(1).Title.String, '3 times'));

%% TEST case: drawing in given axes makes no figure
figNum = 20004;
titleString = sprintf('TEST case: drawing in given axes makes no figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum); clf(figHandle);
givenAxes = [subplot(2,2,1,'Parent',figHandle) subplot(2,2,2,'Parent',figHandle) subplot(2,2,3,'Parent',figHandle) subplot(2,2,4,'Parent',figHandle)];
numFigures = numel(findall(groot, 'Type', 'figure'));
axesHandles = fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface('step'), StationRange=[85 95], AxesHandles=givenAxes);
assert(isequal(axesHandles, givenAxes) && numel(findall(groot, 'Type', 'figure')) == numFigures);
for ith_view = 1:4
	assert(~isempty(givenAxes(ith_view).Children));
end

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
%% FAST mode: the same track heights, and no figure
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

roadSurface = fcn_VD_fillStandardRoadSurface('washboard');
[~, profilesDrawn] = fcn_VD_plotRoadSurface(roadSurface, FigNum=figNum);
numFigures = numel(findall(groot, 'Type', 'figure'));
[noAxes, profilesFast] = fcn_VD_plotRoadSurface(roadSurface, FigNum=-1);
assert(isempty(noAxes) && isequal(profilesDrawn, profilesFast));
assert(numel(findall(groot, 'Type', 'figure')) == numFigures);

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
	%% A range that runs backward
	fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface('step'), StationRange=[20 10]);
	%% Tracks that are not numbers
	fcn_VD_plotRoadSurface(fcn_VD_fillStandardRoadSurface('step'), TrackPositions="left");
end

%% Functions follow
