% script_test_fcn_VD_plotDriveOnMap.m
% tests fcn_VD_plotDriveOnMap: a drive on a map, colored by speed, or with
% a camera that follows the vehicle (W096). The map tiles come over the
% internet; without it the drawing still works, on a blank background.

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotDriveOnMap
%   % * First write (W096). Each section makes its own inputs, so it
%   %   passes when run alone. Run from the repo root.
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotDriveOnMap
%   % * Added BUG case 90001 (B012): the follow view's map and colorbar stay
%   %   still from frame to frame. It fails on the code before the fix.
%   % * Added DEMO case 10003 (View "all", played live), TEST case 20002
%   %   (distance labels, names, color schemes) (W105), and BUG case 90002:
%   %   an open figure keeps its place when drawn again (B014). 90002 fails
%   %   on the code before the fix.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20003: the follow view's front wheels drawn at SteeringDrawGain
%   % times their angle, the text still giving the true angle (W128, MF13)
% - DEMO 10004 and TEST 20004: one moment drawn in given axes (option
%   % Axes), the views made once and kept between calls (W110)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotDriveOnMap
%   % * The drawing is PlotRoad's now (W097): cases 20002 and 20004 check
%   %   where the car, the trace and every distance mark are, and that
%   %   nothing is left behind, not VDClass's old names and counts
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotDriveOnMap
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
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
close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the speed view of a short drive
figNum = 10001;
titleString = sprintf('DEMO case: a 10 s drive north from the Reber Building, colored by speed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

times = (0:0.05:10)';
drive = struct('Time', times, 'X', 2*times, 'Y', 3*times.^2/2 + 5*times, 'Phi', atan2(3*times+5, 2), 'U', hypot(2, 3*times+5));
plotInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="speed", ...
	Places=struct('Name', "Reber Building", 'LatLon', [40.793427 -77.864420]), FigNum=figNum);
assert(isequal(size(plotInfo.DriveLatLon), [numel(times) 2]));
assert(max(abs(plotInfo.DriveLatLon(1,:) - [40.793427 -77.864420])) < 1E-9);
assert(plotInfo.DriveLatLon(end,1) > plotInfo.DriveLatLon(1,1));   % it drove north
assert(isempty(plotInfo.DriveStation) && plotInfo.FrameCount == 0);

% Make sure plot opened up
assert(isscalar(findall(groot, 'Type', 'figure', 'Number', figNum)));

%% DEMO case: the follow view, the car drawn to scale
figNum = 10002;
titleString = sprintf('DEMO case: the follow view of the same drive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.05:10)';
drive = struct('Time', times, 'X', 2*times, 'Y', 3*times.^2/2 + 5*times, 'Phi', atan2(3*times+5, 2), 'U', hypot(2, 3*times+5), ...
	'SteeringAngles', 0.1*sin(times));
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420], View="follow", VehicleParameters=vehicleParameters, ShowTime=5, FigNum=figNum);
assert(isscalar(findall(groot, 'Type', 'figure', 'Number', figNum)));

%% DEMO case: both maps and the speed panel in one figure, played live
figNum = 10003;
titleString = sprintf('DEMO case: the same drive played live, three ways at once');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.05:10)';
drive = struct('Time', times, 'X', 2*times, 'Y', 3*times.^2/2 + 5*times, 'Phi', atan2(3*times+5, 2), 'U', hypot(2, 3*times+5), ...
	'SteeringAngles', 0.1*sin(times));
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420], View="all", VehicleParameters=vehicleParameters, Animate=true, ...
	WindowName="A short drive", FigNum=figNum);
thisFigure = findall(groot, 'Type', 'figure', 'Number', figNum);   % by number: gcf can jump to an earlier figure in a hidden run
assert(isscalar(thisFigure));
assert(strcmp(get(thisFigure,'Name'), 'A short drive'));
assert(numel(findall(thisFigure, 'Type', 'geoaxes')) == 2 && isscalar(findall(thisFigure, 'Type', 'axes')));
assert(isscalar(findall(thisFigure, 'Type', 'colorbar')));   % the two maps share it

%% DEMO case: one moment of the drive, drawn in axes of your own
figNum = 10004;
titleString = sprintf('DEMO case: one moment (t = 5 s) of the drive, in the place of axes given to it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.05:10)';
drive = struct('Time', times, 'X', 2*times, 'Y', 3*times.^2/2 + 5*times, 'Phi', atan2(3*times+5, 2), 'U', hypot(2, 3*times+5), ...
	'SteeringAngles', 0.1*sin(times));
fig = figure(figNum); clf(fig);
myAxes = axes(fig, 'Position', [0.05 0.05 0.9 0.9]);
% Axes: the views are drawn in the place of myAxes (which is hidden);
% ShowTime: the moment to show, s. Calling again with another ShowTime
% only moves the car.
plotInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420], View="all", VehicleParameters=vehicleParameters, Axes=myAxes, ShowTime=5);
assert(numel(plotInfo.Axes) == 3 && strcmp(get(myAxes, 'Visible'), 'off'));
assert(isscalar(findall(groot, 'Type', 'figure', 'Number', figNum)));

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
close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: a GIF and a PNG of each view, drawn in hidden figures
figNum = 20001;
titleString = sprintf('TEST case: GIF and PNG files, no figure on the screen');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:4)';
station = (0:1:60)';
speedPlan = struct('Path', [zeros(61,1) station], 'Station', station, 'Speed', 15*ones(61,1));
drive = struct('Time', times, 'X', zeros(41,1), 'Y', 14*times, 'Phi', pi/2*ones(41,1), 'U', 14*ones(41,1), 'SteeringAngles', zeros(41,1));
figuresBefore = findall(groot, 'Type', 'figure');
gifFile = fullfile(tempdir, 'script_test_fcn_VD_plotDriveOnMap_speed.gif');
pngFile = fullfile(tempdir, 'script_test_fcn_VD_plotDriveOnMap_speed.png');
speedInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="speed", ColorScheme="blue", SpeedPlan=speedPlan, ...
	SpeedLimits=15*0.44704, FrameStep=1, GifFile=gifFile, PngFile=pngFile);
assert(isequal(speedInfo.FrameTimes, [0;1;2;3;4]));
gifInfo = imfinfo(gifFile);
assert(numel(gifInfo) == 5);
assert(isfile(pngFile));
assert(max(abs(speedInfo.DriveStation - 14*times)) <= 0.5 + 1E-9);   % distance along the plan, to its 1 m points
assert(all(diff(speedInfo.DriveStation) >= 0));
gifFile = fullfile(tempdir, 'script_test_fcn_VD_plotDriveOnMap_follow.gif');
followInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="follow", VehicleParameters=vehicleParameters, ...
	FrameStep=2, TileWait=0, GifFile=gifFile);
assert(followInfo.FrameCount == 3 && numel(imfinfo(gifFile)) == 3);
assert(isequal(numel(findall(groot, 'Type', 'figure')), numel(figuresBefore)));   % its own figures are closed again

%% TEST case: distance labels on the route match the panel's marks; two color schemes
figNum = 20002;
titleString = sprintf('TEST case: distance labels, and the last color scheme stays');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:40)';
station = (0:1:600)';
speedPlan = struct('Path', [zeros(601,1) station], 'Station', station, 'Speed', 15*ones(601,1));
drive = struct('Time', times, 'X', zeros(401,1), 'Y', 14*times, 'Phi', pi/2*ones(401,1), 'U', 14*ones(401,1), 'SteeringAngles', zeros(401,1));
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
	Basemap="none", Animate=true, ColorScheme=["redgreen" "blue"], FigNum=figNum);
fig = findall(groot, 'Type', 'figure', 'Number', figNum);
labelHandles = findall(fig, 'Tag', 'distanceMark');
labels = strtrim(string(get(labelHandles, 'String')));
markDistances = double(erase(labels, " m"));
assert(isequal(sort(markDistances), (0:100:500)'));   % every 100 m of the 560 m driven
speedAxes = findall(fig, 'Type', 'axes');
assert(isequal(speedAxes.XTick, 0:100:500));
% Each label stands where the car had driven that far, straight north (the
% drive has a point every 1.4 m)
for ith_label = 1:numel(labelHandles)
	assert(abs((labelHandles(ith_label).Position(1) - 40.793427)*111050 - markDistances(ith_label)) < 1.5);
end
% Blue was played last, in every map and panel
allAxes = [findall(fig, 'Type', 'geoaxes'); speedAxes];
for ith_axes = 1:numel(allAxes)
	colorsHere = colormap(allAxes(ith_axes));
	assert(all(colorsHere(:,3) >= colorsHere(:,1)));
end
% The still left at the end shows the end of the drive
assert(abs(fcn_INTERNAL_traceEnd(speedAxes) - 560) <= 1);
% No labels when none are asked for
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="speed", SpeedPlan=speedPlan, StationStep=0, Basemap="none", FigNum=figNum);
assert(isempty(findall(fig, 'Tag', 'distanceMark')));

%% TEST case: the front wheels drawn at SteeringDrawGain times their angle (MF13)
figNum = 20003;
titleString = sprintf('TEST case: the front wheels drawn at 4x their steering angle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:4)';
% Driving north (heading pi/2) with a steady 0.05 rad of steering
drive = struct('Time', times, 'X', zeros(41,1), 'Y', 14*times, 'Phi', pi/2*ones(41,1), 'U', 14*ones(41,1), 'SteeringAngles', 0.05*ones(41,1));
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="follow", VehicleParameters=vehicleParameters, Basemap="none", ...
	SteeringDrawGain=4, FigNum=figNum);
fig = findall(groot, 'Type', 'figure', 'Number', figNum);
% The wheels: one line, 4 segments of two points with NaN between; the
% first is a front wheel. Its direction, in meters east and north
wheelLine = findall(fig, 'Type', 'line', 'LineWidth', 6);
wheelLat = get(wheelLine(1), 'LatitudeData'); wheelLon = get(wheelLine(1), 'LongitudeData');
northMeters = (wheelLat(2) - wheelLat(1))*111320;
eastMeters = (wheelLon(2) - wheelLon(1))*111320*cosd(40.793427);
frontWheelAngle = atan2(northMeters, eastMeters);
assert(abs(frontWheelAngle - (pi/2 + 4*0.05)) < 0.01, 'the front wheel is drawn at %.3f rad, not %.3f', frontWheelAngle, pi/2 + 0.2);
% The text still gives the true angle, and says the wheels are drawn larger
infoText = get(findall(fig, 'Type', 'textboxshape'), 'String');
infoText = strjoin(cellstr(infoText), ' ');
assert(contains(infoText, '2.9 deg') && contains(infoText, 'wheels drawn 4x'));

%% TEST case: one moment at a time in given axes; the views are made once and kept (W110)
figNum = 20004;
titleString = sprintf('TEST case: Axes mode, one moment per call, views kept between calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:40)';
station = (0:1:600)';
speedPlan = struct('Path', [zeros(601,1) station], 'Station', station, 'Speed', 15*ones(601,1));
drive = struct('Time', times, 'X', zeros(401,1), 'Y', 14*times, 'Phi', pi/2*ones(401,1), 'U', 14*ones(401,1), 'SteeringAngles', 0.05*ones(401,1));
fig = figure(figNum); clf(fig);
givenAxes = axes(fig, 'Position', [0.1 0.3 0.8 0.5]);
region = [0.01 0.25 0.98 0.55];
partsBefore = numel(findall(fig));
% The first moment makes the views: two maps and the speed panel, in the region, tagged
firstInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
	Basemap="none", Axes=givenAxes, Region=region, ShowTime=10);
madeParts = findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view');   % the views and their lines of text
madeViews = fcn_INTERNAL_onlyAxes(madeParts);
assert(numel(madeViews) == 3 && numel(findall(fig, 'Type', 'geoaxes')) == 2);
assert(fcn_INTERNAL_sameHandles(madeViews, firstInfo.Axes));
assert(strcmp(get(givenAxes, 'Visible'), 'off'));
assert(isempty(findall(fig, 'Type', 'textboxshape', '-not', 'Tag', 'fcn_VD_plotDriveOnMap_view')));   % every line of text has the Tag too
assert(firstInfo.ShowRow == 101 && abs(firstInfo.DriveStation(101) - 140) <= 0.5 + 1E-9);
for ith_view = 1:3   % every view inside the region (a line of text may reach a little above it)
	viewPosition = get(madeViews(ith_view), 'Position');
	assert(viewPosition(1) >= region(1) - 1E-9 && viewPosition(2) >= region(2) - 1E-9 && ...
		viewPosition(1) + viewPosition(3) <= region(1) + region(3) + 1E-9 && viewPosition(2) + viewPosition(4) <= region(2) + region(4) + 1E-9);
end
speedAxes = findall(fig, 'Type', 'axes', 'Tag', 'fcn_VD_plotDriveOnMap_view');
carMarker = findall(speedAxes, 'Type', 'line', 'Marker', 'o');
assert(abs(get(carMarker, 'XData') - 140) <= 0.5 + 1E-9);
% Later moments: the same axes, the car moved, quickly
momentTimes = 11:30;
drawSeconds = zeros(size(momentTimes));
for ith_moment = 1:numel(momentTimes)
	drawStart = tic;
	laterInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
		Basemap="none", Axes=givenAxes, Region=region, ShowTime=momentTimes(ith_moment));
	drawnow;
	drawSeconds(ith_moment) = toc(drawStart);
end
fprintf(1,'   a later moment draws in %.0f ms on average (hidden)\n', 1000*mean(drawSeconds));
assert(fcn_INTERNAL_sameHandles(laterInfo.Axes, firstInfo.Axes));   % kept, not made again
assert(fcn_INTERNAL_sameHandles(findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view'), madeParts));
assert(abs(get(carMarker, 'XData') - 14*30) <= 0.5 + 1E-9);
% Back to an earlier moment: the trace is cut back too
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
	Basemap="none", Axes=givenAxes, Region=region, ShowTime=2);
assert(abs(fcn_INTERNAL_traceEnd(speedAxes) - 14*2) <= 0.5 + 1E-9);
% Another color scheme: recolored, still the same axes
blueInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
	Basemap="none", Axes=givenAxes, Region=region, ColorScheme="blue", ShowTime=2);
assert(fcn_INTERNAL_sameHandles(blueInfo.Axes, firstInfo.Axes));
for ith_view = 1:3
	colorsHere = colormap(madeViews(ith_view));
	assert(all(colorsHere(:,3) >= colorsHere(:,1)));
end
% The caller deletes the views (to show something else); the next moment makes them again
delete(findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view'));
assert(numel(findall(fig)) == partsBefore);   % nothing is left behind
againInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="all", VehicleParameters=vehicleParameters, SpeedPlan=speedPlan, ...
	Basemap="none", Axes=givenAxes, Region=region, ShowTime=5);
assert(numel(againInfo.Axes) == 3 && all(isgraphics(againInfo.Axes)));
assert(numel(fcn_INTERNAL_onlyAxes(findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view'))) == 3);
% Another drive in the same axes: the old views go, new ones come
otherDrive = drive; otherDrive.U = 12*ones(401,1);
otherInfo = fcn_VD_plotDriveOnMap(otherDrive, [40.793427 -77.864420 0], View="speed", Basemap="none", Axes=givenAxes, Region=region);
assert(numel(otherInfo.Axes) == 2 && numel(fcn_INTERNAL_onlyAxes(findall(fig, 'Tag', 'fcn_VD_plotDriveOnMap_view'))) == 2);
assert(otherInfo.ShowRow == 401);   % no ShowTime: the end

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic fast mode - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

times = (0:0.1:1)';
drive = struct('Time', times, 'X', times, 'Y', times, 'Phi', pi/4*ones(11,1), 'U', sqrt(2)*ones(11,1));
slowInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], FigNum=[]);
fastInfo = fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], FigNum=-1);
assert(isequal(slowInfo.DriveLatLon, fastInfo.DriveLatLon));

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG case: the follow view's map and colorbar jumped from frame to frame
% Sean, 2026-12-12 1:57 AM: the colorbar and the x-axis width changed with
% almost every redraw. MATLAB re-fitted the map beside the colorbar each
% time the tick labels changed.
figNum = 90001;
titleString = sprintf('BUG case: the map and colorbar stay still in the follow view');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:12)';
drive = struct('Time', times, 'X', -9*times, 'Y', 11*times, 'Phi', atan2(11,-9)*ones(121,1), 'U', hypot(9,11)*ones(121,1));
gifFile = fullfile(tempdir, 'script_test_fcn_VD_plotDriveOnMap_steady.gif');
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="follow", VehicleParameters=vehicleParameters, ...
	Basemap="none", FrameStep=0.5, TileWait=0, GifFile=gifFile);
% The frames themselves: everything right of the map (the colorbar, its
% numbers and its label) is the same picture in every frame. Colors may
% differ by 0.05 (of 1): a GIF has few colors, and the first frame's shades
% come out up to 0.04 off. A colorbar that moves changes pixels by far more.
[frames, gifColors] = imread(gifFile, 'Frames', 'all');
barColumns = round(0.83*size(frames,2)):size(frames,2);
barRows = round(0.08*size(frames,1)):round(0.895*size(frames,1));
firstBar = ind2rgb(frames(barRows,barColumns,1,1), gifColors);
pixelsChanged = zeros(size(frames,4),1);
for ith_frame = 1:size(frames,4)
	thisBar = ind2rgb(frames(barRows,barColumns,1,ith_frame), gifColors);
	pixelsChanged(ith_frame) = nnz(max(abs(thisBar - firstBar), [], 3) > 0.05);
end
fprintf(1,'   colorbar pixels that differ from the first frame: at most %d\n', max(pixelsChanged));
assert(size(frames,4) == 25);
assert(all(pixelsChanged == 0));
% The axes: the same place, and the same number of meters, at each time
mapPositions = zeros(6,4);
metersAcross = zeros(6,2);
for ith_time = 1:6
	fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View="follow", VehicleParameters=vehicleParameters, ...
		Basemap="none", TileWait=0, ShowTime=2*(ith_time-1), FigNum=figNum);
	geoAxes = findall(findall(groot,'Type','figure','Number',figNum), 'Type', 'geoaxes');
	mapPositions(ith_time,:) = geoAxes.InnerPosition;
	[latitudeLimits, longitudeLimits] = geolimits(geoAxes);
	metersAcross(ith_time,:) = [diff(latitudeLimits) diff(longitudeLimits)*cosd(40.793427)]*111320;
end
fprintf(1,'   map width on the page: %.4f to %.4f; meters across: %.2f to %.2f\n', ...
	min(mapPositions(:,3)), max(mapPositions(:,3)), min(metersAcross(:,2)), max(metersAcross(:,2)));
assert(max(max(mapPositions) - min(mapPositions)) < 1E-6);
assert(max(max(metersAcross) - min(metersAcross)) < 0.05);
assert(abs(metersAcross(1,2) - 44) < 0.1);   % WindowSize, east to west

%% BUG case: a figure that was already open moved when drawn again
% Sean, 2026-12-12 3:38 AM: "if the demo is rerun and the figures are
% already open, they move around all over the place". The size and place
% were set at every call, not only for a new figure.
figNum = 90002;
titleString = sprintf('BUG case: an open figure keeps its place and size');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.1:2)';
drive = struct('Time', times, 'X', -9*times, 'Y', 11*times, 'Phi', atan2(11,-9)*ones(21,1), 'U', hypot(9,11)*ones(21,1));
for thisView = ["speed" "follow" "all"]
	fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View=thisView, VehicleParameters=vehicleParameters, Basemap="none", FigNum=figNum);
	fig = findall(groot, 'Type', 'figure', 'Number', figNum);
	set(fig, 'Position', [140 160 700 500]);   % the user arranges the window
	drawnow;
	placeBefore = get(fig, 'Position');
	fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420 0], View=thisView, VehicleParameters=vehicleParameters, Basemap="none", FigNum=figNum);
	drawnow;
	assert(isequal(get(fig, 'Position'), placeBefore));
end

%% Fail conditions
if 1==0
	times = (0:0.1:1)';
	drive = struct('Time', times, 'X', times, 'Y', times, 'Phi', times, 'U', times);

	%% The follow view without the vehicle
	fcn_VD_plotDriveOnMap(drive, [40.79 -77.86 0], View="follow");

	%% A view that does not exist
	fcn_VD_plotDriveOnMap(drive, [40.79 -77.86 0], View="side");

	%% One moment in given axes cannot also be animated
	fcn_VD_plotDriveOnMap(drive, [40.79 -77.86 0], Axes=axes(figure), Animate=true);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_sameHandles
function isSame = fcn_INTERNAL_sameHandles(firstHandles, secondHandles)
% True if the two lists hold the same graphics objects, in any order
isSame = numel(firstHandles) == numel(secondHandles) && ...
	all(arrayfun(@(oneHandle) any(oneHandle == secondHandles(:)), firstHandles(:)));
end % Ends fcn_INTERNAL_sameHandles

%% fcn_INTERNAL_onlyAxes
function viewAxes = fcn_INTERNAL_onlyAxes(parts)
% The maps and the panel among the drawn parts, without their lines of text
viewAxes = parts(isgraphics(parts, 'axes') | isgraphics(parts, 'geoaxes'));
end % Ends fcn_INTERNAL_onlyAxes

%% fcn_INTERNAL_traceEnd
function traceEnd = fcn_INTERNAL_traceEnd(speedAxes)
% The farthest distance (m) of the colored trace on the speed panel. One of
% the panel's scatter plots is only the legend's sample, with no points
scatters = findall(speedAxes, 'Type', 'scatter');
traceEnd = max(arrayfun(@(oneScatter) max([oneScatter.XData NaN]), scatters));
end % Ends fcn_INTERNAL_traceEnd
