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
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the follow view, the car drawn to scale
figNum = 10002;
titleString = sprintf('DEMO case: the follow view of the same drive');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
times = (0:0.05:10)';
drive = struct('Time', times, 'X', 2*times, 'Y', 3*times.^2/2 + 5*times, 'Phi', atan2(3*times+5, 2), 'U', hypot(2, 3*times+5), ...
	'SteeringAngles', 0.1*sin(times));
fcn_VD_plotDriveOnMap(drive, [40.793427 -77.864420], View="follow", VehicleParameters=vehicleParameters, ShowTime=5, FigNum=figNum);
assert(isequal(get(gcf,'Number'),figNum));

%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

%% Fail conditions
if 1==0
	times = (0:0.1:1)';
	drive = struct('Time', times, 'X', times, 'Y', times, 'Phi', times, 'U', times);

	%% The follow view without the vehicle
	fcn_VD_plotDriveOnMap(drive, [40.79 -77.86 0], View="follow");

	%% A view that does not exist
	fcn_VD_plotDriveOnMap(drive, [40.79 -77.86 0], View="side");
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
