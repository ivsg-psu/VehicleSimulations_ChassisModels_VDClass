% script_test_fcn_VD_plotVehicleStickFigureRear.m
% tests fcn_VD_plotVehicleStickFigureRear.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotVehicleStickFigureRear
%   % * First write (W191)

% TO-DO:
%
% (none)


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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

% The vehicle's dimensions, for every case
load(fullfile(pwd, 'Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

%% DEMO case: a car leaning 3 degrees to its right
figNum = 10001;
titleString = sprintf('DEMO case: a car leaning 3 degrees to its right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The states at this moment: roll in rad, positive is right side down
vehicleStates = struct('BodyRoll', 3*pi/180);

% The call, exactly as you would type it (vehicleParameters holds the
% vehicle's dimensions):
[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureRear(vehicleParameters, vehicleStates, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(numel(plotHandles.Tires) == 2);
assert(drawnPoints.SpringElongations(1) > 0.02 && drawnPoints.SpringElongations(2) < -0.02);   % left longer, right shorter

%% DEMO case: the right wheel on a bump, seen from the rear and from the front
figNum = 10002;
titleString = sprintf('DEMO case: the right wheel on a bump, seen from the rear and from the front');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

views = ["rear" "front"];
for ith_view = 1:2
	axesHandle = subplot(1,2,ith_view,'Parent',figHandle);
	hold(axesHandle, 'on'); box(axesHandle, 'on'); grid(axesHandle, 'on');
	plotDetails = struct('ViewFrom', views(ith_view), 'AxesHandle', axesHandle);
	fcn_VD_plotVehicleStickFigureRear(vehicleParameters, struct('TireHeights', [0 0.1]), PlotDetails=plotDetails);   % [left right], m
	set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [-1.2 1.2], 'YLim', [-0.1 1.7]);
	title(axesHandle, "from the " + views(ith_view));
end

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','axes')) == 2);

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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');
testVehicle = struct('DistancesFrontTrack', 1.6, 'DistancesRearTrack', 1.4, 'DistancesCGAboveGround', 0.5, 'DistancesHeight', 1.6);
drawPoints = @(states, varargin) fcn_INTERNAL_pointsOnly(testVehicle, states, varargin{:});
fromFront = struct('ViewFrom', "front");

%% TEST case: at rest, everything is where the dimensions say
figNum = 20001;
titleString = sprintf('TEST case: at rest, everything is where the dimensions say');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

points = drawPoints(struct('Y', 10));
assert(max(abs(points.WheelCenters - [9.3 0.3; 10.7 0.3]), [], 'all') < 1E-12);
assert(max(abs(points.SpringTops - [9.57 0.75; 10.43 0.75]), [], 'all') < 1E-12);
assert(max(abs(points.SpringElongations)) < 1E-12);
assert(abs(max(points.Body(:,2)) - 1.6) < 1E-12);
points = drawPoints(struct(), fromFront);
assert(max(abs(points.WheelCenters - [0.8 0.3; -0.8 0.3]), [], 'all') < 1E-12);          % the left wheel is at the right

%% TEST case: heave, a bump and roll change the springs by the amounts geometry says, from both views
figNum = 20002;
titleString = sprintf('TEST case: heave, a bump and roll change the springs by the amounts geometry says, from both views');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

halfSpringTracks = [0.43 0.53];                               % m, rear and front: half the track, less 0.27
viewDetails = {[], fromFront};
for ith_view = 1:2
	points = drawPoints(struct('BodyHeight', 0.05), viewDetails{ith_view});
	assert(max(abs(points.SpringElongations - 0.05)) < 1E-12);
	points = drawPoints(struct('TireHeights', [0.04 -0.02]), viewDetails{ith_view});
	assert(max(abs(points.SpringElongations - [-0.04; 0.02])) < 1E-12);
	points = drawPoints(struct('BodyRoll', 0.02), viewDetails{ith_view});
	assert(max(abs(points.SpringElongations - 0.02*halfSpringTracks(ith_view)*[1; -1])) < 3E-4);   % right side down
end
larger = drawPoints(struct('BodyHeight', 0.01, 'TireHeights', [0.02 0]), struct('MotionDrawGain', 3));
assert(max(abs(larger.SpringElongations - [-0.03; 0.03])) < 1E-12);

%% TEST case: every spring and damper joins its axle to the body, also when leaning
figNum = 20003;
titleString = sprintf('TEST case: every spring and damper joins its axle to the body, also when leaning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

states = struct('Y', 3, 'BodyHeight', 0.03, 'BodyRoll', 0.06, 'TireHeights', [0.05 -0.03]);
points = drawPoints(states);
bottomEdge = points.Body([1 end],:);
for ith_wheel = 1:2
	assert(max(abs(points.Springs{ith_wheel}(1,:) - points.Axles{ith_wheel}(2,:))) < 1E-12);
	assert(max(abs(points.Springs{ith_wheel}(end,:) - points.SpringTops(ith_wheel,:))) < 1E-12);
	assert(max(abs(mean(points.DamperTubes{ith_wheel}(2:3,:), 1) - points.SpringTops(ith_wheel,:))) < 1E-12);
	assert(abs(interp1(bottomEdge(:,1), bottomEdge(:,2), points.SpringTops(ith_wheel,1)) - points.SpringTops(ith_wheel,2)) < 1E-12);
end

%% TEST case: animating moves the same objects, to where a new drawing would put them
figNum = 20004;
titleString = sprintf('TEST case: animating moves the same objects, to where a new drawing would put them');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

firstHandles = fcn_VD_plotVehicleStickFigureRear(testVehicle, struct(), FigNum=figNum);
numObjects = numel(findall(figHandle));
laterHandles = fcn_VD_plotVehicleStickFigureRear(testVehicle, states, PlotDetails=struct('Handles', firstHandles));
assert(isequal(laterHandles, firstHandles) && numel(findall(figHandle)) == numObjects);
bodyHeights = get(laterHandles.Body, 'YData');
assert(max(abs(bodyHeights(:) - points.Body(:,2))) < 1E-12);
close(figHandle);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20005;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{5, struct()}, 'vehicleDescriptor'; ...
	{rmfield(testVehicle, 'DistancesHeight'), struct()}, 'vehicleDescriptorField'; ...
	{testVehicle, 5}, 'vehicleStates'; ...
	{testVehicle, struct('BodyRoll', [0 1])}, 'bodyStates'; ...
	{testVehicle, struct('TireHeights', [0 0 0 0])}, 'tireHeights'; ...
	{testVehicle, struct(), 'PlotDetails', struct('ViewFrom', "side")}, 'viewFrom'; ...
	{testVehicle, struct(), 'PlotDetails', struct('MotionDrawGain', 0)}, 'motionDrawGain'; ...
	{testVehicle, struct(), 'PlotDetails', struct('SpringHeightAtRest', -1)}, 'springHeightAtRest'; ...
	{testVehicle, struct(), 'PlotDetails', struct('Colour', [1 0 0])}, 'plotDetailsField'; ...
	{testVehicle, struct(), 'PlotDetails', 5}, 'plotDetails'; ...
	{testVehicle, struct(), 'FigNum', 1.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_plotVehicleStickFigureRear(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_plotVehicleStickFigureRear:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureRear(testVehicle, struct(), FigNum=-1);
assert(isempty(plotHandles.Body) && ~isempty(drawnPoints.Body));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

	%% Fails because there is no such view
	fcn_VD_plotVehicleStickFigureRear(testVehicle, struct(), PlotDetails=struct('ViewFrom', "top"));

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_pointsOnly
function drawnPoints = fcn_INTERNAL_pointsOnly(vehicle, states, plotDetails)
% The drawing as numbers, with nothing drawn
if nargin < 3
	plotDetails = [];
end
[~, drawnPoints] = fcn_VD_plotVehicleStickFigureRear(vehicle, states, PlotDetails=plotDetails, FigNum=-1);
end % Ends fcn_INTERNAL_pointsOnly
