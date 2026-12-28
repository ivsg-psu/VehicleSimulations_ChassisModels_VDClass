% script_test_fcn_VD_plotVehicleStickFigureSide.m
% tests fcn_VD_plotVehicleStickFigureSide.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotVehicleStickFigureSide
%   % * First write (W184)

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

% The vehicle's dimensions, for every case
load(fullfile(pwd, 'Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

%% DEMO case: a bicycle (single track) at rest
figNum = 10001;
titleString = sprintf('DEMO case: a bicycle (single track) at rest');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   vehicleParameters - the vehicle's dimensions
%   struct()          - the states: none given, so everything is at rest
%   FigNum            - the figure to draw in
[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct(), FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isstruct(plotHandles) && isstruct(drawnPoints));
assert(numel(plotHandles.Tires) == 2);
assert(max(abs(drawnPoints.SpringElongations)) < 1E-12);

%% DEMO case: braking, on a bump, and leaning, side by side
figNum = 10002;
titleString = sprintf('DEMO case: braking, on a bump, and leaning, side by side');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
set(figHandle, 'Units', 'pixels', 'Position', [100 100 760 720]);

caseNames = {'single track, braking: the nose is 2 degrees down', 'single track, the front tire 8 cm up on a bump', ...
	'double track, leaning 4 degrees to its right: the left springs (lighter) are longer'};
caseStates = { ...
	struct('BodyPitch', 2*pi/180), ...           % rad, positive is nose down
	struct('TireHeights', [0.08 0]), ...         % m, [front rear]
	struct('BodyRoll', 4*pi/180)};               % rad, positive is right side down
caseTypes = ["singleTrack" "singleTrack" "doubleTrack"];
for ith_case = 1:3
	axesHandle = subplot(3,1,ith_case,'Parent',figHandle);
	hold(axesHandle, 'on'); box(axesHandle, 'on'); grid(axesHandle, 'on');
	plot(axesHandle, [-3 3], [0 0], '-', 'LineWidth', 3, 'Color', [0.55 0.55 0.55]);   % the road
	plotDetails = struct('BodyType', caseTypes(ith_case), 'AxesHandle', axesHandle);
	fcn_VD_plotVehicleStickFigureSide(vehicleParameters, caseStates{ith_case}, PlotDetails=plotDetails);
	set(axesHandle, 'DataAspectRatio', [1 1 1], 'XLim', [-3.2 3.2], 'YLim', [-0.1 1.7]);
	title(axesHandle, caseNames{ith_case});
	ylabel(axesHandle, 'Height [m]');
end
xlabel(axesHandle, 'Distance from the center of gravity [m]');

% For automatic testing only: check the results
assert(numel(findobj(figHandle,'Type','axes')) == 3);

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
testVehicle = struct('DistancesWheelbase', 2.5, 'DistancesCGFromRearAxle', 1.5, 'DistancesFrontOverhang', 0.8, 'DistancesRearOverhang', 0.7, ...
	'DistancesCGAboveGround', 0.5, 'DistancesHeight', 1.5, 'DistancesFrontTrack', 1.6, 'DistancesRearTrack', 1.4);
drawPoints = @(states, varargin) fcn_INTERNAL_pointsOnly(testVehicle, states, varargin{:});

%% TEST case: at rest, everything is where the dimensions say
figNum = 20001;
titleString = sprintf('TEST case: at rest, everything is where the dimensions say');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

points = drawPoints(struct('X', 10));
assert(isequal(points.WheelOrder, ["front" "rear"]));
assert(max(abs(points.WheelCenters - [11 0.3; 8.5 0.3]), [], 'all') < 1E-12);
assert(max(abs(points.SpringTops - [11 0.75; 8.5 0.75]), [], 'all') < 1E-12);
assert(abs(min(points.Body(:,1)) - 7.8) < 1E-12 && abs(max(points.Body(:,1)) - 11.8) < 1E-12);
assert(abs(max(points.Body(:,2)) - 1.5) < 1E-12);

%% TEST case: heave, a bump and pitch change the springs by the amounts geometry says, with the right signs
figNum = 20002;
titleString = sprintf('TEST case: heave, a bump and pitch change the springs by the amounts geometry says, with the right signs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

points = drawPoints(struct('BodyHeight', 0.05));
assert(max(abs(points.SpringElongations - 0.05)) < 1E-12);
points = drawPoints(struct('TireHeights', [0.04 -0.02]));
assert(max(abs(points.SpringElongations - [-0.04; 0.02])) < 1E-12);
% Nose down: the front spring shortens by about (distance to the CG) x angle
pitch = 0.02;
points = drawPoints(struct('BodyPitch', pitch));
assert(max(abs(points.SpringElongations - [-1.0; 1.5]*pitch)) < 3E-4);

%% TEST case: roll changes a four-wheel car's springs left and right, and a bicycle's not at all
figNum = 20003;
titleString = sprintf('TEST case: roll changes a four-wheel car''s springs left and right, and a bicycle''s not at all');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

doubleTrack = struct('BodyType', "doubleTrack");
points = drawPoints(struct('BodyRoll', 0.05), doubleTrack);
assert(isequal(points.WheelOrder, ["FL" "RL" "RR" "FR"]));
assert(max(abs(points.SpringElongations - 0.05*[0.8; 0.7; -0.7; -0.8])) < 1E-12);   % right side down: right springs shorter
assert(abs(min(points.Body(:,2)) - mean(points.SpringTops(3:4,2))) < 1E-12);        % the body meets the near springs
points = drawPoints(struct('BodyRoll', 0.05));
assert(max(abs(points.SpringElongations)) < 1E-12);
% Tire heights in the order FL RL RR FR, or one per axle
points = drawPoints(struct('TireHeights', [0.01 0.02 0.03 0.04]), doubleTrack);
assert(max(abs(points.WheelCenters - [1 0.31; -1.5 0.32; -1.5 0.33; 1 0.34]), [], 'all') < 1E-12);
points = drawPoints(struct('TireHeights', [0.01 0.02]), doubleTrack);
assert(max(abs(points.WheelCenters(:,2) - [0.31; 0.32; 0.32; 0.31])) < 1E-12);

%% TEST case: every spring and damper joins its wheel to the body, also when leaning
figNum = 20004;
titleString = sprintf('TEST case: every spring and damper joins its wheel to the body, also when leaning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

states = struct('X', 3, 'BodyHeight', 0.03, 'BodyPitch', 0.04, 'TireHeights', [0.05 -0.03]);
points = drawPoints(states);
for ith_wheel = 1:2
	assert(max(abs(points.Springs{ith_wheel}(1,:) - points.WheelCenters(ith_wheel,:))) < 1E-12);
	assert(max(abs(points.Springs{ith_wheel}(end,:) - points.SpringTops(ith_wheel,:))) < 1E-12);
	tubeTop = mean(points.DamperTubes{ith_wheel}(2:3,:), 1);
	assert(max(abs(tubeTop - points.SpringTops(ith_wheel,:))) < 1E-12);
end
% The springs' tops are on the body's bottom edge
bottomEdge = points.Body([1 end],:);
edgeHeights = interp1(bottomEdge(:,1), bottomEdge(:,2), points.SpringTops(:,1));
assert(max(abs(edgeHeights - points.SpringTops(:,2))) < 1E-12);

%% TEST case: MotionDrawGain draws every motion larger
figNum = 20005;
titleString = sprintf('TEST case: MotionDrawGain draws every motion larger');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

larger = drawPoints(struct('BodyHeight', 0.01, 'TireHeights', [0.02 0]), struct('MotionDrawGain', 3));
assert(max(abs(larger.SpringElongations - [-0.03; 0.03])) < 1E-12);

%% TEST case: animating moves the same objects, to where a new drawing would put them
figNum = 20006;
titleString = sprintf('TEST case: animating moves the same objects, to where a new drawing would put them');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

for damperStyle = ["patch" "line"]
	clf(figHandle);
	plotDetails = struct('BodyType', "doubleTrack", 'DamperStyle', damperStyle, 'DamperPosition', "split");
	firstHandles = fcn_VD_plotVehicleStickFigureSide(testVehicle, struct(), PlotDetails=plotDetails, FigNum=figNum);
	numObjects = numel(findall(figHandle));
	plotDetails.Handles = firstHandles;
	laterHandles = fcn_VD_plotVehicleStickFigureSide(testVehicle, states, PlotDetails=plotDetails);
	assert(isequal(laterHandles, firstHandles) && numel(findall(figHandle)) == numObjects);
	expected = drawPoints(states, plotDetails);
	for ith_wheel = 1:4
		assert(isequal(get(laterHandles.Springs(ith_wheel), 'YData')', expected.Springs{ith_wheel}(:,2)));
	end
	bodyHeights = get(laterHandles.Body, 'YData');
	assert(max(abs(bodyHeights(:) - expected.Body(:,2))) < 1E-12);
end
close(figHandle);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20007;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{5, struct()}, 'vehicleDescriptor'; ...
	{rmfield(testVehicle, 'DistancesHeight'), struct()}, 'vehicleDescriptorField'; ...
	{testVehicle, 5}, 'vehicleStates'; ...
	{testVehicle, struct('BodyPitch', [0 1])}, 'bodyStates'; ...
	{testVehicle, struct('TireHeights', [0 0 0 0])}, 'tireHeights'; ...       % four heights for a bicycle
	{testVehicle, struct(), 'PlotDetails', struct('BodyType', "pointMass")}, 'bodyType'; ...
	{testVehicle, struct(), 'PlotDetails', struct('MotionDrawGain', 0)}, 'motionDrawGain'; ...
	{testVehicle, struct(), 'PlotDetails', struct('SpringHeightAtRest', -1)}, 'springHeightAtRest'; ...
	{testVehicle, struct(), 'PlotDetails', struct('Colour', [1 0 0])}, 'plotDetailsField'; ...
	{testVehicle, struct(), 'PlotDetails', 5}, 'plotDetails'; ...
	{testVehicle, struct(), 'FigNum', 1.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_plotVehicleStickFigureSide(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_plotVehicleStickFigureSide:' badCalls{ith_call,2}]), ...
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

[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(testVehicle, struct(), FigNum=-1);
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

	%% Fails because a point mass has no wheels to put springs on
	fcn_VD_plotVehicleStickFigureSide(testVehicle, struct(), PlotDetails=struct('BodyType', "pointMass"));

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
[~, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(vehicle, states, PlotDetails=plotDetails, FigNum=-1);
end % Ends fcn_INTERNAL_pointsOnly
