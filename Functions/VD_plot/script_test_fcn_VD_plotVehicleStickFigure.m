% script_test_fcn_VD_plotVehicleStickFigure.m
% tests fcn_VD_plotVehicleStickFigure.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotVehicleStickFigure
%   % * First write (W072)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a kinematic bicycle, turning left
figNum = 10001;
titleString = sprintf('DEMO case: a kinematic bicycle, turning left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The vehicle's constants: the standard vehicle parameters
load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');

% 2. Its states at one moment: where it is, its heading, and its steering
% angles [front rear] in rad
vehicleStates = struct('X', 10, 'Y', 2, 'Phi', 0.2, 'SteeringAngles', [0.05 0]);

% 3. How to draw it: a single-track "bicycle", wheel angles drawn 5 times
% larger than they are, so the 3 degrees of steering can be seen
plotDetails = struct('BodyType', "singleTrack", 'AngleDrawGain', 5);

% The call, exactly as you would type it:
%   vehicleParameters - the vehicle's dimensions (descriptor)
%   vehicleStates     - pose and steering at this moment
%   PlotDetails       - how to draw it
%   FigNum            - the figure to draw in
[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(vehicleParameters, vehicleStates, PlotDetails=plotDetails, FigNum=figNum);

legend(plotHandles.Axes, 'Location', 'northwest');
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isstruct(plotHandles) && isstruct(drawnPoints));
assert(isequal(size(drawnPoints.Body), [5 2]));
assert(isequal(size(drawnPoints.Wheels), [8 2]));
assert(isequal(drawnPoints.WheelOrder, {'front', 'rear'}));
assert(isempty(drawnPoints.TravelLines) && isempty(drawnPoints.ForceArrows));
assert(contains(get(plotHandles.Wheels, 'DisplayName'), '5x'));
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: the five models, from point mass to dt7dof
% Each model draws only what it has: a point mass has no heading of its
% own; a kinematic bicycle's wheels roll without slip, so their travel
% lines lie along them; st2dof's wheels slip, and lateral tire forces turn
% it; st5dof adds longitudinal forces (green arrows drive, red arrows
% brake); dt7dof has four wheels. All five are at the same moment of a
% left turn.
figNum = 10002;
titleString = sprintf('DEMO case: the five models, from point mass to dt7dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
commonDetails = struct('AngleDrawGain', 5);   % angles drawn 5x

% kinematicPointMass: a dot, its outline at a fixed heading, and its
% direction of travel
pointMassStates = struct('X', 0, 'Y', 24, 'Phi', 0.2);
pointMassDetails = commonDetails; pointMassDetails.BodyType = "pointMass";
fcn_VD_plotVehicleStickFigure(vehicleParameters, pointMassStates, PlotDetails=pointMassDetails, FigNum=figNum);

% kinematicBicycle: steering, and no slip: each wheel travels exactly
% where it points
bicycleStates = struct('X', 0, 'Y', 18, 'Phi', 0.2, 'SteeringAngles', [0.05 0], 'SlipAngles', [0 0]);
bicycleDetails = commonDetails; bicycleDetails.BodyType = "singleTrack"; bicycleDetails.SlipDisplay = "travelLine";
fcn_VD_plotVehicleStickFigure(vehicleParameters, bicycleStates, PlotDetails=bicycleDetails, FigNum=figNum);

% st2dof: steering, slip, and the lateral tire forces [Fx Fy] per axle,
% in N (st2dof has no longitudinal force: Fx = 0)
st2dofStates = struct('X', 0, 'Y', 12, 'Phi', 0.2, 'SteeringAngles', [0.05 0], 'SlipAngles', [-0.02 -0.015], ...
	'TireForces', [0 3000; 0 2500]);
st2dofDetails = bicycleDetails; st2dofDetails.SlipDisplay = "both";
fcn_VD_plotVehicleStickFigure(vehicleParameters, st2dofStates, PlotDetails=st2dofDetails, FigNum=figNum);

% st5dof: also longitudinal forces and wheel torque (front-wheel drive
% here)
st5dofStates = st2dofStates; st5dofStates.Y = 6;
st5dofStates.WheelTorques = [300 0];
st5dofStates.TireForces = [1000 3000; 0 2500];   % 300 N-m on a 0.3 m tire: 1000 N
st5dofDetails = st2dofDetails;
fcn_VD_plotVehicleStickFigure(vehicleParameters, st5dofStates, PlotDetails=st5dofDetails, FigNum=figNum);

% dt7dof: four wheels [FL RL RR FR], each its own torque and force
dt7dofStates = struct('X', 0, 'Y', 0, 'Phi', 0.2, 'SteeringAngles', [0.05 0], 'SlipAngles', [-0.022 -0.016 -0.014 -0.018], ...
	'WheelTorques', [250 -100 -400 150], 'TireForces', [833 1300; -333 1100; -1333 1400; 500 1700]);   % Fx = torque / 0.3 m
dt7dofDetails = commonDetails; dt7dofDetails.BodyType = "doubleTrack"; dt7dofDetails.SlipDisplay = "both";
[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(vehicleParameters, dt7dofStates, PlotDetails=dt7dofDetails, FigNum=figNum);

modelNames = ["kinematicPointMass" "kinematicBicycle" "st2dof" "st5dof" "dt7dof"];
for ith_model = 1:5
	text(plotHandles.Axes, -6, 30 - 6*ith_model, modelNames(ith_model), 'HorizontalAlignment', 'right', 'FontWeight', 'bold');
end
set(plotHandles.Axes, 'XLim', [-12 6]);
sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(drawnPoints.Wheels), [16 2]));
assert(isequal(drawnPoints.WheelOrder, {'FL', 'RL', 'RR', 'FR'}));
assert(isequal(size(drawnPoints.ForceArrows), [8 4]));   % two arrows per wheel: along it and across it
assert(~isempty(findobj(figHandle,'Type','axes')));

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

% A vehicle with round numbers, so every point can be checked by hand:
% CG 2 m behind the front axle and 1 m ahead of the rear one, 1 m
% overhangs, 2 m wide, tracks 1.6 and 1.5 m, tires 0.3 m radius, 0.2 m wide
testVehicle = struct('DistancesWheelbase', 3, 'DistancesCGFromRearAxle', 1, 'DistancesFrontOverhang', 1, ...
	'DistancesRearOverhang', 1, 'DistancesWidth', 2, 'DistancesFrontTrack', 1.6, 'DistancesRearTrack', 1.5, ...
	'TireRadius', 0.3, 'TireWidth', 0.2);
tolerance = 1E-12;

%% TEST case: body and wheels where they belong, heading 0
figNum = 20001;
titleString = sprintf('TEST case: body and wheels where they belong, heading 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), ...
	PlotDetails=struct('BodyType', "doubleTrack"), FigNum=-1);
assert(max(abs(points.Body - [3 1; -2 1; -2 -1; 3 -1; 3 1]), [], 'all') < tolerance);
% Wheel centers, in the order FL RL RR FR
wheelCenters = squeeze(mean(reshape(points.Wheels', 2, 4, 4), 2))';
assert(max(abs(wheelCenters - [2 0.8; -1 0.75; -1 -0.75; 2 -0.8]), [], 'all') < tolerance);
% The front-left wheel's corners: 0.6 m long, 0.2 m wide
assert(max(abs(points.Wheels(1:4,:) - [2.3 0.9; 1.7 0.9; 1.7 0.7; 2.3 0.7]), [], 'all') < tolerance);
assert(isequal(points.WheelOrder, {'FL', 'RL', 'RR', 'FR'}));

%% TEST case: the heading turns everything about the CG, and the position moves it
figNum = 20002;
titleString = sprintf('TEST case: the heading turns everything about the CG, and the position moves it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[~, atZero] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), ...
	PlotDetails=struct('BodyType', "doubleTrack"), FigNum=-1);
[~, turned] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 5, 'Y', -2, 'Phi', pi/2), ...
	PlotDetails=struct('BodyType', "doubleTrack"), FigNum=-1);
% A quarter turn left sends (x, y) to (-y, x)
assert(max(abs(turned.Body - ([-atZero.Body(:,2) atZero.Body(:,1)] + [5 -2])), [], 'all') < tolerance);
assert(max(abs(turned.Wheels - ([-atZero.Wheels(:,2) atZero.Wheels(:,1)] + [5 -2])), [], 'all') < tolerance);

%% TEST case: wheel angles are drawn AngleDrawGain times larger; per-axle values go to both wheels
figNum = 20003;
titleString = sprintf('TEST case: wheel angles are drawn AngleDrawGain times larger; per-axle values go to both wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'SteeringAngles', [0.04 0]);
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('BodyType', "doubleTrack", 'AngleDrawGain', 5), FigNum=-1);
wheelAngle = @(corners) atan2(corners(1,2) - corners(2,2), corners(1,1) - corners(2,1));   % from its rear corner to its front one
assert(abs(wheelAngle(points.Wheels(1:4,:)) - 0.2) < tolerance);     % FL: 5 x 0.04
assert(abs(wheelAngle(points.Wheels(13:16,:)) - 0.2) < tolerance);   % FR: the front axle's value too
assert(abs(wheelAngle(points.Wheels(5:8,:))) < tolerance);           % RL: not steered
% The same angles given per wheel [FL RL RR FR] give the same drawing
statesHere.SteeringAngles = [0.04 0 0 0.04];
[~, perWheel] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('BodyType', "doubleTrack", 'AngleDrawGain', 5), FigNum=-1);
assert(max(abs(perWheel.Wheels - points.Wheels), [], 'all') < tolerance);

%% TEST case: travel lines are along the wheel angle plus the slip angle, with the same gain
figNum = 20004;
titleString = sprintf('TEST case: travel lines are along the wheel angle plus the slip angle, with the same gain');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

statesHere = struct('X', 0, 'Y', 0, 'Phi', 0.3, 'SteeringAngles', [0.04 0], 'SlipAngles', [-0.01 -0.02]);
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "travelLine", 'AngleDrawGain', 4, 'TravelLineLength', 3), FigNum=-1);
frontLine = points.TravelLines(1:2,:);
rearLine = points.TravelLines(4:5,:);
assert(all(isnan(points.TravelLines(3,:))));
lineAngle = @(ends) atan2(ends(2,2) - ends(1,2), ends(2,1) - ends(1,1));
assert(abs(lineAngle(frontLine) - (0.3 + 4*(0.04 - 0.01))) < tolerance);
assert(abs(lineAngle(rearLine) - (0.3 + 4*(0 - 0.02))) < tolerance);
assert(abs(norm(diff(frontLine)) - 3) < tolerance);
% Centered on the wheel: the front line's middle is the front axle, 2 m ahead of the CG
assert(max(abs(mean(frontLine) - 2*[cos(0.3) sin(0.3)])) < tolerance);

%% TEST case: force arrows turn with the wheel as drawn, at ForceScale meters per newton
figNum = 20005;
titleString = sprintf('TEST case: force arrows turn with the wheel as drawn, at ForceScale meters per newton');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'SteeringAngles', [0.1 0], 'TireForces', [500 2000; 1000 0]);
% Components (the default): two rows per wheel, along the wheel then across it
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "forceArrow", 'AngleDrawGain', 2, 'ForceScale', 1/1000), FigNum=-1);
assert(isequal(size(points.ForceArrows), [4 4]));
% Front, drawn at 0.2 rad: 500 N along the wheel, 2000 N out of its left side
assert(max(abs(points.ForceArrows(1,:) - [2 0 0.5*[cos(0.2) sin(0.2)]])) < tolerance);
assert(max(abs(points.ForceArrows(2,:) - [2 0 2*[-sin(0.2) cos(0.2)]])) < tolerance);
% Rear, straight: 1000 N forward, nothing across
assert(max(abs(points.ForceArrows(3,:) - [-1 0 1 0])) < tolerance);
assert(max(abs(points.ForceArrows(4,:) - [-1 0 0 0])) < tolerance);
% Total: one arrow per wheel, the sum of the two
[~, totals] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "forceArrow", 'AngleDrawGain', 2, 'ForceScale', 1/1000, 'ForceArrowStyle', "total"), FigNum=-1);
assert(isequal(size(totals.ForceArrows), [2 4]));
assert(max(abs(totals.ForceArrows(1,3:4) - (points.ForceArrows(1,3:4) + points.ForceArrows(2,3:4)))) < tolerance);

%% TEST case: a kinematic model's travel lines (zero slip) lie exactly along its wheels
figNum = 20012;
titleString = sprintf('TEST case: a kinematic model''s travel lines (zero slip) lie exactly along its wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

statesHere = struct('X', 0, 'Y', 0, 'Phi', 0.3, 'SteeringAngles', [0.05 0], 'SlipAngles', [0 0]);
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "travelLine", 'AngleDrawGain', 5), FigNum=-1);
assert(abs(lineAngle(points.TravelLines(1:2,:)) - wheelAngle(points.Wheels(1:4,:))) < tolerance);   % front
assert(abs(lineAngle(points.TravelLines(4:5,:)) - wheelAngle(points.Wheels(5:8,:))) < tolerance);   % rear

%% TEST case: drive, brake and lateral arrows are drawn in their own colors
figNum = 20013;
titleString = sprintf('TEST case: drive, brake and lateral arrows are drawn in their own colors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Front wheel drives (+500 N), rear wheel brakes (-300 N)
statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'TireForces', [500 2000; -300 1500]);
[plotHandles, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "forceArrow", 'DriveForceColor', [0 1 0], 'BrakeForceColor', [1 0 0], 'LateralForceColor', [1 0 1]), FigNum=figNum);
assert(numel(plotHandles.ForceArrows) == 3);
assert(isequal(points.ForceArrowKinds, ["drive"; "lateral"; "brake"; "lateral"]));
assert(isequal(get(plotHandles.ForceArrows(1), 'Color'), [0 1 0]) && isequal(get(plotHandles.ForceArrows(2), 'Color'), [1 0 0]) ...
	&& isequal(get(plotHandles.ForceArrows(3), 'Color'), [1 0 1]));
% Default 1 m = 1000 N; each quiver has one arrow per wheel, zero where the wheel's force is of the other kind
assert(isequal(get(plotHandles.ForceArrows(1), 'UData'), [0.5; 0]));    % drive: front only
assert(isequal(get(plotHandles.ForceArrows(2), 'UData'), [0; -0.3]));   % brake: rear only
assert(contains(get(plotHandles.ForceArrows(1), 'DisplayName'), 'drive') && contains(get(plotHandles.ForceArrows(2), 'DisplayName'), 'brake'));
% Animating: the front wheel switches to braking; the same objects follow
detailsHere = struct('SlipDisplay', "forceArrow", 'Handles', plotHandles);
statesHere.TireForces = [-400 2000; -300 1500];
laterHandles = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere);
assert(isequal(laterHandles.ForceArrows, plotHandles.ForceArrows));
assert(isequal(get(laterHandles.ForceArrows(1), 'UData'), [0; 0]) && isequal(get(laterHandles.ForceArrows(2), 'UData'), [-0.4; -0.3]));
% "total": one arrow per wheel, in the lateral color
plotHandles = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('SlipDisplay', "forceArrow", 'ForceArrowStyle', "total", 'LateralForceColor', [1 0 1]), FigNum=figNum);
assert(isscalar(plotHandles.ForceArrows) && isequal(get(plotHandles.ForceArrows, 'Color'), [1 0 1]));
close(figHandle);

%% TEST case: wheels are plain gray, or with WheelColors "torque" blend red (brake), blue (none), green (drive)
figNum = 20006;
titleString = sprintf('TEST case: wheels are plain gray, or with WheelColors "torque" blend red (brake), blue (none), green (drive)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'WheelTorques', [-500 0 250 900]);
% The default: plain gray, whatever the torques
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('BodyType', "doubleTrack", 'MaxTorque', 500), FigNum=-1);
assert(isequal(points.WheelColors, repmat([0.2 0.2 0.2], 4, 1)));
% Colored by torque
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, ...
	PlotDetails=struct('BodyType', "doubleTrack", 'MaxTorque', 500, 'WheelColors', "torque"), FigNum=-1);
assert(max(abs(points.WheelColors(1,:) - [0.85 0.10 0.10])) < tolerance);                    % full brake
assert(max(abs(points.WheelColors(2,:) - [0.15 0.35 0.85])) < tolerance);                    % none
assert(max(abs(points.WheelColors(3,:) - ([0.15 0.35 0.85] + [0.10 0.65 0.20])/2)) < tolerance);   % half drive
assert(max(abs(points.WheelColors(4,:) - [0.10 0.65 0.20])) < tolerance);                    % more than full: full
% No torques: every wheel dark gray
[~, points] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), FigNum=-1);
assert(isequal(points.WheelColors, repmat([0.2 0.2 0.2], 2, 1)));

%% TEST case: a point mass's outline keeps BodyHeading whatever its direction of travel
figNum = 20007;
titleString = sprintf('TEST case: a point mass''s outline keeps BodyHeading whatever its direction of travel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pointMassDetails = struct('BodyType', "pointMass", 'TravelLineLength', 2);
[~, headingZero] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 1, 'Y', 1, 'Phi', 0), PlotDetails=pointMassDetails, FigNum=-1);
[~, headingOne] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 1, 'Y', 1, 'Phi', 1), PlotDetails=pointMassDetails, FigNum=-1);
assert(max(abs(headingZero.Body - headingOne.Body), [], 'all') < tolerance);
assert(max(abs(headingOne.TravelLines - [1 1; 1 + 2*cos(1) 1 + 2*sin(1)]), [], 'all') < tolerance);
assert(isequal(headingOne.Dot, [1 1]) && isempty(headingOne.Wheels));

%% TEST case: passing Handles back moves the same objects, and draws nothing new
figNum = 20008;
titleString = sprintf('TEST case: passing Handles back moves the same objects, and draws nothing new');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

detailsHere = struct('BodyType', "doubleTrack", 'SlipDisplay', "both", 'WheelColors', "torque");
statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'SlipAngles', [-0.02 -0.01], 'TireForces', [0 1000; 0 800], 'WheelTorques', [100 -100]);
firstHandles = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere, FigNum=figNum);
numberOfObjects = numel(findall(figHandle));
for ith_frame = 1:5
	statesHere.X = ith_frame; statesHere.Phi = 0.1*ith_frame; statesHere.WheelTorques = [100 -100]*(-1)^ith_frame;
	detailsHere.Handles = firstHandles;
	laterHandles = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere);
end
assert(numel(findall(figHandle)) == numberOfObjects);
assert(isequal(laterHandles.Body, firstHandles.Body) && isequal(laterHandles.ForceArrows, firstHandles.ForceArrows));
[~, expected] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere, FigNum=-1);
assert(max(abs(get(laterHandles.Body, 'Vertices') - expected.Body), [], 'all') < tolerance);
assert(max(abs(get(laterHandles.Wheels, 'FaceVertexCData') - expected.WheelColors), [], 'all') < tolerance);

%% TEST case: AxesHandle draws in the given axes, and opens no figure
figNum = 20009;
titleString = sprintf('TEST case: AxesHandle draws in the given axes, and opens no figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axesHere = axes(figHandle);
numberOfFigures = numel(findall(groot, 'Type', 'figure'));
plotHandles = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), PlotDetails=struct('AxesHandle', axesHere));
assert(numel(findall(groot, 'Type', 'figure')) == numberOfFigures);
assert(isequal(plotHandles.Axes, axesHere) && isequal(get(plotHandles.Body, 'Parent'), axesHere));
assert(strcmp(get(plotHandles.Wheels, 'DisplayName'), 'wheels'));   % gain 1: no note

%% TEST case: the positional form gives the same result; both forms at once is an error
figNum = 20010;
titleString = sprintf('TEST case: the positional form gives the same result; both forms at once is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

detailsHere = struct('BodyType', "doubleTrack", 'AngleDrawGain', 3);
statesHere = struct('X', 2, 'Y', 1, 'Phi', 0.4, 'SteeringAngles', [0.05 0]);
[~, nameValuePoints] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere, FigNum=-1);
[~, positionalPoints] = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, detailsHere, -1);
assert(isequaln(nameValuePoints, positionalPoints));   % isequaln: the NaN gaps between axle lines count as equal
didError = false;
try
	fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, detailsHere, PlotDetails=detailsHere);
catch errorStruct
	didError = strcmp(errorStruct.identifier, 'fcn_VD_plotVehicleStickFigure:bothForms');
end
assert(didError);

%% TEST case: inputs that cannot be drawn are refused, with a message saying why
figNum = 20011;
titleString = sprintf('TEST case: inputs that cannot be drawn are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodStates = struct('X', 0, 'Y', 0, 'Phi', 0);
badCalls = { ...
	{testVehicle, goodStates, struct('SlipDisplay', "travelLine")}, 'slipDisplay'; ...     % no SlipAngles: a kinematic model
	{testVehicle, goodStates, struct('SlipDisplay', "forceArrow")}, 'slipDisplay'; ...     % no TireForces
	{testVehicle, goodStates, struct('BodyType', "pointMass", 'SlipDisplay', "both")}, 'slipDisplay'; ...
	{testVehicle, goodStates, struct('Colour', [1 0 0])}, 'plotDetailsField'; ...         % misspelled field
	{testVehicle, goodStates, struct('BodyType', "tricycle")}, 'bodyType'; ...
	{rmfield(testVehicle, 'DistancesWidth'), goodStates, []}, 'vehicleDescriptorField'; ...
	{rmfield(testVehicle, 'DistancesRearTrack'), goodStates, struct('BodyType', "doubleTrack")}, 'vehicleDescriptorField'; ...
	{testVehicle, struct('X', [0 1], 'Y', [0 1], 'Phi', [0 0]), []}, 'pose'; ...      % a whole run, not one moment
	{testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0, 'SteeringAngles', [0 0 0]), []}, 'wheelValues'};
for ith_call = 1:size(badCalls, 1)
	didError = false;
	try
		fcn_VD_plotVehicleStickFigure(badCalls{ith_call,1}{:}, []);
	catch errorStruct
		didError = strcmp(errorStruct.identifier, ['fcn_VD_plotVehicleStickFigure:' badCalls{ith_call,2}]);
	end
	assert(didError, 'Bad call %d was not refused as %s', ith_call, badCalls{ith_call,2});
end
close all;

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

[plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), FigNum=-1);
assert(isempty(plotHandles.Body) && isequal(size(drawnPoints.Body), [5 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(isempty(figHandles));

%% Compare speeds of normal mode (updating handles) and fast mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figHandle = figure(figNum); clf(figHandle);

Niterations = 200;
detailsHere = struct('BodyType', "doubleTrack", 'SlipDisplay', "both");
statesHere = struct('X', 0, 'Y', 0, 'Phi', 0, 'SlipAngles', [-0.02 -0.01], 'TireForces', [0 1000; 0 800], 'WheelTorques', [100 -100]);
fprintf(1,'Timing %.0f calls in each of two modes (about 1 s)...\n', Niterations);
detailsHere.Handles = fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere, FigNum=figNum);
tic;
for ith_test = 1:Niterations
	statesHere.X = 0.01*ith_test;
	fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
	statesHere.X = 0.01*ith_test;
	fcn_VD_plotVehicleStickFigure(testVehicle, statesHere, PlotDetails=detailsHere, FigNum=-1);
end
fast_method = toc;
close(figHandle);
fprintf(1,'Average time per call (ms): updating a drawing %.3f, fast mode (points only) %.3f\n', ...
	slow_method*1000/Niterations, fast_method*1000/Niterations);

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

	%% Fails because the slip is to be drawn, but a kinematic model has no slip angles
	fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), PlotDetails=struct('SlipDisplay', "travelLine"));

	%% Fails because PlotDetails has a misspelled field
	fcn_VD_plotVehicleStickFigure(testVehicle, struct('X', 0, 'Y', 0, 'Phi', 0), PlotDetails=struct('Colour', [1 0 0]));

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
