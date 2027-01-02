%% script_demo_VD_vehicleParameters
% Demo: what describes a car in this library, and what one value does to its
% motion. Panel 1: what a vehicle file holds, and who reads it. Panel 2: the lengths
% and the center of mass. Panel 3: the load on each axle. Panel 4: the tires. Panel
% 5: three cars that differ in one value, with the same steering. Panel 6: the main
% points, and a button that opens the parameter window. Panels 3 and 5 are
% animated, once each.
%
% The button opens fcn_VD_vehicleParameterWindow (W127), where a reader sees and
% changes every value, one group at a time. The window works on a COPY of the Prius
% file, in the computer's temporary folder, so the file in Data is never changed. To
% edit your own vehicle, give fcn_VD_vehicleParameterWindow your own file instead.
% Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_vehicleParameters.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_vehicleParameters
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_vehicleParameters
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: lengths in m (a tire's sizes in mm), masses in kg, forces in N, angles in
% degrees (deg), speeds in m/s, yaw rates in deg/s and times in s.
%
% This script was written on 2026_12_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * First write: moved out of the demo list in fcn_VD_demoRunExample,
%   %   so every menu option calls a script (Sean, 2026-12-05 23:45)
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * Opens the stepped window, fcn_VD_vehicleParameterWindow (W127,
%   %   D185), instead of the command-window menu
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * Six panels that explain the values, and a button on the last one that
%   %   opens the window (W205, Q461 A); before, the demo only opened the window
%   % * Each start of the demo has a copy of its own, made when the button is
%   %   first pressed, so an older window that is still open cannot write over it
%   % * Demo script v2.2 (template v1.11)

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
massMovedBack = 0.3;                 % m, how much farther back the center of mass goes, panels 3 and 5
otherRearCoefficient = 8;            % per rad, the rear tires' cornering coefficient in panel 5's third car
drivingSpeed = 25;                   % m/s, panel 5
steeringDegrees = 1;                 % deg at the front wheels, panel 5
drivingTime = 4;                     % s, panel 5
largestSlipAngle = 3;                % deg, panel 4
secondsPerSlide = 2;                 % s, how long the center of mass takes to slide back, panel 3
secondsPerFrame = 0.04;              % s, both animations
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtRest = 1;                   % s, how long an animation stands still at its end (panel 3: also at its start)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st2dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: What a vehicle''s parameters are, and what they do', demoLabel);

%% The work: every result the panels show, computed first
% The runs take less than a second, so they are not stored
committedVehicleFile = fullfile(pwd, 'Data', 'vehicleParameters_2013ToyotaPriusFour.mat');   % only ever read
vehicleFile = load(committedVehicleFile, 'vehicleParameters');
prius = vehicleFile.vehicleParameters;

% The copy the window works on. A new name at every start, and the file is made when
% the button is first pressed: a demo that only plays leaves no file behind
demoVehicleFile = fullfile(tempdir, sprintf('vehicleParameters_VDClassDemoCopy_%s.mat', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'))));

% What the file holds, by group
valueGroups = fcn_INTERNAL_groupValues(prius);
numValues = sum([valueGroups.NumValues]);

% The load on each axle, [front rear], with the center of mass a distance ahead of
% the rear axle
weight = prius.Mass*9.81;                                                                  % N
axleLoadsAt = @(distance) weight*[distance, prius.DistancesWheelbase - distance]/prius.DistancesWheelbase;   % N
massPlace = prius.DistancesCGFromRearAxle;                                                 % m ahead of the rear axle
loadsInFile = axleLoadsAt(massPlace);                                                      % N
loadsFartherBack = axleLoadsAt(massPlace - massMovedBack);                                 % N

% The tires: sizes from the marking, and the side force of each axle
tireSizes = fcn_INTERNAL_readMarking(prius.TireSidewallMarkings);                          % m
slipAngles = linspace(0, largestSlipAngle, 13)';                                           % deg
sideForces = zeros(numel(slipAngles), 2);                                                  % N, [front rear]
for ith_angle = 1:numel(slipAngles)
	% (ISO signs: a force to the left needs a negative slip angle)
	sideForces(ith_angle,:) = reshape(fcn_VD_st2dofTireForcesLinear(-pi/180*slipAngles(ith_angle)*[1 1], prius, -1), 1, 2);
end
forcePerDegree = sideForces(end,:)/slipAngles(end);                                        % N per deg, [front rear]

% Three cars with the same steering: as in the file, and two with one value changed
carMassBack = prius;
carMassBack.DistancesCGFromRearAxle = massPlace - massMovedBack;
carOtherTires = prius;
carOtherTires.TireRearCorneringCoefficient = otherRearCoefficient;
turnCars = {prius, carMassBack, carOtherTires};
clear turnRuns   % another demo run from the same menu may have left its own (B025)
for ith_car = 3:-1:1
	[states, times] = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 drivingTime], [0 pi/180*steeringDegrees; drivingTime pi/180*steeringDegrees], turnCars{ith_car}, drivingSpeed, -1);
	turnRuns(ith_car) = struct('Times', times, 'X', states(:,3), 'Y', states(:,4), 'Phi', states(:,5), 'YawRate', 180/pi*states(:,2));   % s, m, m, rad, deg/s
end
settledYawRates = arrayfun(@(run) run.YawRate(end), turnRuns);                             % deg/s

% Which samples the animations show. Each plays once
numRestFrames = round(secondsAtRest/secondsPerFrame);
slidePlaces = [repmat(massPlace, 1, numRestFrames), linspace(massPlace, massPlace - massMovedBack, round(secondsPerSlide/secondsPerFrame)), ...
	repmat(massPlace - massMovedBack, 1, numRestFrames)];                                  % m, one per frame
turnFrames = 1:round(secondsPerFrame/(times(2) - times(1))):numel(times);
turnFrames = [turnFrames, repmat(turnFrames(end), 1, numRestFrames)];

%% The panels: one per step of the story
makePanel = @(heading, body, numSteps, seconds, drawFunction) struct('Lines', {{heading; body}}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
panels = [ ...
	makePanel('Panel 1 (goal): See what describes a car in this library, and what one value does to its motion', sprintf(['A vehicle file holds %d values in %d groups. Models, tires, speed plans and drawings all read the same file. ' ...
		'CG is the center of gravity, here the same point as the center of mass.'], numValues, numel(valueGroups)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawFile(demoAxes, prius, valueGroups)); ...
	makePanel('Panel 2: The lengths, drawn to scale', sprintf(['The front axle is blue and the rear axle is orange, here and in the next panels. ' ...
		'The center of mass is %.2f m ahead of the rear axle and %.2f m behind the front axle, so it is closer to the front.'], massPlace, prius.DistancesWheelbase - massPlace), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawLengths(demoAxes, prius, tireSizes)); ...
	makePanel('Panel 3: The closer axle carries more', sprintf(['In the file, the front axle carries %.0f N, %.0f%% of the weight. ' ...
		'With the center of mass %g m farther back, the two axles carry almost the same: %.0f N in front and %.0f N in the rear.'], ...
		loadsInFile(1), 100*loadsInFile(1)/weight, massMovedBack, loadsFartherBack), ...
		numel(slidePlaces), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawLoads(demoAxes, prius, tireSizes, axleLoadsAt, massPlace - massMovedBack, slidePlaces(stepIndex))); ...
	makePanel('Panel 4: The tires', sprintf(['Left: the size marking gives the tire''s width, sidewall and rim, and so its radius, %.0f mm. ' ...
		'Right: the SLIP ANGLE is the angle between where a tire points and where it goes. The side force grows with it, and how steeply is the cornering coefficient times the load: ' ...
		'%.0f N per degree in front, %.0f N per degree in the rear.'], 1000*tireSizes.Radius, forcePerDegree), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawTires(demoAxes, prius, tireSizes, slipAngles, sideForces, loadsInFile)); ...
	makePanel('Panel 5: What one value does to the motion', sprintf(['Three cars steer %g degree at %g m/s. With the center of mass %g m farther back, the turn is almost the same: each axle''s stiffness follows its load, so they shift together. ' ...
		'With %g instead of %g per rad for the rear tires, the car turns %.0f%% faster: %.1f instead of %.1f deg/s.'], ...
		steeringDegrees, drivingSpeed, massMovedBack, otherRearCoefficient, prius.TireRearCorneringCoefficient, 100*(settledYawRates(3)/settledYawRates(1) - 1), settledYawRates([3 1])), ...
		numel(turnFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawTurns(demoAxes, turnCars, turnRuns, turnFrames(stepIndex), ...
			{'as in the file', sprintf('center of mass %g m farther back', massMovedBack), sprintf('rear tires %g instead of %g per rad', otherRearCoefficient, prius.TireRearCorneringCoefficient)})); ...
	makePanel('Panel 6 (main points): Press the button to see and change the values yourself', sprintf(['The window shows all %d values, one group at a time, and draws what they mean. It refuses values out of range, and its last step lists the changes and warns of conflicts. ' ...
		'It works on a copy of the file: Save writes to that copy, and the window then says where it is.'], numValues), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawWindowPanel(demoAxes, committedVehicleFile, demoVehicleFile, { ...
		sprintf('One file holds the car''s %d values, in %d groups (panel 1).', numValues, numel(valueGroups)); ...
		'The center of mass sets each axle''s load (panel 3), and the load its tires'' stiffness (panel 4).'; ...
		sprintf('One value can change a turn by %.0f%%, and another hardly at all (panel 5).', 100*(settledYawRates(3)/settledYawRates(1) - 1))}))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_vehicleParameters', StartPanel=startPanel, FigureSize=[1000 900]);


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_groupValues
function valueGroups = fcn_INTERNAL_groupValues(vehicleParameters)
% The values a vehicle file holds, sorted into the groups that the parameter window
% shows. The fields come from the template; each group is known by how its fields'
% names start
groupStarts = { ...
	'Vehicle', ["Year" "Make" "Model" "Trim"]; ...
	'Masses', "Mass"; ...
	'Lengths and CG', ["Distances" "MinimumTurnRadius"]; ...
	'Inertia', ["Ixx" "Iyy" "Izz"]; ...
	'Tires and steering', ["Tire" "Steering"]; ...
	'Engine', ["Engine" "Acceleration"]};
template = fcn_VD_vehicleParameterTemplate(FigNum=-1);
fieldNames = string(fieldnames(template));
isCompanion = endsWith(fieldNames, ["_Text" "_PrintFormat" "_AllowableRange" "_Units"]);       % they describe a value
isStructure = cellfun(@isstruct, struct2cell(template));                                    % worked out from the values
fieldNames = fieldNames(~isCompanion & ~isStructure & isfield(vehicleParameters, cellstr(fieldNames)));
for ith_group = size(groupStarts,1):-1:1
	valueGroups(ith_group) = struct('Name', groupStarts{ith_group,1}, 'NumValues', sum(startsWith(fieldNames, groupStarts{ith_group,2})));
end
if sum([valueGroups.NumValues]) ~= numel(fieldNames)
	error('A field of fcn_VD_vehicleParameterTemplate is in no group: add it to groupStarts.');
end
end % Ends fcn_INTERNAL_groupValues

%% fcn_INTERNAL_readMarking
function tireSizes = fcn_INTERNAL_readMarking(sidewallMarking)
% A tire's sizes, in m, from a marking such as P195/65R15: width in mm, sidewall in
% percent of the width, rim diameter in inches
tokens = regexp(char(sidewallMarking), '(\d{3})/(\d{2})R(\d{2})', 'tokens', 'once');
numbers = str2double(tokens);
tireSizes = struct('Numbers', numbers, 'Width', numbers(1)/1000, 'Sidewall', numbers(1)/1000*numbers(2)/100, 'RimRadius', numbers(3)*0.0254/2);
tireSizes.Radius = tireSizes.RimRadius + tireSizes.Sidewall;
end % Ends fcn_INTERNAL_readMarking

%% fcn_INTERNAL_drawFile
function stepLines = fcn_INTERNAL_drawFile(demoAxes, vehicleParameters, valueGroups)
% Panel 1: the groups of values, each with an example, and who reads them
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
wordAxes = fcn_INTERNAL_blankTile(demoAxes, [0.04 0.01 0.92 0.74]);
set(wordAxes, 'XLim', [0 10], 'YLim', [0 7]);
examples = { ...
	sprintf('%d %s %s %s', vehicleParameters.Year, vehicleParameters.Make, vehicleParameters.Model, vehicleParameters.Trim); ...
	sprintf('mass %.0f kg', vehicleParameters.Mass); ...
	sprintf('wheelbase %.2f m', vehicleParameters.DistancesWheelbase); ...
	sprintf('about the vertical axis %.0f kg-m^2', vehicleParameters.Izz); ...
	sprintf('size marking %s', vehicleParameters.TireSidewallMarkings); ...
	sprintf('%.1f L, %d cylinders', vehicleParameters.EngineDisplacement, vehicleParameters.EngineCylinders)};
text(wordAxes, 2.8, 6.72, sprintf('The file: %d %s %s', vehicleParameters.Year, vehicleParameters.Make, vehicleParameters.Model), 'FontSize', 13, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
for ith_group = 1:numel(valueGroups)
	top = 6.35 - (ith_group - 1)*1.05;
	rectangle(wordAxes, 'Position', [0.05 top-0.90 5.5 0.90], 'Curvature', 0.12, 'FaceColor', [0.94 0.94 0.94], 'EdgeColor', c.Car);
	text(wordAxes, 0.25, top - 0.27, sprintf('%s: %d values', valueGroups(ith_group).Name, valueGroups(ith_group).NumValues), 'FontSize', 12, 'FontWeight', 'bold');
	text(wordAxes, 0.25, top - 0.64, examples{ith_group}, 'FontSize', 11, 'Color', c.Dark);
end
readers = {'Models', 'how the car moves'; 'Tires', 'how hard they push'; 'Speed plans', 'how fast it can go'; 'Drawings', 'what it looks like'};
text(wordAxes, 8.45, 6.72, 'Who reads it', 'FontSize', 13, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
for ith_reader = 1:size(readers,1)
	middle = 5.55 - (ith_reader - 1)*1.5;
	rectangle(wordAxes, 'Position', [7.0 middle-0.5 2.9 1], 'Curvature', 0.12, 'FaceColor', [0.88 0.93 1], 'EdgeColor', c.Notes, 'LineWidth', 1.3);
	text(wordAxes, 8.45, middle + 0.2, readers{ith_reader,1}, 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	text(wordAxes, 8.45, middle - 0.2, readers{ith_reader,2}, 'FontSize', 11, 'HorizontalAlignment', 'center');
	fcn_INTERNAL_arrow(wordAxes, [], [5.7 3.3], [6.95 middle], c.Notes, 2, 0.25);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawFile

%% fcn_INTERNAL_drawLengths
function stepLines = fcn_INTERNAL_drawLengths(demoAxes, vehicleParameters, tireSizes)
% Panel 2: the car from the side and from above, at one scale, with its lengths. The
% rear axle is at x = 0
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
carAxes = fcn_INTERNAL_blankTile(demoAxes, [0.02 0.01 0.96 0.75]);
wheelbase = vehicleParameters.DistancesWheelbase;
massPlace = vehicleParameters.DistancesCGFromRearAxle;
massHeight = vehicleParameters.DistancesCGAboveGround;
rearEnd = -vehicleParameters.DistancesRearOverhang;
frontEnd = wheelbase + vehicleParameters.DistancesFrontOverhang;
beside = rearEnd - 0.2;                                                                    % m, where the upright dimensions stand

% From the side
fcn_INTERNAL_drawSideView(carAxes, vehicleParameters, tireSizes);
fcn_INTERNAL_massMark(carAxes, massPlace, massHeight, c.Dark);
text(carAxes, massPlace, massHeight + 0.24, 'center of mass', 'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
dimension = @(from, to, words, wordsAt, color, alignment) fcn_INTERNAL_dimension(carAxes, from, to, words, wordsAt, color, alignment);
dimension([rearEnd 1.68], [frontEnd 1.68], sprintf('length %.2f m', vehicleParameters.DistancesLength), [0 0.14], c.Dark, 'center');
dimension([0 -0.18], [massPlace -0.18], sprintf('b = %.2f m', massPlace), [0 -0.16], c.Rear, 'center');
dimension([massPlace -0.18], [wheelbase -0.18], sprintf('a = %.2f m', wheelbase - massPlace), [0 -0.16], c.Front, 'center');
dimension([0 -0.55], [wheelbase -0.55], sprintf('wheelbase %.2f m', wheelbase), [0 -0.16], c.Dark, 'center');
dimension([massPlace 0], [massPlace massHeight-0.1], sprintf('height %.2f m', massHeight), [-0.1 0.05], c.Dark, 'right');
dimension([beside 0], [beside vehicleParameters.DistancesHeight], sprintf('roof %.2f m', vehicleParameters.DistancesHeight), [-0.1 0], c.Dark, 'right');

% From above: the library's own drawing
middleY = -1.95;                                                                           % m, where the car's center line is drawn
descriptor = vehicleParameters;
descriptor.TireRadius = tireSizes.Radius;
descriptor.TireWidth = tireSizes.Width;
carHandles = fcn_VD_plotVehicleStickFigure(descriptor, struct('X', massPlace, 'Y', middleY, 'Phi', 0), PlotDetails=struct('BodyType', "doubleTrack", 'Color', c.Car, 'AxesHandle', carAxes));
set(carHandles.Wheels, 'FaceVertexCData', [c.Front; c.Rear; c.Rear; c.Front]);              % front left, rear left, rear right, front right
fcn_INTERNAL_massMark(carAxes, massPlace, middleY, c.Dark);
halfWidth = vehicleParameters.DistancesWidth/2;
halfTrack = vehicleParameters.DistancesFrontTrack/2;
dimension([beside middleY-halfWidth], [beside middleY+halfWidth], sprintf('width %.2f m', 2*halfWidth), [-0.1 0], c.Dark, 'right');
dimension([frontEnd+0.2 middleY-halfTrack], [frontEnd+0.2 middleY+halfTrack], sprintf('front track %.2f m', 2*halfTrack), [0.1 0], c.Front, 'left');

text(carAxes, rearEnd - 1.9, 1.68, 'From the side', 'FontSize', 12, 'FontWeight', 'bold');
text(carAxes, rearEnd - 1.9, middleY + 1.0, 'From above', 'FontSize', 12, 'FontWeight', 'bold');
text(carAxes, frontEnd + 0.3, 1.0, 'front axle', 'FontSize', 12, 'FontWeight', 'bold', 'Color', c.Front);
text(carAxes, frontEnd + 0.3, 0.72, 'rear axle', 'FontSize', 12, 'FontWeight', 'bold', 'Color', c.Rear);
set(carAxes, 'DataAspectRatio', [1 1 1], 'XLim', [rearEnd-1.95 frontEnd+1.95], 'YLim', [-2.95 1.95]);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawLengths

%% fcn_INTERNAL_drawLoads
function stepLines = fcn_INTERNAL_drawLoads(demoAxes, vehicleParameters, tireSizes, axleLoadsAt, lastPlace, placeNow)
% Panel 3, one frame: the weight and the two axle loads as arrows on the car, and a
% dot on each line of the plot below. placeNow: where the center of mass is, m ahead
% of the rear axle
stepLines = {};
newtonsPerMeter = 9000;                                                                    % how long the arrows are drawn
wheelbase = vehicleParameters.DistancesWheelbase;
placeInFile = vehicleParameters.DistancesCGFromRearAxle;
massHeight = vehicleParameters.DistancesCGAboveGround;
loads = axleLoadsAt(placeNow);                                                             % N, [front rear]
weight = sum(loads);
c = fcn_INTERNAL_colors;
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	carAxes = fcn_INTERNAL_blankTile(demoAxes, [0.02 0.38 0.96 0.38]);
	fcn_INTERNAL_drawSideView(carAxes, vehicleParameters, tireSizes);
	fcn_INTERNAL_massMark(carAxes, placeInFile, massHeight, c.Dark);                        % where it is in the file: stays
	held.Mark = fcn_INTERNAL_massMark(carAxes, placeInFile, massHeight, c.Dark);
	held.WeightArrow = fcn_INTERNAL_arrow(carAxes, [], [0 1], [0 0], c.Dark, 5, 0.17);
	held.FrontArrow = fcn_INTERNAL_arrow(carAxes, [], [0 0], [0 1], c.Front, 5, 0.17);
	held.RearArrow = fcn_INTERNAL_arrow(carAxes, [], [0 0], [0 1], c.Rear, 5, 0.17);
	text(carAxes, wheelbase + 1.15, 1.72, {'weight:', sprintf('%.0f kg x 9.81 m/s^2', vehicleParameters.Mass), sprintf('= %.0f N', weight)}, 'FontSize', 12, 'FontWeight', 'bold');
	held.FrontWords = text(carAxes, wheelbase + 0.16, -0.5, '', 'FontSize', 12, 'FontWeight', 'bold', 'Color', c.Front);
	held.RearWords = text(carAxes, 0.16, -0.5, '', 'FontSize', 12, 'FontWeight', 'bold', 'Color', c.Rear);
	set(carAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-3.0 6.0], 'YLim', [-1.0 2.15]);
	loadAxes = fcn_INTERNAL_tile(demoAxes, [0.10 0.075 0.86 0.27]);
	places = linspace(0.9, 1.8, 2)';                                                       % m; the loads are straight lines
	lineLoads = [axleLoadsAt(places(1)); axleLoadsAt(places(2))];
	plot(loadAxes, places, lineLoads(:,1), '-', 'LineWidth', 3, 'Color', c.Front);
	plot(loadAxes, places, lineLoads(:,2), '-', 'LineWidth', 3, 'Color', c.Rear);
	set(loadAxes, 'XLim', places', 'YLim', [4000 10500]);
	plot(loadAxes, placeInFile*[1 1], [4000 10500], '-', 'LineWidth', 1.5, 'Color', c.Dark);
	plot(loadAxes, lastPlace*[1 1], [4000 10500], '-', 'LineWidth', 1.5, 'Color', c.MassBack);
	text(loadAxes, placeInFile + 0.008, 9900, 'in the file', 'FontSize', 11, 'Color', c.Dark);
	text(loadAxes, lastPlace - 0.008, 9900, sprintf('%g m farther back', placeInFile - lastPlace), 'FontSize', 11, 'Color', c.MassBack, 'HorizontalAlignment', 'right');
	text(loadAxes, 0.915, 5500, 'front axle', 'FontSize', 11, 'FontWeight', 'bold', 'Color', c.Front);
	text(loadAxes, 0.915, 7950, 'rear axle', 'FontSize', 11, 'FontWeight', 'bold', 'Color', c.Rear);
	loadAxes.YAxis.Exponent = 0;
	xlabel(loadAxes, 'Center of mass ahead of the rear axle, b [m]', 'FontWeight', 'bold');
	ylabel(loadAxes, 'Load on the axle [N]', 'FontWeight', 'bold');
	held.Dots = [plot(loadAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Front, 'MarkerEdgeColor', 'k'), ...
		plot(loadAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Rear, 'MarkerEdgeColor', 'k')];
	setappdata(demoAxes, 'demoPanels_held', held);
end
% The moving center of mass takes its own color once it has left its place
colorNow = c.Dark;
if placeNow < placeInFile
	colorNow = c.MassBack;
end
set(held.Mark, 'XData', placeNow);
set(held.Mark(1), 'MarkerEdgeColor', colorNow);
set(held.Mark(2), 'Color', colorNow);
fcn_INTERNAL_arrow([], held.WeightArrow, [placeNow, massHeight + weight/newtonsPerMeter], [placeNow, massHeight + 0.08], colorNow, 5, 0.17);
fcn_INTERNAL_arrow([], held.FrontArrow, [wheelbase, -loads(1)/newtonsPerMeter], [wheelbase 0], c.Front, 5, 0.17);
fcn_INTERNAL_arrow([], held.RearArrow, [0, -loads(2)/newtonsPerMeter], [0 0], c.Rear, 5, 0.17);
set(held.FrontWords, 'String', sprintf('front axle %.0f N (%.0f%%)', loads(1), 100*loads(1)/weight));
set(held.RearWords, 'String', sprintf('rear axle %.0f N (%.0f%%)', loads(2), 100*loads(2)/weight));
for ith_axle = 1:2
	set(held.Dots(ith_axle), 'XData', placeNow, 'YData', loads(ith_axle));
end
end % Ends fcn_INTERNAL_drawLoads

%% fcn_INTERNAL_drawTires
function stepLines = fcn_INTERNAL_drawTires(demoAxes, vehicleParameters, tireSizes, slipAngles, sideForces, axleLoads)
% Panel 4: what the size marking says, on a tire drawn to scale, and the side force
% of each axle against slip angle
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
tireAxes = fcn_INTERNAL_blankTile(demoAxes, [0.02 0.02 0.47 0.72]);
radius = tireSizes.Radius;
rimRadius = tireSizes.RimRadius;
rubber = [0.3 0.3 0.3];
besideX = 0.48;                                                                            % m, where the tire seen from the front stands
text(tireAxes, 0.17, 0.87, sprintf('%d / %d R %d', tireSizes.Numbers), 'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
rectangle(tireAxes, 'Position', [-radius 0 2*radius 2*radius], 'Curvature', [1 1], 'FaceColor', rubber, 'EdgeColor', 'k');
rectangle(tireAxes, 'Position', [-rimRadius radius-rimRadius 2*rimRadius 2*rimRadius], 'Curvature', [1 1], 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'k');
rectangle(tireAxes, 'Position', [besideX 0 tireSizes.Width 2*radius], 'Curvature', [0.4 0.15], 'FaceColor', rubber, 'EdgeColor', 'k');
plot(tireAxes, [-0.36 0.72], [0 0], '-', 'Color', 'k');
fcn_INTERNAL_dimension(tireAxes, [-rimRadius radius], [rimRadius radius], {sprintf('rim %d in', tireSizes.Numbers(3)), sprintf('= %.0f mm', 2000*rimRadius)}, [0 0.055], c.Notes, 'center', 0.015);
fcn_INTERNAL_dimension(tireAxes, [besideX 0.69], [besideX+tireSizes.Width 0.69], sprintf('width %.0f mm', 1000*tireSizes.Width), [0 0.035], c.Notes, 'center', 0.015);
plot(tireAxes, [0 0], [radius+rimRadius 2*radius], '-', 'Color', [1 0.8 0.2], 'LineWidth', 5);
text(tireAxes, 0, 2*radius + 0.065, {'sidewall', sprintf('%d%% of the width = %.0f mm', tireSizes.Numbers(2), 1000*tireSizes.Sidewall)}, 'FontSize', 11, 'Color', c.Notes, 'HorizontalAlignment', 'center');
text(tireAxes, 0.17, -0.07, sprintf('radius: %.0f + %.0f = %.0f mm', 1000*rimRadius, 1000*tireSizes.Sidewall, 1000*radius), 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
set(tireAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-0.38 0.76], 'YLim', [-0.14 0.94]);

forceAxes = fcn_INTERNAL_tile(demoAxes, [0.59 0.08 0.38 0.62]);
plot(forceAxes, slipAngles, sideForces(:,1), '-', 'LineWidth', 4, 'Color', c.Front);
plot(forceAxes, slipAngles, sideForces(:,2), '-', 'LineWidth', 4, 'Color', c.Rear);
legend(forceAxes, {sprintf('front: %g per rad x %.0f N', vehicleParameters.TireFrontCorneringCoefficient, axleLoads(1)), ...
	sprintf('rear: %g per rad x %.0f N', vehicleParameters.TireRearCorneringCoefficient, axleLoads(2))}, 'Location', 'northwest', 'FontSize', 11);
set(forceAxes, 'XLim', slipAngles([1 end])', 'YLim', [0 1.3*max(sideForces(:))]);
forceAxes.YAxis.Exponent = 0;
xlabel(forceAxes, 'Slip angle [deg]', 'FontWeight', 'bold');
ylabel(forceAxes, 'Side force of both tires of an axle [N]', 'FontWeight', 'bold');
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawTires

%% fcn_INTERNAL_drawTurns
function stepLines = fcn_INTERNAL_drawTurns(demoAxes, cars, runs, now, names)
% Panel 5, one frame: the cars and their paths so far, seen from above, and below
% them their yaw rates so far. now: which sample is shown
stepLines = {};
c = fcn_INTERNAL_colors;
runColors = [c.Car; c.MassBack; c.OtherTires];
lineWidths = [8 2.5 3];                                                                    % the first two lie on top of each other
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	mapAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.36 0.88 0.39]);
	rateAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.075 0.88 0.205]);
	for ith_run = 1:numel(runs)
		held.Paths(ith_run) = plot(mapAxes, NaN, NaN, '-', 'LineWidth', lineWidths(ith_run), 'Color', runColors(ith_run,:));
		held.Rates(ith_run) = plot(rateAxes, NaN, NaN, '-', 'LineWidth', lineWidths(ith_run), 'Color', runColors(ith_run,:));
	end
	for ith_run = 1:numel(runs)
		held.Cars(ith_run) = fcn_VD_plotVehicleStickFigure(cars{ith_run}, struct('X', 0, 'Y', 0, 'Phi', 0), ...
			PlotDetails=struct('BodyType', "doubleTrack", 'Color', runColors(ith_run,:), 'AxesHandle', mapAxes));
	end
	largestX = max(arrayfun(@(run) max(run.X), runs));
	largestY = max(arrayfun(@(run) max(run.Y), runs));
	set(mapAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-4 largestX+5], 'YLim', [-3 largestY+4]);
	xlabel(mapAxes, 'X [m]', 'FontWeight', 'bold');
	ylabel(mapAxes, 'Y [m]', 'FontWeight', 'bold');
	legend(mapAxes, held.Paths, names, 'Location', 'northwest', 'FontSize', 11, 'AutoUpdate', 'off');
	held.Words = text(mapAxes, 0.985, 0.08, '', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 13);
	set(rateAxes, 'XLim', runs(1).Times([1 end])', 'YLim', [0 1.15*max(arrayfun(@(run) max(run.YawRate), runs))]);
	xlabel(rateAxes, 'Time [s]', 'FontWeight', 'bold');
	ylabel(rateAxes, 'Yaw rate [deg/s]', 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_run = 1:numel(runs)
	run = runs(ith_run);
	set(held.Paths(ith_run), 'XData', run.X(1:now), 'YData', run.Y(1:now));
	set(held.Rates(ith_run), 'XData', run.Times(1:now), 'YData', run.YawRate(1:now));
	fcn_VD_plotVehicleStickFigure(cars{ith_run}, struct('X', run.X(now), 'Y', run.Y(now), 'Phi', run.Phi(now)), ...
		PlotDetails=struct('BodyType', "doubleTrack", 'Color', runColors(ith_run,:), 'Handles', held.Cars(ith_run)));
end
set(held.Words, 'String', sprintf('%.1f s', runs(1).Times(now)));
end % Ends fcn_INTERNAL_drawTurns

%% fcn_INTERNAL_drawWindowPanel
function stepLines = fcn_INTERNAL_drawWindowPanel(demoAxes, committedVehicleFile, demoVehicleFile, points)
% Panel 6: a stored picture of the window, the main points, and the button. Only
% what the panels before it show belongs in the points (L042)
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
windowPicture = imread(fullfile(fileparts(fileparts(committedVehicleFile)), 'Images', 'DemoExplanation_vehicleParameters_window.png'));
pictureAxes = fcn_INTERNAL_blankTile(demoAxes, [0.04 0.265 0.92 0.495]);
image(pictureAxes, windowPicture, 'Interpolation', 'bilinear');
set(pictureAxes, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1], 'XLim', [0.5 size(windowPicture,2)+0.5], 'YLim', [0.5 size(windowPicture,1)+0.5]);
wordAxes = fcn_INTERNAL_blankTile(demoAxes, [0.12 0.095 0.84 0.155]);
set(wordAxes, 'YLim', [0 numel(points)]);
for ith_point = 1:numel(points)
	text(wordAxes, 0, numel(points) + 0.5 - ith_point, sprintf('%d.  %s', ith_point, points{ith_point}), 'FontSize', 12, 'FontWeight', 'bold');
end
% The button, made once: the player keeps it until the panel changes
demoFigure = ancestor(demoAxes, 'figure');
windowButton = findobj(demoFigure, 'Tag', 'demoPanels_panelControl');
if isempty(windowButton)
	windowButton = uicontrol(demoFigure, 'Style', 'pushbutton', 'Units', 'normalized', 'String', 'Open the parameter window', 'FontSize', 13, 'FontWeight', 'bold', ...
		'ForegroundColor', 'w', 'BackgroundColor', c.Notes, 'TooltipString', 'Opens the window on a copy of the Prius file', 'Tag', 'demoPanels_panelControl', ...
		'Callback', @(pressedButton, ~) fcn_INTERNAL_buttonPressed(pressedButton, committedVehicleFile, demoVehicleFile));
end
set(windowButton, 'Position', fcn_INTERNAL_placeInFigure(demoAxes, [0.33 0.01 0.34 0.07]));
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawWindowPanel

%% fcn_INTERNAL_buttonPressed
function fcn_INTERNAL_buttonPressed(windowButton, committedVehicleFile, demoVehicleFile)
% A press of the button: gives the keyboard back to the figure, then opens the window.
% A button that was clicked keeps the keyboard, so the space bar would press it again
% instead of playing or pausing; switched off for a moment, it lets go
demoFigure = ancestor(windowButton, 'figure');
set(windowButton, 'Enable', 'off');
drawnow;
if ~ishghandle(demoFigure)
	return % closed meanwhile
end
if ishghandle(windowButton)
	set(windowButton, 'Enable', 'on');
end
fcn_INTERNAL_openWindow(demoFigure, committedVehicleFile, demoVehicleFile);
end % Ends fcn_INTERNAL_buttonPressed

%% fcn_INTERNAL_openWindow
function fcn_INTERNAL_openWindow(demoFigure, committedVehicleFile, demoVehicleFile)
% Opens the parameter window on this demo's copy of the vehicle file, without waiting
% for it (Wait=false), so the player goes on
if ~ishghandle(demoFigure)
	return
end
% A hidden run opens nothing: this kind of window would show even with matlab -batch
if batchStartupOptionUsed || strcmp(demoFigure.Visible, 'off')
	return
end
% A press while a step is being drawn: try again just after
state = getappdata(demoFigure, 'demoPanelsState');
if state.IsRendering
	retryTimer = timer('StartDelay', 0.2, 'TimerFcn', @(~, ~) fcn_INTERNAL_openWindow(demoFigure, committedVehicleFile, demoVehicleFile), ...
		'StopFcn', @(thisTimer, ~) delete(thisTimer));
	start(retryTimer);
	return
end
% Already open: bring it to the front. (The figure may be left from an earlier start
% of the demo, whose window has another copy: that one is left alone)
opened = getappdata(demoFigure, 'vehicleParametersDemoWindow');
if ~isempty(opened) && strcmp(opened.File, demoVehicleFile) && isvalid(opened.Window)
	figure(opened.Window);
	return
end
if ~isfile(demoVehicleFile)
	copyfile(committedVehicleFile, demoVehicleFile, 'f');
	fileattrib(demoVehicleFile, '+w');
end
[~, parameterWindow] = fcn_VD_vehicleParameterWindow(demoVehicleFile, Wait=false);
if ishghandle(demoFigure)
	setappdata(demoFigure, 'vehicleParametersDemoWindow', struct('File', demoVehicleFile, 'Window', parameterWindow));
end
end % Ends fcn_INTERNAL_openWindow

%% fcn_INTERNAL_drawSideView
function fcn_INTERNAL_drawSideView(carAxes, vehicleParameters, tireSizes)
% The car from its right side, to scale, front to the right, the rear axle at x = 0
% and the road at 0. (fcn_VD_plotVehicleStickFigureSide lifts the body to show the
% springs, so its heights are not to scale.) The outline's corners between the
% measured lengths are drawing choices
c = fcn_INTERNAL_colors;
wheelbase = vehicleParameters.DistancesWheelbase;
rearEnd = -vehicleParameters.DistancesRearOverhang;
frontEnd = wheelbase + vehicleParameters.DistancesFrontOverhang;
bodyLength = frontEnd - rearEnd;
bottom = vehicleParameters.DistancesGroundClearance;
roof = vehicleParameters.DistancesHeight;
hood = 0.60*roof;
outline = [rearEnd bottom; rearEnd hood+0.1; rearEnd+0.17*bodyLength roof-0.04; rearEnd+0.35*bodyLength roof; ...
	frontEnd-0.45*bodyLength roof-0.03; frontEnd-0.22*bodyLength hood; frontEnd hood-0.22; frontEnd bottom];
plot(carAxes, [rearEnd-0.4 frontEnd+0.4], [0 0], '-', 'Color', c.Dark);
patch(carAxes, outline(:,1), outline(:,2), c.Car, 'FaceAlpha', 0.18, 'EdgeColor', c.Car, 'LineWidth', 1.5);
wheels = {0, c.Rear; wheelbase, c.Front};
for ith_wheel = 1:2
	rectangle(carAxes, 'Position', [wheels{ith_wheel,1}-tireSizes.Radius 0 2*tireSizes.Radius*[1 1]], 'Curvature', [1 1], 'FaceColor', wheels{ith_wheel,2}, 'EdgeColor', 'k');
end
end % Ends fcn_INTERNAL_drawSideView

%% fcn_INTERNAL_massMark
function markHandles = fcn_INTERNAL_massMark(carAxes, x, y, color)
% The mark of the center of mass: a ring and a dot
markHandles = [plot(carAxes, x, y, 'o', 'MarkerSize', 12, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', color, 'LineWidth', 2.5), ...
	plot(carAxes, x, y, '.', 'MarkerSize', 13, 'Color', color)];
end % Ends fcn_INTERNAL_massMark

%% fcn_INTERNAL_arrow
function arrowHandles = fcn_INTERNAL_arrow(plotAxes, arrowHandles, tail, tip, color, lineWidth, headLength)
% A new arrow from tail to tip (arrowHandles is []), or the given one moved there
direction = (tip - tail)/norm(tip - tail);
across = 0.5*headLength*[-direction(2) direction(1)];
neck = tip - headLength*direction;
head = [tip; neck + across; neck - across];
if isempty(arrowHandles)
	arrowHandles = struct('Line', plot(plotAxes, NaN, NaN, '-', 'LineWidth', lineWidth), 'Head', patch(plotAxes, NaN, NaN, color, 'EdgeColor', 'none'));
end
set(arrowHandles.Line, 'XData', [tail(1) neck(1)], 'YData', [tail(2) neck(2)], 'Color', color);
set(arrowHandles.Head, 'XData', head(:,1), 'YData', head(:,2), 'FaceColor', color);
end % Ends fcn_INTERNAL_arrow

%% fcn_INTERNAL_dimension
function fcn_INTERNAL_dimension(plotAxes, from, to, words, wordsAt, color, alignment, barHalfLength)
% A line from one point to another with a small bar at each end, and words beside its
% middle (wordsAt: how far from it)
if nargin < 8
	barHalfLength = 0.06;                                                                  % m, for the car; a tire needs less
end
direction = (to - from)/norm(to - from);
bar = barHalfLength*[-direction(2) direction(1)];
points = [from-bar; from+bar; from; to; to-bar; to+bar];
plot(plotAxes, points(:,1), points(:,2), '-', 'Color', color, 'LineWidth', 1.8);
middle = (from + to)/2 + wordsAt;
text(plotAxes, middle(1), middle(2), words, 'Color', color, 'FontSize', 11, 'HorizontalAlignment', alignment);
end % Ends fcn_INTERNAL_dimension

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels
c = struct('Front', [0 0.35 0.75], 'Rear', [0.85 0.40 0], ...                               % the front and the rear axle
	'Car', [0.45 0.45 0.45], 'MassBack', [0 0.55 0.25], 'OtherTires', [0.55 0 0.55], ...    % the car as in the file; center of mass farther back; other rear tires
	'Dark', [0.15 0.15 0.15], 'Notes', [0.05 0.27 0.49]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_blankTile
function thisAxes = fcn_INTERNAL_blankTile(demoAxes, place)
% Axes that only hold words or a drawing
thisAxes = fcn_INTERNAL_tile(demoAxes, place);
set(thisAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
end % Ends fcn_INTERNAL_blankTile

%% fcn_INTERNAL_tile
function thisAxes = fcn_INTERNAL_tile(demoAxes, place)
% New axes between the narration and the control strip (place: as in
% fcn_INTERNAL_placeInFigure). The navigator deletes every axes tagged
% 'demoPanels_tile' before the next panel (fcn_VD_demoPanels)
position = fcn_INTERNAL_placeInFigure(demoAxes, place);
set(demoAxes, 'Visible', 'off');
thisAxes = axes(ancestor(demoAxes, 'figure'), 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', position);
hold(thisAxes, 'on');
grid(thisAxes, 'on');
box(thisAxes, 'on');
end % Ends fcn_INTERNAL_tile

%% fcn_INTERNAL_placeInFigure
function position = fcn_INTERNAL_placeInFigure(demoAxes, place)
% A place between the narration and the control strip, as a position in the figure.
% place: [left bottom width height]; left and width are fractions of the figure,
% bottom and height go from 0, just above the strip, to 0.77, just below the
% narration
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
figurePixels = getpixelposition(ancestor(demoAxes, 'figure'));
lowest = 180/figurePixels(4);                               % the strip is 172 pixels tall
scaleUp = (plotBox(2) + plotBox(4) - lowest)/0.77;
position = [place(1), lowest + scaleUp*place(2), place(3), scaleUp*place(4)];
end % Ends fcn_INTERNAL_placeInFigure
