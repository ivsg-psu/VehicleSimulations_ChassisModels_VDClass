function [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(vehicleDescriptor, vehicleStates, options)
%% fcn_VD_plotVehicleStickFigureSide
% Draws a vehicle, seen from its right side, as a simple "stick figure" at
% one moment in time, with a spring and a damper between each wheel and the
% body. The front of the vehicle is to the right:
%
%              _________
%            /          \
%     ______/            \_______
%    |___________________________|     the body: moves up and down, pitches
%        \  /              \  /
%        /  \              /  \        spring and damper at each wheel
%       ( o  )            ( o  )       the wheels: each has its own height
%
%   singleTrack : one rear and one front wheel (a "bicycle")
%   doubleTrack : four wheels; the left ones are behind the right ones, in
%                 lighter colors, and show where their heights differ
%
% It is the side view that goes with fcn_VD_plotVehicleStickFigure (the
% view from above), and it is called the same way. The springs come from
% fcn_VD_plotSpringPoints, the dampers from fcn_VD_plotDamperPoints. The road
% is not drawn: the caller knows it.
%
% The body is drawn higher above the wheels than a real one sits, so the
% springs can be seen.
%
% To animate, call it once to draw, keep plotHandles, and pass them back
% in PlotDetails.Handles on every later call: the same graphics objects
% are moved, nothing new is drawn.
%
% FORMAT:
%
%      [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(vehicleDescriptor, vehicleStates, ...
%          (PlotDetails=plotDetails), (FigNum=figNum))
%
% INPUTS:
%
%      vehicleDescriptor: a structure of the vehicle's constants. VDClass's
%      standard vehicle parameter structure works as it is. Fields used, all
%      in meters:
%          DistancesWheelbase      : front axle to rear axle
%          DistancesCGFromRearAxle : rear axle to the center of gravity (CG)
%          DistancesFrontOverhang  : front axle to the front bumper
%          DistancesRearOverhang   : rear axle to the rear bumper
%          DistancesCGAboveGround  : height of the CG; the body pitches
%                                    about it
%          DistancesHeight         : height of the roof
%          DistancesFrontTrack     : between the front wheel centers
%                                    (doubleTrack only)
%          DistancesRearTrack      : between the rear wheel centers
%                                    (doubleTrack only)
%          TireRadius              : optional; if left out, 0.3 m is drawn
%      Other fields are allowed and ignored.
%
%      vehicleStates: a structure of the states at ONE moment. Every field
%      is optional and 0 if left out; all heights are measured from where
%      the vehicle is at rest on a flat road.
%          X           : position of the CG along the view, m
%          BodyHeight  : how much higher the CG is than at rest, m
%          BodyPitch   : rad, positive nose down (README C1, C2)
%          BodyRoll    : rad, positive right side down; doubleTrack only.
%                        The body is drawn where its right side is, so the
%                        tops of longer left springs hide behind it
%          TireHeights : how much higher each tire is than at rest, m: the
%                        road's height under it, or more while it is in the
%                        air. In the order of README guideline C5:
%                        [front rear], or for doubleTrack also
%                        [FL RL RR FR] (front left, rear left, rear right,
%                        front right)
%      Other fields are allowed and ignored.
%
%      (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      PlotDetails: a structure of drawing choices. Every field is
%      optional; a field left out takes its default. A misspelled field
%      name is an error.
%          BodyType           : "singleTrack" (default) or "doubleTrack"
%          MotionDrawGain     : heights and angles are drawn this many times
%                               larger than they are. Default 1. Draw the
%                               road with the same factor
%          SpringHeightAtRest : from the wheel's center to the body, m.
%                               Default 0.45 (a drawing choice)
%          DamperStyle        : "patch" (default) or "line"
%          DamperPosition     : "inside" (default), "right" or "split"
%          Color              : [R G B] of the body. Default orange
%          AxesHandle         : the axes to draw in. Default: see FigNum
%          Handles            : plotHandles from an earlier call. If given,
%                               those objects are moved instead of drawing
%                               new ones
%
%      FigNum: where to draw. [] (default): a new figure, unless
%      PlotDetails gives AxesHandle or Handles. A number: that figure's
%      current axes (made if there are none; the figure is NOT cleared).
%      -1: fast mode, nothing is drawn and inputs are not checked; only
%      drawnPoints is computed.
%
% OUTPUTS:
%
%      plotHandles: a structure of the graphics objects, to pass back in
%      PlotDetails.Handles. Fields: Axes, Body, and with one object per
%      wheel Tires, Hubs, Mounts, Springs, DamperRods, DamperTubes. Empty
%      in fast mode.
%
%      drawnPoints: the same drawing as numbers, [across up] in m:
%          Body             : N x 2, the outline
%          WheelCenters     : one row per wheel
%          SpringTops       : one row per wheel, where each spring meets
%                             the body
%          SpringElongations: one per wheel, m: positive is longer than at
%                             rest (drawn sizes: MotionDrawGain included)
%          Tire             : a circle, to put around each wheel's center
%          Springs, DamperRods, DamperTubes, Mounts : one cell of points
%                             per wheel. A mount joins the feet of spring
%                             and damper when they stand side by side
%          WheelOrder       : the wheels' names, in order
%
% DEPENDENCIES:
%
%      fcn_VD_plotSpringPoints
%      fcn_VD_plotDamperPoints
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
%      % Braking: the nose is 2 degrees down
%      vehicleStates = struct('BodyPitch', 2*pi/180);
%      fcn_VD_plotVehicleStickFigureSide(vehicleParameters, vehicleStates, FigNum=1);
%
%      See the script: script_test_fcn_VD_plotVehicleStickFigureSide
%      for a full test suite.
%
% This function was written on 2026_12_28 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotVehicleStickFigureSide
%   % * First write (W184, D318)

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
% - The same from the front and from the rear (D318)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	vehicleDescriptor
	vehicleStates
	options.PlotDetails = []
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
details = fcn_INTERNAL_fillPlotDetails(options.PlotDetails, flag_check_inputs);
if flag_check_inputs
	fcn_INTERNAL_checkInputs(vehicleDescriptor, vehicleStates, details, figNum);
end

% Everything but fast mode draws
flag_do_plots = ~flag_max_speed;

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
drawnPoints = fcn_INTERNAL_computePoints(vehicleDescriptor, vehicleStates, details);

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
emptyHandle = gobjects(0);
plotHandles = struct('Axes', emptyHandle, 'Body', emptyHandle, 'Tires', emptyHandle, 'Hubs', emptyHandle, ...
	'Mounts', emptyHandle, 'Springs', emptyHandle, 'DamperRods', emptyHandle, 'DamperTubes', emptyHandle);
if flag_do_plots
	if ~isempty(details.Handles)
		plotHandles = details.Handles;
		fcn_INTERNAL_move(plotHandles, drawnPoints);
	else
		if ~isempty(details.AxesHandle)
			axesHandle = details.AxesHandle;
		else
			if isempty(figNum)
				figHandle = figure;
			else
				figHandle = figure(figNum);
			end
			axesHandle = get(figHandle, 'CurrentAxes');
			if isempty(axesHandle)
				axesHandle = axes(figHandle);
				set(axesHandle, 'DataAspectRatio', [1 1 1]);   % equal scale, so the vehicle keeps its shape
				grid(axesHandle, 'on'); box(axesHandle, 'on');
				xlabel(axesHandle, 'X [m]'); ylabel(axesHandle, 'Height [m]');
			end
		end
		plotHandles = fcn_INTERNAL_draw(axesHandle, plotHandles, drawnPoints, details);
	end
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_fillPlotDetails
function details = fcn_INTERNAL_fillPlotDetails(plotDetails, flagCheck)
% The plot details with defaults for every field not given. One list of
% fields and defaults, here.
details = struct( ...
	'BodyType', "singleTrack", ...
	'MotionDrawGain', 1, ...
	'SpringHeightAtRest', 0.45, ...
	'DamperStyle', "patch", ...
	'DamperPosition', "inside", ...
	'Color', [0.85 0.33 0.10], ...
	'AxesHandle', [], ...
	'Handles', []);
if isempty(plotDetails)
	return
end
if flagCheck && ~(isstruct(plotDetails) && isscalar(plotDetails))
	error('fcn_VD_plotVehicleStickFigureSide:plotDetails', 'PlotDetails must be a structure (or empty).');
end
givenNames = fieldnames(plotDetails);
knownNames = fieldnames(details);
unknownNames = setdiff(givenNames, knownNames);
if flagCheck && ~isempty(unknownNames)
	error('fcn_VD_plotVehicleStickFigureSide:plotDetailsField', 'PlotDetails has a field this function does not know: %s. Known fields: %s.', ...
		strjoin(unknownNames, ', '), strjoin(knownNames, ', '));
end
for ith_name = 1:numel(givenNames)
	if ismember(givenNames{ith_name}, knownNames)
		details.(givenNames{ith_name}) = plotDetails.(givenNames{ith_name});
	end
end
end % Ends fcn_INTERNAL_fillPlotDetails

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(vehicleDescriptor, vehicleStates, details, figNum)
% Every check, with a message that says what is wrong and what is expected
isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
isPositive = @(value) isFiniteScalar(value) && value > 0;
if ~any(strcmp(details.BodyType, ["singleTrack" "doubleTrack"]))
	error('fcn_VD_plotVehicleStickFigureSide:bodyType', 'PlotDetails.BodyType must be "singleTrack" or "doubleTrack" (a point mass has no wheels).');
end
if ~isPositive(details.MotionDrawGain)
	error('fcn_VD_plotVehicleStickFigureSide:motionDrawGain', 'PlotDetails.MotionDrawGain must be one number, more than 0.');
end
if ~isPositive(details.SpringHeightAtRest)
	error('fcn_VD_plotVehicleStickFigureSide:springHeightAtRest', 'PlotDetails.SpringHeightAtRest must be one number of meters, more than 0.');
end

if ~(isstruct(vehicleDescriptor) && isscalar(vehicleDescriptor))
	error('fcn_VD_plotVehicleStickFigureSide:vehicleDescriptor', 'vehicleDescriptor must be a structure (for example the standard vehicle parameters).');
end
neededFields = ["DistancesWheelbase" "DistancesCGFromRearAxle" "DistancesFrontOverhang" "DistancesRearOverhang" "DistancesCGAboveGround" "DistancesHeight"];
if strcmp(details.BodyType, "doubleTrack")
	neededFields = [neededFields "DistancesFrontTrack" "DistancesRearTrack"];
end
if isfield(vehicleDescriptor, 'TireRadius')
	neededFields = [neededFields "TireRadius"];
end
for neededField = neededFields
	if ~isfield(vehicleDescriptor, neededField) || ~isPositive(vehicleDescriptor.(neededField))
		error('fcn_VD_plotVehicleStickFigureSide:vehicleDescriptorField', 'vehicleDescriptor.%s must be a positive number, in m.', neededField);
	end
end

if ~(isstruct(vehicleStates) && isscalar(vehicleStates))
	error('fcn_VD_plotVehicleStickFigureSide:vehicleStates', 'vehicleStates must be one structure (the states at ONE moment).');
end
for scalarField = ["X" "BodyHeight" "BodyPitch" "BodyRoll"]
	if isfield(vehicleStates, scalarField) && ~isFiniteScalar(vehicleStates.(scalarField))
		error('fcn_VD_plotVehicleStickFigureSide:bodyStates', 'vehicleStates.%s must be one finite number (the states at ONE moment).', scalarField);
	end
end
if isfield(vehicleStates, 'TireHeights')
	tireHeights = vehicleStates.TireHeights;
	isRightSize = numel(tireHeights) == 2 || (numel(tireHeights) == 4 && strcmp(details.BodyType, "doubleTrack"));
	if ~isnumeric(tireHeights) || ~all(isfinite(tireHeights(:))) || ~isRightSize
		error('fcn_VD_plotVehicleStickFigureSide:tireHeights', ...
			'vehicleStates.TireHeights must be [front rear], or for doubleTrack also [FL RL RR FR], in m.');
	end
end
if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
	error('fcn_VD_plotVehicleStickFigureSide:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_computePoints
function drawnPoints = fcn_INTERNAL_computePoints(vehicleDescriptor, vehicleStates, details)
% The whole drawing as numbers
gain = details.MotionDrawGain;
stateX = fcn_INTERNAL_fieldOrZero(vehicleStates, 'X', 0);
bodyHeight = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'BodyHeight', 0);
bodyPitch = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'BodyPitch', 0);
bodyRoll = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'BodyRoll', 0);
tireHeights = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'TireHeights', [0 0]);
tireRadius = 0.3;
if isfield(vehicleDescriptor, 'TireRadius')
	tireRadius = vehicleDescriptor.TireRadius;
end

% The wheels: where each is along the vehicle, forward of the CG, and to its left
rearAxle = -vehicleDescriptor.DistancesCGFromRearAxle;
frontAxle = rearAxle + vehicleDescriptor.DistancesWheelbase;
if strcmp(details.BodyType, "doubleTrack")
	wheelOrder = ["FL" "RL" "RR" "FR"];
	wheelsForward = [frontAxle rearAxle rearAxle frontAxle];
	halfTracks = [vehicleDescriptor.DistancesFrontTrack vehicleDescriptor.DistancesRearTrack]/2;
	wheelsLeft = [halfTracks(1) halfTracks(2) -halfTracks(2) -halfTracks(1)];
	if numel(tireHeights) == 2
		tireHeights = tireHeights([1 2 2 1]);
	end
else
	wheelOrder = ["front" "rear"];
	wheelsForward = [frontAxle rearAxle];
	wheelsLeft = [0 0];
	bodyRoll = 0;
end

% Body points: turned about the CG by the pitch (positive is nose down),
% then moved to where the CG is
restHeight = details.SpringHeightAtRest;
centerHeight = vehicleDescriptor.DistancesCGAboveGround;
placeOnBody = @(forward, up) [ ...
	stateX + forward*cos(bodyPitch) + (up - centerHeight)*sin(bodyPitch), ...
	centerHeight + bodyHeight - forward*sin(bodyPitch) + (up - centerHeight)*cos(bodyPitch)];

% The outline: a slab above the wheels, and a cabin up to the roof
rearEnd = rearAxle - vehicleDescriptor.DistancesRearOverhang;
frontEnd = frontAxle + vehicleDescriptor.DistancesFrontOverhang;
bodyLength = frontEnd - rearEnd;
slabBottom = tireRadius + restHeight;
slabTop = slabBottom + 0.25;                                        % m
roofHeight = max(vehicleDescriptor.DistancesHeight, slabTop + 0.3);
outline = [ ...
	rearEnd slabBottom; ...
	rearEnd slabTop; ...
	rearEnd + 0.15*bodyLength roofHeight; ...                       % rear window
	frontEnd - 0.42*bodyLength roofHeight; ...                      % roof
	frontEnd - 0.24*bodyLength slabTop; ...                         % windshield
	frontEnd slabTop - 0.05; ...                                    % hood
	frontEnd slabBottom];
% A leaning body is drawn where its right side is, the side that is seen
drawnPoints.Body = placeOnBody(outline(:,1), outline(:,2)) + [0, bodyRoll*min(0, mean(wheelsLeft(ceil(end/2)+1:end)))];

% At each wheel: the spring and the damper, from the wheel's center to the
% body right above it
numWheels = numel(wheelsForward);
drawnPoints.WheelCenters = [stateX + wheelsForward(:), tireRadius + tireHeights(:)];
drawnPoints.SpringTops = placeOnBody(wheelsForward(:), slabBottom*ones(numWheels,1)) + [zeros(numWheels,1), bodyRoll*wheelsLeft(:)];
drawnPoints.SpringElongations = zeros(numWheels,1);
[drawnPoints.Springs, drawnPoints.DamperRods, drawnPoints.DamperTubes, drawnPoints.Mounts] = deal(cell(numWheels,1));
for ith_wheel = 1:numWheels
	alongSpring = drawnPoints.SpringTops(ith_wheel,:) - drawnPoints.WheelCenters(ith_wheel,:);
	springLength = norm(alongSpring);
	elongation = springLength - restHeight;
	springPoints = fcn_VD_plotSpringPoints(elongation, NominalHeight=restHeight, FigNum=-1);
	damperShapes = fcn_VD_plotDamperPoints(elongation, NominalHeight=restHeight, ...
		DrawStyle=details.DamperStyle, Position=details.DamperPosition, FigNum=-1);
	% Those points stand upright; lean them along the line to the body
	upward = alongSpring/springLength;
	leanAndPlace = @(points) points*[upward(2) -upward(1); upward(1) upward(2)] + drawnPoints.WheelCenters(ith_wheel,:);
	drawnPoints.Springs{ith_wheel} = leanAndPlace(springPoints + [damperShapes.SpringOffset 0]);
	drawnPoints.DamperRods{ith_wheel} = leanAndPlace(damperShapes.LowerPoints);
	drawnPoints.DamperTubes{ith_wheel} = leanAndPlace(damperShapes.UpperPoints);
	drawnPoints.Mounts{ith_wheel} = leanAndPlace([damperShapes.SpringOffset 0; damperShapes.DamperOffset 0]);
	drawnPoints.SpringElongations(ith_wheel) = elongation;
end
circleAngles = linspace(0, 2*pi, 49)';
drawnPoints.Tire = tireRadius*[cos(circleAngles) sin(circleAngles)];   % around each wheel's center
drawnPoints.WheelOrder = wheelOrder;
end % Ends fcn_INTERNAL_computePoints

%% fcn_INTERNAL_fieldOrZero
function value = fcn_INTERNAL_fieldOrZero(states, fieldName, valueIfMissing)
% A state, or its value at rest if it was not given
if isfield(states, fieldName)
	value = states.(fieldName);
else
	value = valueIfMissing;
end
end % Ends fcn_INTERNAL_fieldOrZero

%% fcn_INTERNAL_draw
function plotHandles = fcn_INTERNAL_draw(axesHandle, plotHandles, drawnPoints, details)
% Makes every graphics object, the far ones first
holdWasOn = ishold(axesHandle);
hold(axesHandle, 'on');
numWheels = numel(drawnPoints.WheelOrder);
tireColor = [0.2 0.2 0.2];
springColor = [0 0.4470 0.7410];
rodColor = [0.27 0.42 0.08];
tubeColor = [0.47 0.67 0.19];
[plotHandles.Tires, plotHandles.Hubs, plotHandles.Mounts, plotHandles.Springs, plotHandles.DamperRods, plotHandles.DamperTubes] = deal(gobjects(numWheels,1));
isPatch = strcmp(details.DamperStyle, "patch");
plotHandles.Axes = axesHandle;
for ith_wheel = 1:numWheels
	% The left wheels (the first two of four) are on the far side: lighter
	isFar = numWheels == 4 && ith_wheel <= 2;
	shade = @(color) color + 0.55*isFar*(1 - color);
	plotHandles.Mounts(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 3.5, 'Color', shade(tireColor));
	if isPatch
		plotHandles.DamperRods(ith_wheel) = patch(axesHandle, 0, 0, shade(rodColor), 'EdgeColor', shade([0 0 0]));
		plotHandles.DamperTubes(ith_wheel) = patch(axesHandle, 0, 0, shade(tubeColor), 'EdgeColor', shade([0 0 0]));
	else
		plotHandles.DamperRods(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 2, 'Color', shade(rodColor));
		plotHandles.DamperTubes(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 2, 'Color', shade(tubeColor));
	end
	plotHandles.Springs(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 2.5, 'Color', shade(springColor));
	plotHandles.Tires(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 3.5, 'Color', shade(tireColor));
	plotHandles.Hubs(ith_wheel) = plot(axesHandle, 0, 0, 'o', 'MarkerSize', 6, 'MarkerFaceColor', shade(tireColor), 'MarkerEdgeColor', shade([0 0 0]));
end
plotHandles.Body = patch(axesHandle, 0, 0, details.Color, 'EdgeColor', 'k', 'LineWidth', 1);
if details.MotionDrawGain ~= 1
	set(plotHandles.Body, 'DisplayName', sprintf('body (motion drawn %g times larger)', details.MotionDrawGain));
end
fcn_INTERNAL_move(plotHandles, drawnPoints);
if ~holdWasOn
	hold(axesHandle, 'off');
end
end % Ends fcn_INTERNAL_draw

%% fcn_INTERNAL_move
function fcn_INTERNAL_move(plotHandles, drawnPoints)
% Puts every graphics object where drawnPoints says
place = @(handle, points) set(handle, 'XData', points(:,1), 'YData', points(:,2));
place(plotHandles.Body, drawnPoints.Body);
for ith_wheel = 1:numel(plotHandles.Tires)
	wheelCenter = drawnPoints.WheelCenters(ith_wheel,:);
	place(plotHandles.Tires(ith_wheel), drawnPoints.Tire + wheelCenter);
	place(plotHandles.Hubs(ith_wheel), wheelCenter);
	place(plotHandles.Mounts(ith_wheel), drawnPoints.Mounts{ith_wheel});
	place(plotHandles.Springs(ith_wheel), drawnPoints.Springs{ith_wheel});
	place(plotHandles.DamperRods(ith_wheel), drawnPoints.DamperRods{ith_wheel});
	place(plotHandles.DamperTubes(ith_wheel), drawnPoints.DamperTubes{ith_wheel});
end
end % Ends fcn_INTERNAL_move
