function [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureRear(vehicleDescriptor, vehicleStates, options)
%% fcn_VD_plotVehicleStickFigureRear
% Draws a vehicle, seen from its rear, as a simple "stick figure" at one moment
% in time, with a spring and a damper between each wheel and the body. The left
% of the vehicle is at the left:
%
%               ___________
%              /           \
%         ____/_____________\____
%        |_______________________|     the body: moves up and down, leans
%           _  \  /     \  /  _
%          | |-/  \-   -/  \-| |       spring and damper at each wheel
%          |_|               |_|       the wheels: each has its own height
%
% With PlotDetails.ViewFrom "front" it is seen from the front: the left of the
% vehicle is then at the right, and the lights are white instead of red.
%
% It goes with fcn_VD_plotVehicleStickFigureSide (the side view) and is called
% the same way. The springs come from fcn_VD_plotSpringPoints, the dampers from
% fcn_VD_plotDamperPoints. The road is not drawn: the caller knows it.
%
% The body is drawn higher above the wheels than a real one sits, so the
% springs can be seen. They stand a little inside of the wheels, on a stub axle.
%
% To animate, call it once to draw, keep plotHandles, and pass them back
% in PlotDetails.Handles on every later call: the same graphics objects
% are moved, nothing new is drawn.
%
% FORMAT:
%
%      [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigureRear(vehicleDescriptor, vehicleStates, ...
%          (PlotDetails=plotDetails), (FigNum=figNum))
%
% INPUTS:
%
%      vehicleDescriptor: a structure of the vehicle's constants. VDClass's
%      standard vehicle parameter structure works as it is. Fields used, all
%      in meters:
%          DistancesRearTrack      : between the rear wheel centers (from the
%                                    front: DistancesFrontTrack)
%          DistancesCGAboveGround  : height of the center of gravity (CG); the
%                                    body rolls about it
%          DistancesHeight         : height of the roof
%          TireRadius              : optional; if left out, 0.3 m is drawn
%      Other fields are allowed and ignored.
%
%      vehicleStates: a structure of the states at ONE moment. Every field
%      is optional and 0 if left out; all heights are measured from where
%      the vehicle is at rest on a flat road.
%          Y           : position of the CG across the view, m, positive to the
%                        right of the picture
%          BodyHeight  : how much higher the CG is than at rest, m
%          BodyRoll    : rad, positive right side down (README C1, C2)
%          TireHeights : how much higher each tire is than at rest, m:
%                        [left right]
%      Other fields are allowed and ignored.
%
%      (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      PlotDetails: a structure of drawing choices. Every field is
%      optional; a field left out takes its default. A misspelled field
%      name is an error.
%          ViewFrom           : "rear" (default) or "front"
%          MotionDrawGain     : heights and angles are drawn this many times
%                               larger than they are. Default 1. Draw the
%                               road with the same factor
%          SpringHeightAtRest : from the wheel's center to the body, m.
%                               Default 0.45 (a drawing choice)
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
%      PlotDetails.Handles. Fields: Axes, Body, Window, Lights (2), and with one
%      object per wheel, left then right, Tires, Axles, Springs, DamperRods,
%      DamperTubes. Empty in fast mode.
%
%      drawnPoints: the same drawing as numbers, [across up] in m:
%          Body, Window     : N x 2, the outlines
%          Lights           : one cell per light
%          WheelCenters     : 2 x 2, left then right
%          SpringTops       : 2 x 2, where each spring meets the body
%          SpringElongations: 2 x 1, m: positive is longer than at rest (drawn
%                             sizes: MotionDrawGain included, and where the
%                             drawn springs stand)
%          Tire             : the outline of a tire, to put around each center
%          Axles, Springs, DamperRods, DamperTubes : one cell per wheel
%
% DEPENDENCIES:
%
%      fcn_VD_plotSpringPoints
%      fcn_VD_plotDamperPoints
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
%      % Leaning 3 degrees to its right
%      vehicleStates = struct('BodyRoll', 3*pi/180);
%      fcn_VD_plotVehicleStickFigureRear(vehicleParameters, vehicleStates, FigNum=1);
%
%      See the script: script_test_fcn_VD_plotVehicleStickFigureRear
%      for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotVehicleStickFigureRear
%   % * First write (W191, D318), after fcn_VD_plotVehicleStickFigureSide

% TO-DO:
%
% (none)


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
plotHandles = struct('Axes', emptyHandle, 'Body', emptyHandle, 'Window', emptyHandle, 'Lights', emptyHandle, 'Tires', emptyHandle, ...
	'Axles', emptyHandle, 'Springs', emptyHandle, 'DamperRods', emptyHandle, 'DamperTubes', emptyHandle);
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
				xlabel(axesHandle, 'Across [m]'); ylabel(axesHandle, 'Height [m]');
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
	'ViewFrom', "rear", ...
	'MotionDrawGain', 1, ...
	'SpringHeightAtRest', 0.45, ...
	'Color', [0.85 0.33 0.10], ...
	'AxesHandle', [], ...
	'Handles', []);
if isempty(plotDetails)
	return
end
if flagCheck && ~(isstruct(plotDetails) && isscalar(plotDetails))
	error('fcn_VD_plotVehicleStickFigureRear:plotDetails', 'PlotDetails must be a structure (or empty).');
end
givenNames = fieldnames(plotDetails);
knownNames = fieldnames(details);
unknownNames = setdiff(givenNames, knownNames);
if flagCheck && ~isempty(unknownNames)
	error('fcn_VD_plotVehicleStickFigureRear:plotDetailsField', 'PlotDetails has a field this function does not know: %s. Known fields: %s.', ...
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
if ~any(strcmp(details.ViewFrom, ["rear" "front"]))
	error('fcn_VD_plotVehicleStickFigureRear:viewFrom', 'PlotDetails.ViewFrom must be "rear" or "front".');
end
if ~isPositive(details.MotionDrawGain)
	error('fcn_VD_plotVehicleStickFigureRear:motionDrawGain', 'PlotDetails.MotionDrawGain must be one number, more than 0.');
end
if ~isPositive(details.SpringHeightAtRest)
	error('fcn_VD_plotVehicleStickFigureRear:springHeightAtRest', 'PlotDetails.SpringHeightAtRest must be one number of meters, more than 0.');
end
if ~(isstruct(vehicleDescriptor) && isscalar(vehicleDescriptor))
	error('fcn_VD_plotVehicleStickFigureRear:vehicleDescriptor', 'vehicleDescriptor must be a structure (for example the standard vehicle parameters).');
end
neededFields = ["DistancesRearTrack" "DistancesCGAboveGround" "DistancesHeight"];
if strcmp(details.ViewFrom, "front")
	neededFields(1) = "DistancesFrontTrack";
end
if isfield(vehicleDescriptor, 'TireRadius')
	neededFields = [neededFields "TireRadius"];
end
for neededField = neededFields
	if ~isfield(vehicleDescriptor, neededField) || ~isPositive(vehicleDescriptor.(neededField))
		error('fcn_VD_plotVehicleStickFigureRear:vehicleDescriptorField', 'vehicleDescriptor.%s must be a positive number, in m.', neededField);
	end
end
if ~(isstruct(vehicleStates) && isscalar(vehicleStates))
	error('fcn_VD_plotVehicleStickFigureRear:vehicleStates', 'vehicleStates must be one structure (the states at ONE moment).');
end
for scalarField = ["Y" "BodyHeight" "BodyRoll"]
	if isfield(vehicleStates, scalarField) && ~isFiniteScalar(vehicleStates.(scalarField))
		error('fcn_VD_plotVehicleStickFigureRear:bodyStates', 'vehicleStates.%s must be one finite number (the states at ONE moment).', scalarField);
	end
end
if isfield(vehicleStates, 'TireHeights')
	tireHeights = vehicleStates.TireHeights;
	if ~isnumeric(tireHeights) || numel(tireHeights) ~= 2 || ~all(isfinite(tireHeights(:)))
		error('fcn_VD_plotVehicleStickFigureRear:tireHeights', 'vehicleStates.TireHeights must be [left right], in m.');
	end
end
if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
	error('fcn_VD_plotVehicleStickFigureRear:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_computePoints
function drawnPoints = fcn_INTERNAL_computePoints(vehicleDescriptor, vehicleStates, details)
% The whole drawing as numbers
gain = details.MotionDrawGain;
stateY = fcn_INTERNAL_fieldOrZero(vehicleStates, 'Y', 0);
bodyHeight = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'BodyHeight', 0);
bodyRoll = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'BodyRoll', 0);
tireHeights = gain*fcn_INTERNAL_fieldOrZero(vehicleStates, 'TireHeights', [0 0]);
tireRadius = 0.3;
if isfield(vehicleDescriptor, 'TireRadius')
	tireRadius = vehicleDescriptor.TireRadius;
end

% Seen from the rear, the vehicle's right is at the picture's right; from the
% front, at its left, and the same roll turns the other way
if strcmp(details.ViewFrom, "front")
	towardRight = -1;
	halfTrack = vehicleDescriptor.DistancesFrontTrack/2;
else
	towardRight = 1;
	halfTrack = vehicleDescriptor.DistancesRearTrack/2;
end
wheelsAcross = towardRight*halfTrack*[-1; 1];                        % left, right

% Body points: turned about the CG by the roll (positive is right side down),
% then moved to where the CG is
pictureRoll = towardRight*bodyRoll;
restHeight = details.SpringHeightAtRest;
centerHeight = vehicleDescriptor.DistancesCGAboveGround;
placeOnBody = @(points) [ ...
	stateY + points(:,1)*cos(pictureRoll) + (points(:,2) - centerHeight)*sin(pictureRoll), ...
	centerHeight + bodyHeight - points(:,1)*sin(pictureRoll) + (points(:,2) - centerHeight)*cos(pictureRoll)];

% The outline: a slab above the wheels, and a cabin up to the roof
halfWidth = halfTrack + 0.13;                                       % m
slabBottom = tireRadius + restHeight;
slabTop = slabBottom + 0.30;
roofHeight = max(vehicleDescriptor.DistancesHeight, slabTop + 0.3);
outline = [-1 slabBottom; -1 slabTop - 0.05; -0.9 slabTop; -0.66 roofHeight; 0.66 roofHeight; 0.9 slabTop; 1 slabTop - 0.05; 1 slabBottom];
drawnPoints.Body = placeOnBody(outline.*[halfWidth 1]);
windowBottom = slabTop + 0.04;
windowTop = roofHeight - 0.07;
drawnPoints.Window = placeOnBody([-0.76 windowBottom; -0.60 windowTop; 0.60 windowTop; 0.76 windowBottom].*[halfWidth 1]);
light = [0.78 slabTop - 0.17; 0.78 slabTop - 0.07; 0.96 slabTop - 0.07; 0.96 slabTop - 0.17];
drawnPoints.Lights = {placeOnBody(light.*[-halfWidth 1]); placeOnBody(light.*[halfWidth 1])};

% At each wheel: a stub axle inward, and from there the spring and the damper up
% to the body
inward = 0.27;                                                      % m, from the tire's middle to the spring
springsAcross = wheelsAcross - inward*sign(wheelsAcross);
drawnPoints.WheelCenters = [stateY + wheelsAcross, tireRadius + tireHeights(:)];
drawnPoints.SpringTops = placeOnBody([springsAcross, slabBottom*ones(2,1)]);
drawnPoints.SpringElongations = zeros(2,1);
[drawnPoints.Axles, drawnPoints.Springs, drawnPoints.DamperRods, drawnPoints.DamperTubes] = deal(cell(2,1));
for ith_wheel = 1:2
	springFoot = [stateY + springsAcross(ith_wheel), drawnPoints.WheelCenters(ith_wheel,2)];
	alongSpring = drawnPoints.SpringTops(ith_wheel,:) - springFoot;
	springLength = norm(alongSpring);
	elongation = springLength - restHeight;
	springPoints = fcn_VD_plotSpringPoints(elongation, NominalHeight=restHeight, FigNum=-1);
	damperShapes = fcn_VD_plotDamperPoints(elongation, NominalHeight=restHeight, DrawStyle="patch", Position="inside", FigNum=-1);
	% Those points stand upright; lean them along the line to the body
	upward = alongSpring/springLength;
	leanAndPlace = @(points) points*[upward(2) -upward(1); upward(1) upward(2)] + springFoot;
	drawnPoints.Axles{ith_wheel} = [drawnPoints.WheelCenters(ith_wheel,:); springFoot];
	drawnPoints.Springs{ith_wheel} = leanAndPlace(springPoints + [damperShapes.SpringOffset 0]);
	drawnPoints.DamperRods{ith_wheel} = leanAndPlace(damperShapes.LowerPoints);
	drawnPoints.DamperTubes{ith_wheel} = leanAndPlace(damperShapes.UpperPoints);
	drawnPoints.SpringElongations(ith_wheel) = elongation;
end
halfTire = 0.10;                                                    % m, half a tire's width
shoulder = 0.04;                                                    % m, cut off its corners
drawnPoints.Tire = [ ...
	-halfTire, -tireRadius + shoulder; -halfTire, tireRadius - shoulder; -halfTire + shoulder, tireRadius; halfTire - shoulder, tireRadius; ...
	halfTire, tireRadius - shoulder; halfTire, -tireRadius + shoulder; halfTire - shoulder, -tireRadius; -halfTire + shoulder, -tireRadius];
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
tireColor = [0.2 0.2 0.2];
[plotHandles.Tires, plotHandles.Axles, plotHandles.Springs, plotHandles.DamperRods, plotHandles.DamperTubes, plotHandles.Lights] = deal(gobjects(2,1));
plotHandles.Axes = axesHandle;
for ith_wheel = 1:2
	plotHandles.Axles(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 3.5, 'Color', tireColor);
	plotHandles.DamperRods(ith_wheel) = patch(axesHandle, 0, 0, [0.27 0.42 0.08], 'EdgeColor', 'k');
	plotHandles.DamperTubes(ith_wheel) = patch(axesHandle, 0, 0, [0.47 0.67 0.19], 'EdgeColor', 'k');
	plotHandles.Springs(ith_wheel) = plot(axesHandle, 0, 0, '-', 'LineWidth', 2.5, 'Color', [0 0.4470 0.7410]);
	plotHandles.Tires(ith_wheel) = patch(axesHandle, 0, 0, tireColor, 'EdgeColor', 'k');
end
plotHandles.Body = patch(axesHandle, 0, 0, details.Color, 'EdgeColor', 'k', 'LineWidth', 1);
if details.MotionDrawGain ~= 1
	set(plotHandles.Body, 'DisplayName', sprintf('body (motion drawn %g times larger)', details.MotionDrawGain));
end
plotHandles.Window = patch(axesHandle, 0, 0, [0.85 0.92 0.97], 'EdgeColor', 'k', 'LineWidth', 1);
lightColor = [0.80 0.05 0.05];
if strcmp(details.ViewFrom, "front")
	lightColor = [1 1 0.9];
end
for ith_light = 1:2
	plotHandles.Lights(ith_light) = patch(axesHandle, 0, 0, lightColor, 'EdgeColor', 'k');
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
place(plotHandles.Window, drawnPoints.Window);
for ith_wheel = 1:2
	place(plotHandles.Lights(ith_wheel), drawnPoints.Lights{ith_wheel});
	place(plotHandles.Tires(ith_wheel), drawnPoints.Tire + drawnPoints.WheelCenters(ith_wheel,:));
	place(plotHandles.Axles(ith_wheel), drawnPoints.Axles{ith_wheel});
	place(plotHandles.Springs(ith_wheel), drawnPoints.Springs{ith_wheel});
	place(plotHandles.DamperRods(ith_wheel), drawnPoints.DamperRods{ith_wheel});
	place(plotHandles.DamperTubes(ith_wheel), drawnPoints.DamperTubes{ith_wheel});
end
end % Ends fcn_INTERNAL_move
