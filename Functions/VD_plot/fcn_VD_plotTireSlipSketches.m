function sketchAxes = fcn_VD_plotTireSlipSketches(sketchAxes, options)
%% fcn_VD_plotTireSlipSketches
% Draws three stick-figure sketches of a tire, one per thing a tire makes
% from slip, into three axes (Sean, 2026-12-21, the Tires demo's goal panel):
%   1. top view: the tire turned by a slip angle alpha from its ground
%      velocity V, and the lateral force Fy it makes;
%   2. side view: the rim velocity r*omega at the contact patch against the
%      ground's V (shorter when braking), and the longitudinal force Fx at
%      the hub;
%   3. top view, the same alpha: the lateral force acting at the end of an
%      arm (mechanical plus pneumatic trail) behind the point where the
%      kingpin axis meets the ground, and the aligning moment Mz it makes.
% Signs follow the repo (README C1, C2; D105): alpha = velocity angle minus
% wheel angle, so a negative alpha makes a positive Fy (to the tire's left)
% and a negative (clockwise, self-aligning) Mz; a negative slip ratio is
% braking and makes a negative Fx. Each arrow says its sign "as shown".
% The trails and the speed difference are drawn larger than life, so they
% can be seen; the sketches say so.
%
% FORMAT:
%
%      sketchAxes = fcn_VD_plotTireSlipSketches(sketchAxes, ...
%          (SlipAngle=...), (SlipRatio=...), (FigNum=...))
%
% INPUTS:
%
%      sketchAxes: three axes handles, [lateral, longitudinal, moment]. Each
%      is cleared, set to equal scale with its axis lines hidden, and drawn
%      into.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      SlipAngle: the slip angle drawn in sketches 1 and 3, rad, not zero.
%      Default -10 deg (-0.1745 rad): the tire turned left of its velocity.
%
%      SlipRatio: the slip ratio drawn in sketch 2, (r*omega - V)/V, not
%      zero. Default -0.05 (braking).
%
%      FigNum: -1 skips the input checks (fast mode). Default [].
%
% OUTPUTS:
%
%      sketchAxes: the same three axes, drawn.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      fh = figure;
%      sketchAxes = [subplot(1,3,1,'Parent',fh) subplot(1,3,2,'Parent',fh) subplot(1,3,3,'Parent',fh)];
%      fcn_VD_plotTireSlipSketches(sketchAxes);
%
%     See the script: script_test_fcn_VD_plotTireSlipSketches
%     for a full test suite.
%
% This function was written on 2026_12_21 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireSlipSketches
%   % * First write, for the Tires demo's goal panel (card #1; mockup
%   %   reviewed by Sean 2026-12-21, Q301, Q304 A, Q305 A)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireSlipSketches
%   % * Solid lines only, told apart by color and width (L037, W147)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireSlipSketches
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	sketchAxes
	options.SlipAngle = -10*pi/180
	options.SlipRatio = -0.05
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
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
if flag_check_inputs
	if numel(sketchAxes) ~= 3 || ~all(isgraphics(sketchAxes, 'axes'))
		error('fcn_VD_plotTireSlipSketches:badAxes', 'sketchAxes must be three axes handles.');
	end
	if ~isscalar(options.SlipAngle) || ~isreal(options.SlipAngle) || options.SlipAngle == 0 || abs(options.SlipAngle) >= pi/4
		error('fcn_VD_plotTireSlipSketches:badSlipAngle', 'SlipAngle must be one nonzero angle, in rad, smaller than pi/4.');
	end
	if ~isscalar(options.SlipRatio) || ~isreal(options.SlipRatio) || options.SlipRatio == 0 || abs(options.SlipRatio) >= 1
		error('fcn_VD_plotTireSlipSketches:badSlipRatio', 'SlipRatio must be one nonzero number between -1 and 1.');
	end
end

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
slipAngleDegrees = options.SlipAngle*180/pi;
slipRatio = options.SlipRatio;
velocityDeg = 90;                                  % the ground velocity points up the page
wheelHeadingDeg = velocityDeg - slipAngleDegrees;  % alpha = velocity angle - wheel angle
% Signs (README C2, D105): Fy has the opposite sign to alpha; Mz has its sign
if slipAngleDegrees < 0
	lateralForceDeg = wheelHeadingDeg + 90;   % to the tire's left: positive Fy
	lateralSignText = '(positive as shown)';
	momentSignText = '(negative as shown)';
	alphaSignText = '(negative value shown)';
else
	lateralForceDeg = wheelHeadingDeg - 90;
	lateralSignText = '(negative as shown)';
	momentSignText = '(positive as shown)';
	alphaSignText = '(positive value shown)';
end
if slipRatio < 0
	longitudinalForceDeg = 180;   % backward: braking, negative Fx
	longitudinalSignText = {'(negative', 'as shown)'};
	sideTitle = 'Longitudinal force (side, braking)';
else
	longitudinalForceDeg = 0;
	longitudinalSignText = {'(positive', 'as shown)'};
	sideTitle = 'Longitudinal force (side, traction)';
end

colorTire = [0.30 0.30 0.30];
colorPatch = [0.65 0.65 0.65];
colorForce = [0.85 0.10 0.10];
colorMoment = [0.10 0.35 0.85];

%% Sketch 1: top view, lateral force
ax = sketchAxes(1);
fcn_INTERNAL_prepareAxes(ax, 'Lateral force (top view)', [-1.2 1.2], [-1.15 1.25]);
fcn_INTERNAL_drawTireTop(ax, wheelHeadingDeg, colorTire, colorPatch, false);
fcn_INTERNAL_wheelAxisLine(ax, wheelHeadingDeg);
fcn_INTERNAL_arrow(ax, [0 0], 1.05, velocityDeg, [0 0 0], 2.5, 1);
text(ax, 0.08, 1.05, 'V (ground)', 'FontSize', 8);
% alpha is measured from the wheel's axis to the velocity: the head is on
% the velocity's side
fcn_INTERNAL_arc(ax, [0 0], 0.75, wheelHeadingDeg, velocityDeg, [0 0 0], 0.6);
alphaLabelX = -0.28*sign(-slipAngleDegrees);
text(ax, alphaLabelX - 0.05, 0.86, '\alpha', 'FontSize', 12, 'FontWeight', 'bold');
text(ax, alphaLabelX - 0.67, 0.70, alphaSignText, 'FontSize', 7);
fcn_INTERNAL_arrow(ax, [0 0], 0.85, lateralForceDeg, colorForce, 3, 1);
forceTip = 0.85*[cosd(lateralForceDeg) sind(lateralForceDeg)];
text(ax, forceTip(1) - 0.10, forceTip(2) - 0.15, 'F_y', 'Color', colorForce, 'FontSize', 12, 'FontWeight', 'bold');
text(ax, forceTip(1) - 0.20, forceTip(2) - 0.28, lateralSignText, 'FontSize', 7);

%% Sketch 2: side view, longitudinal force
ax = sketchAxes(2);
fcn_INTERNAL_prepareAxes(ax, sideTitle, [-1.65 1.45], [-0.6 2.1]);
fcn_INTERNAL_drawTireSide(ax, colorTire, colorPatch);
fcn_INTERNAL_arc(ax, [0 0.95], 0.35, 60, -30, colorTire, 1);   % the wheel spins clockwise, rolling right
text(ax, 0.32, 1.42, '\omega', 'FontSize', 12, 'Color', colorTire, 'FontWeight', 'bold');
% The two velocities at the contact patch, drawn just under it so both
% show; their difference is drawn about 6.5 times larger than life
groundLength = 1.10;
rimLength = groundLength*(1 + 6.5*slipRatio);
rimLength = min(max(rimLength, 0.25), 1.6);
fcn_INTERNAL_arrow(ax, [-0.55 -0.20], rimLength, 0, colorTire, 4, 1);
text(ax, -0.55 + rimLength + 0.07, -0.20, 'r\omega (rim)', 'FontSize', 8, 'Color', colorTire);
fcn_INTERNAL_arrow(ax, [-0.55 -0.42], groundLength, 0, [0 0 0], 4, 1);
text(ax, -0.55 + groundLength + 0.07, -0.42, 'V (ground)', 'FontSize', 8);
fcn_INTERNAL_arrow(ax, [0 0.95], 0.85, longitudinalForceDeg, colorForce, 3, 1);   % the force, at the hub
if slipRatio < 0
	forceLabelX = -1.55;
else
	forceLabelX = 1.0;
end
text(ax, forceLabelX, 0.95, 'F_x', 'Color', colorForce, 'FontSize', 12, 'FontWeight', 'bold');
text(ax, forceLabelX - 0.07, 0.74, longitudinalSignText, 'FontSize', 7);

%% Sketch 3: top view, aligning moment about the kingpin's ground point
ax = sketchAxes(3);
fcn_INTERNAL_prepareAxes(ax, 'Aligning moment (top view)', [-1.2 1.2], [-1.15 1.25]);
fcn_INTERNAL_drawTireTop(ax, wheelHeadingDeg, colorTire, colorPatch, true);
fcn_INTERNAL_wheelAxisLine(ax, wheelHeadingDeg);
forwardUnit = [cosd(wheelHeadingDeg) sind(wheelHeadingDeg)];
mechanicalTrailDrawn = 0.15;   % drawn about 5 times larger than life (16.5 mm)
pneumaticTrailDrawn = 0.22;    % drawn about 5 times larger than life (30 mm)
kingpinPoint = mechanicalTrailDrawn*forwardUnit;
forcePoint = -pneumaticTrailDrawn*forwardUnit;
plot(ax, [kingpinPoint(1) forcePoint(1)], [kingpinPoint(2) forcePoint(2)], '-', 'Color', [0 0 0], 'LineWidth', 5);
plot(ax, kingpinPoint(1), kingpinPoint(2), 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
plot(ax, 0, 0, '+', 'MarkerSize', 9, 'Color', 'w', 'LineWidth', 2);
fcn_INTERNAL_arrow(ax, forcePoint, 0.75, lateralForceDeg, colorForce, 3, 1);
forceTip = forcePoint + 0.75*[cosd(lateralForceDeg) sind(lateralForceDeg)];
text(ax, forceTip(1) - 0.10, forceTip(2) - 0.15, 'F_y', 'Color', colorForce, 'FontSize', 12, 'FontWeight', 'bold');
text(ax, forceTip(1) - 0.20, forceTip(2) - 0.28, lateralSignText, 'FontSize', 7);
% The moment's arc, on the force's side of the kingpin: clockwise when Mz
% is negative (it turns the wheel back toward V)
if slipAngleDegrees < 0
	fcn_INTERNAL_arc(ax, kingpinPoint, 0.42, 200, 120, colorMoment, 1);
	momentLabel = [-0.62 0.58];
else
	fcn_INTERNAL_arc(ax, kingpinPoint, 0.42, -20, 60, colorMoment, 1);
	momentLabel = [0.30 0.58];
end
text(ax, momentLabel(1), momentLabel(2), 'M_z', 'Color', colorMoment, 'FontSize', 12, 'FontWeight', 'bold');
text(ax, momentLabel(1) - 0.23, momentLabel(2) + 0.18, momentSignText, 'FontSize', 7);
fcn_INTERNAL_arrow(ax, [-1.1 -0.1], 0.55, velocityDeg, [0 0 0], 1.5, 1);
text(ax, -1.03, 0.40, 'V', 'FontSize', 9);
plot(ax, [kingpinPoint(1) 0.45], [kingpinPoint(2) 0.55], 'k-', 'LineWidth', 0.75);   % leader lines to the labels
text(ax, 0.47, 0.58, 'kingpin', 'FontSize', 8);
plot(ax, [forcePoint(1) 0.45], [forcePoint(2) -0.45], 'k-', 'LineWidth', 0.75);
text(ax, 0.47, -0.52, {'arm: the trails', '(drawn 5x)'}, 'FontSize', 8);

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

%% fcn_INTERNAL_prepareAxes
function fcn_INTERNAL_prepareAxes(ax, titleText, xLimits, yLimits)
% Clears the axes and sets an equal scale with the axis lines hidden
cla(ax);
hold(ax, 'on');
axis(ax, 'equal');
set(ax, 'XLim', xLimits, 'YLim', yLimits);
axis(ax, 'off');
title(ax, titleText, 'FontSize', 10, 'Visible', 'on');
end % Ends fcn_INTERNAL_prepareAxes

%% fcn_INTERNAL_drawTireTop
function fcn_INTERNAL_drawTireTop(ax, headingDeg, colorTire, colorPatch, flagShowPatch)
% A tire seen from above: a dark rectangle, long along its heading; with
% its contact patch (lighter) when asked
[xs, ys] = fcn_INTERNAL_rotatedRectangle(1.0, 0.34, headingDeg);
patch(ax, xs, ys, colorTire, 'EdgeColor', 'k', 'LineWidth', 1.5);
if flagShowPatch
	[xs, ys] = fcn_INTERNAL_rotatedRectangle(0.62, 0.26, headingDeg);
	patch(ax, xs, ys, colorPatch, 'EdgeColor', 'none');
end
end % Ends fcn_INTERNAL_drawTireTop

%% fcn_INTERNAL_rotatedRectangle
function [xs, ys] = fcn_INTERNAL_rotatedRectangle(lengthAlong, widthAcross, headingDeg)
% The corners of a rectangle centered at the origin, its length along headingDeg
corners = [lengthAlong/2 widthAcross/2; -lengthAlong/2 widthAcross/2; ...
	-lengthAlong/2 -widthAcross/2; lengthAlong/2 -widthAcross/2];
rotation = [cosd(headingDeg) -sind(headingDeg); sind(headingDeg) cosd(headingDeg)];
points = (rotation*corners')';
xs = points(:,1);
ys = points(:,2);
end % Ends fcn_INTERNAL_rotatedRectangle

%% fcn_INTERNAL_wheelAxisLine
function fcn_INTERNAL_wheelAxisLine(ax, headingDeg)
% A thin gray line along the wheel's own forward axis
unitVector = [cosd(headingDeg) sind(headingDeg)];
plot(ax, 0.95*[-unitVector(1) unitVector(1)], 0.95*[-unitVector(2) unitVector(2)], '-', ...
	'Color', [0.60 0.60 0.60], 'LineWidth', 0.8);
end % Ends fcn_INTERNAL_wheelAxisLine

%% fcn_INTERNAL_drawTireSide
function fcn_INTERNAL_drawTireSide(ax, colorTire, colorPatch)
% A tire seen from the side: a circle cut flat at the ground (the contact
% patch), its rim, its hub, and the ground hatched below
radius = 0.95;
hubHeight = 0.95;
flatHeight = 0.06;
angles = linspace(0, 2*pi, 400);
xs = radius*cos(angles);
ys = max(hubHeight + radius*sin(angles), flatHeight);
patch(ax, xs, ys, colorTire, 'EdgeColor', 'k', 'LineWidth', 1.5);
patch(ax, 0.55*cos(angles), hubHeight + 0.55*sin(angles), [0.75 0.75 0.75], 'EdgeColor', 'k');
plot(ax, 0, hubHeight, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
halfPatch = sqrt(radius^2 - (hubHeight - flatHeight)^2);
plot(ax, [-halfPatch halfPatch], [flatHeight flatHeight], '-', 'Color', colorPatch, 'LineWidth', 6);
plot(ax, [-1.2 1.2], [0 0], 'k-', 'LineWidth', 1.5);
for xHatch = -1.15:0.15:1.15
	plot(ax, [xHatch xHatch-0.08], [0 -0.08], 'k-', 'LineWidth', 0.75);
end
end % Ends fcn_INTERNAL_drawTireSide

%% fcn_INTERNAL_arrow
function fcn_INTERNAL_arrow(ax, startPoint, arrowLength, angleDeg, color, lineWidth, headScale)
% A straight arrow with a filled head, in data units (the axes are equal)
unitVector = [cosd(angleDeg) sind(angleDeg)];
normalVector = [-unitVector(2) unitVector(1)];
tip = startPoint + arrowLength*unitVector;
headLength = 0.12*headScale;
headWidth = 0.07*headScale;
headBase = tip - headLength*unitVector;
plot(ax, [startPoint(1) headBase(1)], [startPoint(2) headBase(2)], '-', 'Color', color, 'LineWidth', lineWidth);
head = [tip; headBase + headWidth*normalVector; headBase - headWidth*normalVector];
patch(ax, head(:,1), head(:,2), color, 'EdgeColor', color);
end % Ends fcn_INTERNAL_arrow

%% fcn_INTERNAL_arc
function fcn_INTERNAL_arc(ax, center, radius, fromDeg, toDeg, color, headScale)
% An arc from one angle to another, with an arrowhead at its end
angles = linspace(fromDeg, toDeg, 60);
xs = center(1) + radius*cosd(angles);
ys = center(2) + radius*sind(angles);
plot(ax, xs, ys, '-', 'Color', color, 'LineWidth', 2);
tangentDeg = toDeg + sign(toDeg - fromDeg)*90;
headLength = 0.12*headScale;
tip = [xs(end) ys(end)];
fcn_INTERNAL_arrow(ax, tip - headLength*[cosd(tangentDeg) sind(tangentDeg)], headLength, tangentDeg, color, 2, headScale);
end % Ends fcn_INTERNAL_arc
