%% script_demo_VD_vehicleDrawings
% Demo: this library's stick-figure vehicle drawings, side by side.
% Panel 1: one image with all of them: the five vehicle models seen from
% above, the vehicle seen from the side, and the spring and damper, each
% with the function and the option that draws it. Panel 2: how to read a
% drawing: what each line and arrow means. Panel 3: the lines to type to
% draw your own; they are also printed in the Command Window, to copy.
%
% The later demos use these drawings. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_vehicleDrawings.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_vehicleDrawings
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_VD_vehicleDrawings
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, forces in N and angles in rad.
%
% This script was written on 2026_12_28 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleDrawings
%   % * First write (W185, D325)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number as the figure counts it

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
angleDrawGain = 5;                   % wheel angles are drawn this many times larger, so a few degrees show
forceScale = 1/2500;                 % m of arrow per N
secondsPerPanel = 8;                 % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_plotVehicleStickFigure','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: The vehicle drawings, and the functions that draw them', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: what each drawing shows, all at the same moment of a left turn
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;

% The five models seen from above, simplest first. Each draws only what it
% has. The states are examples, not simulated. Forces are [Fx Fy] in N, one
% row per wheel; dt7dof's wheels are in the order FL RL RR FR
detailsFor = @(bodyType, slipDisplay) struct('BodyType', bodyType, 'SlipDisplay', slipDisplay, 'AngleDrawGain', angleDrawGain, 'ForceScale', forceScale);
topViews = struct( ...
	'Name', {'Point mass', 'Kinematic bicycle', 'st2dof', 'st5dof', 'dt7dof'}, ...
	'What', {'a dot that travels', 'wheels roll, no slip', 'slip, cornering force', 'also drive and brake', 'four wheels'}, ...
	'States', { ...
		struct('X', 0, 'Y', 0, 'Phi', pi/2), ...
		struct('X', 0, 'Y', 0, 'Phi', pi/2, 'SteeringAngles', [0.05 0], 'SlipAngles', [0 0]), ...
		struct('X', 0, 'Y', 0, 'Phi', pi/2, 'SteeringAngles', [0.05 0], 'SlipAngles', [-0.02 -0.015], 'TireForces', [0 3000; 0 2500]), ...
		struct('X', 0, 'Y', 0, 'Phi', pi/2, 'SteeringAngles', [0.05 0], 'SlipAngles', [-0.02 -0.015], 'TireForces', [2500 3000; -1800 2500]), ...
		struct('X', 0, 'Y', 0, 'Phi', pi/2, 'SteeringAngles', [0.05 0], 'SlipAngles', [-0.022 -0.016 -0.014 -0.018], ...
			'TireForces', [2000 1500; -1800 1200; -1800 1500; 2000 1900])}, ...
	'Details', {detailsFor("pointMass", "none"), detailsFor("singleTrack", "travelLine"), detailsFor("singleTrack", "both"), ...
		detailsFor("singleTrack", "both"), detailsFor("doubleTrack", "both")});
% A point mass has no heading of its own: its outline is drawn at a fixed
% one, and only its line of travel turns
topViews(1).States.Phi = pi/2 + 0.25;
topViews(1).Details.BodyHeading = pi/2;

% The vehicle seen from the side: braking, and leaning in the left turn
sideViews = struct( ...
	'Name', {'Bicycle, braking', 'Four wheels, on a bump, leaning'}, ...
	'States', {struct('BodyPitch', 2.5*pi/180), struct('BodyRoll', 3*pi/180, 'TireHeights', [0 0 0.08 0])}, ...
	'BodyType', {"singleTrack", "doubleTrack"});

% The lines a reader types to draw their own
codeLines = { ...
	'load(fullfile(''Data'',''vehicleParameters_2013ToyotaPriusFour.mat''),''vehicleParameters'');'; ...
	'myStates = struct(''X'',0, ''Y'',0, ''Phi'',0.3, ''SteeringAngles'',[0.1 0]);'; ...
	'myLook = struct(''BodyType'',"doubleTrack");'; ...
	'fcn_VD_plotVehicleStickFigure(vehicleParameters, myStates, PlotDetails=myLook, FigNum=1);'; ...
	'fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct(''BodyPitch'',0.04), FigNum=2);'};

% What the drawing functions need, in one structure
sceneData = struct('VehicleParameters', vehicleParameters, 'TopViews', topViews, 'SideViews', sideViews);
sceneData.CodeLines = codeLines;

%% The panels: one per step of the story
drawWith = @(drawFunction) @(demoAxes, stepIndex) drawFunction(demoAxes, sceneData, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1: the vehicle drawings that the later demos use. Top row: the five vehicle models from above, each drawn with only what ' ...
	'that model has. Bottom row: the vehicle from the side, and the spring and damper.']}, secondsPerPanel, drawWith(@fcn_INTERNAL_drawAll)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: how to read a drawing, here dt7dof''s. Wheel angles are drawn %g times larger than they are, so a few ' ...
	'degrees can be seen. Change that with AngleDrawGain.'], angleDrawGain)}, secondsPerPanel, drawWith(@fcn_INTERNAL_drawParts)); ...
	fcn_INTERNAL_makePanel({['Panel 3: draw your own: these five lines, typed at the repo''s root folder, make the two drawings below them. The same lines ' ...
	'are in the Command Window, ready to copy.']}, secondsPerPanel, drawWith(@fcn_INTERNAL_drawCode))];

fprintf(1, '\nTo draw your own vehicle (panel 3 of the demo):\n\n%s\n\n', strjoin(codeLines, newline));

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_vehicleDrawings', StartPanel=startPanel);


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

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, secondsPerStep, drawFunction)
% One still panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = 1;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawAll
function stepLines = fcn_INTERNAL_drawAll(demoAxes, sceneData, ~)
% Panel 1: every drawing, in two rows, with its name and the option that
% draws it
stepLines = {};
[topAxes, sideAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0 0.44 1 0.60; 0 -0.04 1 0.44]);
codeColor = [0 0.35 0.65];

% From above, heading up, one column per model
columnWidth = 6.3;                              % m
for ith_view = 1:numel(sceneData.TopViews)
	thisView = sceneData.TopViews(ith_view);
	thisView.States.X = columnWidth*(ith_view - 1);
	thisView.Details.AxesHandle = topAxes;
	fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, thisView.States, PlotDetails=thisView.Details);
	text(topAxes, thisView.States.X, 4.9, thisView.Name, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
	text(topAxes, thisView.States.X, 4.1, thisView.What, 'HorizontalAlignment', 'center', 'FontSize', 8);
	text(topAxes, thisView.States.X, -3.4, {sprintf('BodyType="%s"', thisView.Details.BodyType), sprintf('SlipDisplay="%s"', thisView.Details.SlipDisplay)}, ...
		'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', codeColor, 'Interpreter', 'none');
end
text(topAxes, -2.9, 5.9, 'From above:  fcn_VD_plotVehicleStickFigure', 'FontWeight', 'bold', 'Color', codeColor, 'Interpreter', 'none');
set(topAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-0.55 4.55]*columnWidth,'YLim', [-4.2 6.5], 'XTick', [], 'YTick', []);

% From the side
sideCenters = [0 5.4];                          % m
for ith_view = 1:2
	thisView = sceneData.SideViews(ith_view);
	thisView.States.X = sideCenters(ith_view);
	plot(sideAxes, sideCenters(ith_view) + [-2.5 2.1], [0 0], '-', 'LineWidth', 2, 'Color', [0.55 0.55 0.55]);
	fcn_VD_plotVehicleStickFigureSide(sceneData.VehicleParameters, thisView.States, PlotDetails=struct('BodyType', thisView.BodyType, 'AxesHandle', sideAxes));
	text(sideAxes, sideCenters(ith_view) - 0.2, 1.95, thisView.Name, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
	text(sideAxes, sideCenters(ith_view) - 0.2, -0.3, sprintf('BodyType="%s"', thisView.BodyType), 'HorizontalAlignment', 'center', 'FontSize', 7, ...
		'Color', codeColor, 'Interpreter', 'none');
end
text(sideAxes, -2.5, 2.5, 'From the side:  fcn_VD_plotVehicleStickFigureSide', 'FontWeight', 'bold', 'Color', codeColor, 'Interpreter', 'none');

% The spring and the damper by themselves, larger, in both damper styles
text(sideAxes, 7.9, 2.5, {'fcn_VD_plotSpringPoints', 'fcn_VD_plotDamperPoints'}, 'FontWeight', 'bold', 'Color', codeColor, 'Interpreter', 'none', ...
	'VerticalAlignment', 'middle', 'FontSize', 8);
damperStyles = ["patch" "line"];
for ith_style = 1:2
	unitCenter = 8.0 + 1.1*ith_style;
	springPoints = fcn_VD_plotSpringPoints(0, NominalHeight=1.4, FigNum=-1);
	damperShapes = fcn_VD_plotDamperPoints(0, NominalHeight=1.4, DrawStyle=damperStyles(ith_style), FigNum=-1);
	if ith_style == 1
		patch(sideAxes, unitCenter + damperShapes.LowerPoints(:,1), 0.2 + damperShapes.LowerPoints(:,2), [0.27 0.42 0.08]);
		patch(sideAxes, unitCenter + damperShapes.UpperPoints(:,1), 0.2 + damperShapes.UpperPoints(:,2), [0.47 0.67 0.19]);
	else
		plot(sideAxes, unitCenter + damperShapes.LowerPoints(:,1), 0.2 + damperShapes.LowerPoints(:,2), '-', 'LineWidth', 2, 'Color', [0.27 0.42 0.08]);
		plot(sideAxes, unitCenter + damperShapes.UpperPoints(:,1), 0.2 + damperShapes.UpperPoints(:,2), '-', 'LineWidth', 2, 'Color', [0.47 0.67 0.19]);
	end
	plot(sideAxes, unitCenter + springPoints(:,1), 0.2 + springPoints(:,2), '-', 'LineWidth', 2.5, 'Color', [0 0.4470 0.7410]);
	text(sideAxes, unitCenter, -0.3, sprintf('"%s"', damperStyles(ith_style)), 'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', codeColor);
end
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.7 11.7], 'YLim', [-0.6 2.8], 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_drawAll

%% fcn_INTERNAL_drawParts
function stepLines = fcn_INTERNAL_drawParts(demoAxes, sceneData, ~)
% Panel 2: dt7dof's drawing, large, and what each part means, in its color
stepLines = {};
partsAxes = fcn_INTERNAL_makeAxes(demoAxes, [0 0 1 1]);
thisView = sceneData.TopViews(end);
thisView.States.Phi = 0;
thisView.Details.AxesHandle = partsAxes;
plotHandles = fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, thisView.States, PlotDetails=thisView.Details);
details = thisView.Details;
newtonsPerMeter = 1/details.ForceScale;
meanings = { ...
	'body, and the lines between its axles', get(plotHandles.Frame, 'Color'); ...
	'wheel, turned by its steering angle', [0.25 0.25 0.25]; ...
	'thin line through a wheel: where it travels;', get(plotHandles.TravelLines, 'Color'); ...
	'     the angle between them is the slip', get(plotHandles.TravelLines, 'Color'); ...
	'force along a wheel, driving', [0 0.60 0]; ...
	'force along a wheel, braking', [0.90 0 0]; ...
	'force across a wheel, cornering', [0.55 0 0.55]; ...
	sprintf('(1 m of arrow is %g N)', newtonsPerMeter), [0.3 0.3 0.3]};
for ith_meaning = 1:size(meanings, 1)
	text(partsAxes, 3.3, 2.3 - 0.6*ith_meaning + 0.4, meanings{ith_meaning,1}, 'Color', meanings{ith_meaning,2}, 'FontWeight', 'bold', 'FontSize', 9);
end
set(partsAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-3.3 8.6], 'YLim', [-3 3]);
xlabel(partsAxes, 'X [m]', 'Interpreter', 'none');
ylabel(partsAxes, 'Y [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawParts

%% fcn_INTERNAL_drawCode
function stepLines = fcn_INTERNAL_drawCode(demoAxes, sceneData, ~)
% Panel 3: the lines to type, and the two drawings they make
stepLines = {};
[codeAxes, topAxes, sideAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0 0.72 1 0.30; 0 0 0.46 0.60; 0.54 0 0.46 0.60]);
set(codeAxes, 'XLim', [0 1], 'YLim', [0 1], 'XTick', [], 'YTick', [], 'Color', [0.96 0.96 0.96]);
text(codeAxes, 0.01, 0.5, sceneData.CodeLines, 'FontName', 'FixedWidth', 'FontSize', 7, 'Interpreter', 'none', 'VerticalAlignment', 'middle');

% The same calls as the lines, in this panel's axes instead of new figures
fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, struct('X', 0, 'Y', 0, 'Phi', 0.3, 'SteeringAngles', [0.1 0]), ...
	PlotDetails=struct('BodyType', "doubleTrack", 'AxesHandle', topAxes));
fcn_VD_plotVehicleStickFigureSide(sceneData.VehicleParameters, struct('BodyPitch', 0.04), PlotDetails=struct('AxesHandle', sideAxes));
set([topAxes sideAxes], 'DataAspectRatio', [1 1 1], 'XLim', [-3 3]);
set(topAxes, 'YLim', [-2.2 2.2]);
set(sideAxes, 'YLim', [-0.4 2.2]);
xlabel(topAxes, 'X [m]', 'Interpreter', 'none');
ylabel(topAxes, 'Y [m]', 'Interpreter', 'none');
xlabel(sideAxes, 'X [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawCode

%% fcn_INTERNAL_makeAxes
function varargout = fcn_INTERNAL_makeAxes(demoAxes, places)
% New axes in the place of the navigator's own, one per row of places:
% [left bottom width height] as fractions of the navigator's plot box. The
% navigator deletes every axes tagged 'demoPanels_tile' before the next
% step (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
varargout = cell(1, size(places, 1));
for ith_axes = 1:size(places, 1)
	thisAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1:2) + places(ith_axes,1:2).*plotBox(3:4), places(ith_axes,3:4).*plotBox(3:4)]);
	hold(thisAxes, 'on'); box(thisAxes, 'on');
	varargout{ith_axes} = thisAxes;
end
end % Ends fcn_INTERNAL_makeAxes
