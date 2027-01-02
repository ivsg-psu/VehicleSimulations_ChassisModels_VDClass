%% script_demo_VD_roadSurfaces
% Demo: roads with shape. A road is a grid of heights along the road and
% across it; the ground under any wheel is looked up from it. Panels 1 to 8
% show the ready-made test roads, each in the four views of
% fcn_VD_plotRoadSurface; panel 9 a road whose height and friction both
% change; panel 10 the lines to type to see, change and make roads.
%
% These roads are the test cases for the suspension models. The vehicle
% models with four wheels use only a road's friction so far.
%
% Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_roadSurfaces.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_roadSurfaces
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_VD_roadSurfaces
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances along and across the road in m, heights in cm, slopes in
% deg or percent, and speeds in m/s.
%
% This script was written on 2026_12_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_roadSurfaces
%   % * First write (W190)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with
%   % "Panel" and its number, and the header says the units

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
trackPositions = [-4.7 -6.3];        % m, transverse: the left and right wheels of a car centered in the right lane
secondsPerPanel = 8;                 % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_plotRoadSurface','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Roads with shape, and how to make your own', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: the roads, and the stretch of each to show
% One row per panel: the road's name, the stations and the transverse
% positions to show ([]: the whole width), and what to say. In the text,
% <T> and <S> become the number of grid lines across and along the road
roadPanels = { ...
	'pothole', [87 95], [-7.3 -3.7], ['a road is a grid of heights: along the road (station) and across it (transverse, positive to the left). ' ...
		'Four views of one stretch, with a pothole under the right wheels (orange). Its square edges are pairs of grid lines 1 cm apart.']; ...
	'gradeAndBank', [0 100], [], ['a steady slope needs only its ends: 1 deg uphill and 2 deg up to the left, from a grid of <T> x <S> heights, ' ...
		'for the whole road. What lies between is interpolated, exactly.']; ...
	'crownAndDitch', [85 110], [], ['a crown, 2% down to both sides so that water runs off, and a ditch beside the shoulder. A grid line is needed only where the ' ...
		'slope changes: <T> lines across the road.']; ...
	'step', [87 95], [], ['a step up of 5 cm over 1 cm of road, like a square curb: the hardest single hit.']; ...
	'speedBump', [87 95], [], ['a speed bump, 8 cm high and 1 m long. Both sides rise together, first at the front axle, then at the rear.']; ...
	'alternatingBumps', [85 115], [], ['bumps under the left and the right wheels in turn, 4 m from one left bump to the next: they make a car roll, and twist it.']; ...
	'washboard', [85 115], [], ['a washboard: waves 0.8 m long, 2 cm up and down. At 9.7 m/s they shake a tire 12 times a second, as fast as ' ...
		'the quarter-car''s wheel hops by itself.']; ...
	'offRoad', [85 110], [], ['rough ground, 5 cm RMS: every wheel meets heights of its own. The ground is random, not measured; the option Seed picks another one.']};

scenes = struct('Road', {}, 'StationRange', {}, 'TransverseRange', {}, 'TrackPositions', {}, 'Text', {});
for ith_road = 1:size(roadPanels, 1)
	scenes(ith_road).Road = fcn_VD_fillStandardRoadSurface(roadPanels{ith_road,1});
	scenes(ith_road).StationRange = roadPanels{ith_road,2};
	scenes(ith_road).TransverseRange = roadPanels{ith_road,3};
	scenes(ith_road).TrackPositions = trackPositions;
	gridSize = size(scenes(ith_road).Road.Heights);
	scenes(ith_road).Text = strrep(strrep(roadPanels{ith_road,4}, '<T>', num2str(gridSize(1))), '<S>', num2str(gridSize(2)));
end

% Height and friction together: rough ground with an icy patch
scenes(end+1) = scenes(end);
scenes(end).Road.Friction = struct('Type', 'stRegions', 'Regions', [92 102 -7.3 -5.5 fcn_VD_roadFrictionCoefficient('ice')]);
scenes(end).Text = ['height and friction are separate layers of one road: here the rough ground again, with ice under the right wheels for 10 m. ' ...
	'Each layer has its own grid or boxes, so they need not match.'];

% The lines a reader types, and the road that the last two of them make: a
% ramp up to a plateau
codeLines = { ...
	'road = fcn_VD_fillStandardRoadSurface(''pothole'', FeatureHeight=0.10);'; ...
	'fcn_VD_plotRoadSurface(road, StationRange=[87 95], TrackPositions=[-4.7 -6.3], FigNum=1);'; ...
	'[height, normal, friction] = fcn_VD_roadSurface(road, [40.2 -0.8]);   % X and Y of a tire'; ...
	'myRoad = struct(''Type'',''stGrid'', ''ReferencePath'',[0 0; 50 0], ...'; ...
	'    ''Stations'',[0 20 30 50], ''Transverse'',[-4 4], ''Heights'',[0 0 0.5 0.5; 0 0 0.5 0.5]);'; ...
	'fcn_VD_plotRoadSurface(myRoad, FigNum=2);'};
codeScene = struct('Road', struct('Type', 'stGrid', 'ReferencePath', [0 0; 50 0], ...
	'Stations', [0 20 30 50], 'Transverse', [-4 4], 'Heights', [0 0 0.5 0.5; 0 0 0.5 0.5]), ...
	'StationRange', [], 'TransverseRange', [], 'TrackPositions', [0.8 -0.8], 'Text', '');

%% The panels: one per road
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
for ith_scene = 1:numel(scenes)
	thisScene = scenes(ith_scene);
	panels(ith_scene,1) = fcn_INTERNAL_makePanel({sprintf('Panel %d: %s', ith_scene, thisScene.Text)}, secondsPerPanel, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawRoad(demoAxes, thisScene));
end
panels(end+1,1) = fcn_INTERNAL_makePanel({sprintf(['Panel %d: make your own: these lines, typed at the repo''s root folder, draw a deeper pothole, ask for the ground under one ' ...
	'tire, and make a new road, a ramp, shown below. They are in the Command Window too, ready to copy.'], numel(scenes) + 1)}, secondsPerPanel, ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawCode(demoAxes, codeLines, codeScene));

fprintf(1, '\nTo see, ask and make roads (the last panel of the demo):\n\n%s\n\n', strjoin(codeLines, newline));

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_roadSurfaces', StartPanel=startPanel);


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

%% fcn_INTERNAL_drawRoad
function stepLines = fcn_INTERNAL_drawRoad(demoAxes, scene)
% The four views of one road
stepLines = {};
fcn_INTERNAL_drawViews(fcn_INTERNAL_makeAxes(demoAxes, [0 0.64 0.40 0.44; 0.58 0.64 0.32 0.42; 0 0.13 0.40 0.34; 0.58 0.06 0.32 0.42]), scene);
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_drawCode
function stepLines = fcn_INTERNAL_drawCode(demoAxes, codeLines, scene)
% The lines to type, and the road that the last two make
stepLines = {};
madeAxes = fcn_INTERNAL_makeAxes(demoAxes, [0 0.88 1 0.22; 0 0.50 0.40 0.27; 0.58 0.50 0.32 0.26; 0 0.13 0.40 0.21; 0.58 0.06 0.32 0.26]);
codeAxes = madeAxes(1);
box(codeAxes, 'on');
set(codeAxes, 'XLim', [0 1], 'YLim', [0 1], 'XTick', [], 'YTick', [], 'Color', [0.96 0.96 0.96]);
text(codeAxes, 0.01, 0.5, codeLines, 'FontName', 'FixedWidth', 'FontSize', 7, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
fcn_INTERNAL_drawViews(madeAxes(2:5), scene);
end % Ends fcn_INTERNAL_drawCode

%% fcn_INTERNAL_drawViews
function fcn_INTERNAL_drawViews(viewAxes, scene)
% One scene in four axes, which keep their places: MATLAB makes an axes
% smaller when it gets a legend or a color bar
places = get(viewAxes, 'InnerPosition');
fcn_VD_plotRoadSurface(scene.Road, StationRange=scene.StationRange, TransverseRange=scene.TransverseRange, ...
	TrackPositions=scene.TrackPositions, AxesHandles=viewAxes);
set(viewAxes, {'InnerPosition'}, places);
end % Ends fcn_INTERNAL_drawViews

%% fcn_INTERNAL_makeAxes
function madeAxes = fcn_INTERNAL_makeAxes(demoAxes, places)
% New axes in the place of the navigator's own, one per row of places:
% [left bottom width height] as fractions of the navigator's plot box. The
% navigator deletes every axes tagged 'demoPanels_tile' before the next
% step (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
madeAxes = gobjects(1, size(places, 1));
for ith_axes = 1:size(places, 1)
	madeAxes(ith_axes) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', 8, 'InnerPosition', ...
		[plotBox(1:2) + places(ith_axes,1:2).*plotBox(3:4), places(ith_axes,3:4).*plotBox(3:4)]);
	hold(madeAxes(ith_axes), 'on');
end
end % Ends fcn_INTERNAL_makeAxes
