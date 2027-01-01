function animationInfo = fcn_VD_plotAnimateLanes(laneRuns, options)
%% fcn_VD_plotAnimateLanes
% Animates several runs side by side, one LANE each, stacked bottom to
% top, so a viewer can compare them as they drive (W073). It knows
% nothing about vehicle models: each lane is any structure with Time, X,
% Y and Phi (as fcn_VD_simulateModel gives), and each lane's vehicle is
% drawn by a drawing function the caller may give (W072's drawings), or
% by a plain dot with a heading line.
%
% What the viewer sees:
%      - The camera pans left to right at a uniform speed (PanSpeed).
%      - LanesShown lanes fit in the window at once. When there are more
%        lanes, the view slides up one lane at a time, at evenly spaced
%        moments: the lowest lane slides off the bottom while the next
%        one appears at the top.
%      - A lane fades in as it slides into the window and fades out as it
%        leaves (its vehicle, its trace and its name).
%      - Each vehicle leaves a trace of where it has been.
% The frames can be written to a GIF (GifFile).
%
% FORMAT:
%
%      animationInfo = fcn_VD_plotAnimateLanes(laneRuns, ...
%          (DrawFunctions=...), (LaneNames=...), (LaneColors=...), ...
%          (LaneSpacing=...), (LanesShown=...), (ViewWidth=...), ...
%          (PanSpeed=...), (FrameStep=...), (TransitionTime=...), ...
%          (GifFile=...), (FrameDelay=...), (Visible=...), (FigNum=...))
%
% INPUTS:
%
%      laneRuns: a structure array (or cell array of structures), one per
%      lane, bottom lane first, each with Time, X, Y, Phi (N x 1, s, m, m,
%      rad). Other fields are ignored. A run that ends early holds its
%      last pose.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      DrawFunctions: {} (default: a dot and a heading line for every
%      lane), or a cell array, one function handle per lane, called as
%          handles = drawFunction(axesHandle, pose, handles, laneColor)
%      with pose = [X Y Phi] (Y already moved up to the lane), handles []
%      on the first call (make the graphics and return their handles) and
%      the returned handles afterwards (move them). The engine fades
%      whatever handles come back.
%
%      LaneNames: strings shown at the left of each lane. Default: each
%      run's Model field if it has one, else "lane 1", "lane 2", ...
%
%      LaneColors: K x 3 colors, one per lane. Default: MATLAB's line
%      colors.
%
%      LaneSpacing: the distance between lane centers, m. Default: 1.25
%      times the widest sideways spread of any run, and at least 4 m. Each
%      run's spread is centered in its lane.
%
%      LanesShown: how many lanes fit in the window. Default 2.
%
%      ViewWidth: the width of the window along X, m. Default 40.
%
%      PanSpeed: the camera's speed along X, m/s. Default: the mean of
%      each run's (X end - X start)/(time end - time start).
%
%      FrameStep: time between frames, s. Default 0.1.
%
%      TransitionTime: how long one slide up takes, s. Default 1.
%
%      GifFile: "" (default: no file) or the GIF file to write.
%
%      FrameDelay: seconds each GIF frame is shown. Default FrameStep.
%
%      Visible: true to show the figure while drawing (default true when
%      FigNum is given). Tests use false: nothing appears on the screen.
%
%      FigNum: the figure to draw in; it is left open. If [] (default) or
%      -1, the engine draws in a hidden figure of its own and closes it at
%      the end (use with GifFile). -1 also skips input checks.
%
% OUTPUTS:
%
%      animationInfo: structure with
%          FrameTimes : F x 1 times drawn, s
%          FrameCount : F
%          ViewBottoms: F x 1 lower edge of the window, m (shows the slides)
%          LaneAlphas : F x K how visible each lane was, 0 (gone) to 1
%          LaneSpacing: the distance between lane centers used, m
%          GifFile    : the file written ("" if none)
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      testCase = fcn_VD_fillStandardTestCase('singleSine', FigNum=-1);
%      modelNames = ["kinematicBicycle" "st2dof" "dt7dof"];
%      for ith_model = 1:3
%          runs(ith_model) = fcn_VD_simulateModel(modelNames(ith_model), ...
%              testCase.SteeringInputsVsTime, testCase.VehicleParameters, 20, ...
%              DeltaT=testCase.DeltaT, TimeInterval=testCase.TimeInterval, FigNum=-1); %#ok<SAGROW>
%      end
%      fcn_VD_plotAnimateLanes(runs, GifFile=fullfile(tempdir,'ladder.gif'), FigNum=1);
%
%     See the script: script_test_fcn_VD_plotAnimateLanes
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotAnimateLanes
%   % * First write (W073): lanes stacked, uniform pan, slide up and
%   %   fade, traces, GIF frames from print -RGBImage (works in a hidden
%   %   figure and in matlab -batch).
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotAnimateLanes
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Sean's look: pan speed, how fast a lane slides and fades, labels
%   (W073 look, W070).
% - Video export (VideoWriter) beside the GIF, if wanted.

arguments
	laneRuns
	options.DrawFunctions = {}
	options.LaneNames = []
	options.LaneColors = []
	options.LaneSpacing = []
	options.LanesShown = 2
	options.ViewWidth = 40
	options.PanSpeed = []
	options.FrameStep = 0.1
	options.TransitionTime = 1
	options.GifFile = ""
	options.FrameDelay = []
	options.Visible = []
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

% One cell per lane, whatever form came in
if iscell(laneRuns)
	runs = laneRuns(:)';
elseif isstruct(laneRuns)
	runs = num2cell(laneRuns(:)');
else
	runs = {};
end
numberOfLanes = numel(runs);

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
	if numberOfLanes < 1
		error('fcn_VD_plotAnimateLanes:runs', 'laneRuns must be a structure array (or cell array of structures) with at least one run.');
	end
	for ith_lane = 1:numberOfLanes
		thisRun = runs{ith_lane};
		if ~isstruct(thisRun) || ~all(isfield(thisRun, {'Time','X','Y','Phi'}))
			error('fcn_VD_plotAnimateLanes:fields', 'Run %d must have the fields Time, X, Y and Phi.', ith_lane);
		end
		numberOfRows = numel(thisRun.Time);
		if numberOfRows < 2 || numel(thisRun.X)~=numberOfRows || numel(thisRun.Y)~=numberOfRows || numel(thisRun.Phi)~=numberOfRows
			error('fcn_VD_plotAnimateLanes:sizes', 'Run %d: Time, X, Y and Phi must have the same length, at least 2.', ith_lane);
		end
	end
	if ~isempty(options.DrawFunctions) && (~iscell(options.DrawFunctions) || numel(options.DrawFunctions)~=numberOfLanes)
		error('fcn_VD_plotAnimateLanes:drawFunctions', 'DrawFunctions must be {} or a cell array with one function handle per lane (%d).', numberOfLanes);
	end
	if ~isnumeric(options.LanesShown) || ~isscalar(options.LanesShown) || options.LanesShown < 1 || mod(options.LanesShown,1)~=0
		error('fcn_VD_plotAnimateLanes:lanesShown', 'LanesShown must be a whole number, 1 or more.');
	end
	if ~(options.ViewWidth > 0) || ~(options.FrameStep > 0) || ~(options.TransitionTime > 0)
		error('fcn_VD_plotAnimateLanes:notPositive', 'ViewWidth, FrameStep and TransitionTime must be more than 0.');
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
% The settings, with their defaults
laneNames = fcn_INTERNAL_laneNames(runs, options.LaneNames);
laneColors = options.LaneColors;
if isempty(laneColors)
	defaultColors = lines(max(numberOfLanes,1));
	laneColors = defaultColors(1:numberOfLanes,:);
end
laneSpacing = options.LaneSpacing;
if isempty(laneSpacing)
	widestSpread = max(cellfun(@(oneRun) max(oneRun.Y) - min(oneRun.Y), runs));
	laneSpacing = max(1.25*widestSpread, 4);
end
panSpeed = options.PanSpeed;
if isempty(panSpeed)
	panSpeed = mean(cellfun(@(oneRun) (oneRun.X(end) - oneRun.X(1))/(oneRun.Time(end) - oneRun.Time(1)), runs));
end
frameDelay = options.FrameDelay;
if isempty(frameDelay)
	frameDelay = options.FrameStep;
end
lanesShown = min(options.LanesShown, numberOfLanes);
flagOwnFigure = isempty(options.FigNum) || flag_max_speed;
flagVisible = options.Visible;
if isempty(flagVisible)
	flagVisible = ~flagOwnFigure;
end
gifFile = string(options.GifFile);

% The times to draw, and when the view slides up (evenly spaced, each
% centered on its moment)
startTime = min(cellfun(@(oneRun) oneRun.Time(1), runs));
endTime = max(cellfun(@(oneRun) oneRun.Time(end), runs));
frameTimes = (startTime:options.FrameStep:endTime)';
numberOfFrames = numel(frameTimes);
numberOfSlides = numberOfLanes - lanesShown;
slideCenters = startTime + (1:numberOfSlides)'*(endTime - startTime)/(numberOfSlides + 1);
slideStarts = slideCenters - options.TransitionTime/2;
xStart = min(cellfun(@(oneRun) oneRun.X(1), runs));

% The figure, hidden unless asked for
if flagOwnFigure
	figHandle = figure('Visible', 'off', 'Name', 'fcn_VD_plotAnimateLanes');
else
	% figure(FigNum) would show a hidden figure, so find it first
	figHandle = findall(groot, 'Type', 'figure', 'Number', options.FigNum);
	if isempty(figHandle)
		% figure(FigNum) takes no settings, so it is made under a default
		% of hidden (when asked for), and the default is put back at once
		oldDefault = get(groot, 'DefaultFigureVisible');
		set(groot, 'DefaultFigureVisible', fcn_INTERNAL_onOff(flagVisible));
		figHandle = figure(options.FigNum);
		set(groot, 'DefaultFigureVisible', oldDefault);
	else
		figHandle = figHandle(1);
		set(figHandle, 'Visible', fcn_INTERNAL_onOff(flagVisible));
	end
	clf(figHandle);
end
set(figHandle, 'Color', [1 1 1]);
axesHandle = axes(figHandle);
hold(axesHandle, 'on');
set(axesHandle, 'YTick', [], 'Box', 'on');
xlabel(axesHandle, 'X [m]');

% Each lane: a center line, a trace, a name, and its vehicle. A run's
% sideways spread is centered in its lane: its Y is moved by the lane's
% offset less the middle of the run's own Y range (the dotted line marks
% the run's Y = 0).
laneCenters = (0:numberOfLanes-1)'*laneSpacing;
laneOffsets = laneCenters - cellfun(@(oneRun) (max(oneRun.Y) + min(oneRun.Y))/2, runs(:));
laneObjects = cell(numberOfLanes,1);
for ith_lane = 1:numberOfLanes
	thisRun = runs{ith_lane};
	centerLine = plot(axesHandle, [min(thisRun.X)-options.ViewWidth max(thisRun.X)+options.ViewWidth], ...
		laneOffsets(ith_lane)*[1 1], ':', 'Color', [0.7 0.7 0.7]);
	traceLine = plot(axesHandle, thisRun.X(1), thisRun.Y(1) + laneOffsets(ith_lane), '-', ...
		'Color', laneColors(ith_lane,:), 'LineWidth', 1.5);
	nameText = text(axesHandle, xStart, laneCenters(ith_lane) + 0.45*laneSpacing, laneNames(ith_lane), ...
		'Color', laneColors(ith_lane,:), 'FontWeight', 'bold', 'Interpreter', 'none', 'VerticalAlignment', 'top', ...
		'Clipping', 'on');   % a name sliding out of the window is cut at its edge
	pose = [thisRun.X(1) thisRun.Y(1)+laneOffsets(ith_lane) thisRun.Phi(1)];
	if isempty(options.DrawFunctions)
		vehicleHandles = fcn_INTERNAL_drawDot(axesHandle, pose, [], laneColors(ith_lane,:));
	else
		vehicleHandles = options.DrawFunctions{ith_lane}(axesHandle, pose, [], laneColors(ith_lane,:));
	end
	allHandles = [centerLine; traceLine; nameText; vehicleHandles(:)];
	laneObjects{ith_lane} = struct('Trace', traceLine, 'Name', nameText, 'Vehicle', vehicleHandles, ...
		'AllHandles', allHandles, 'BaseColors', {fcn_INTERNAL_baseColors(allHandles)});
end

% Draw each frame
viewBottoms = zeros(numberOfFrames,1);
laneAlphas = zeros(numberOfFrames, numberOfLanes);
for ith_frame = 1:numberOfFrames
	frameTime = frameTimes(ith_frame);

	% The camera: X pans at a uniform speed, keeping a vehicle at that
	% speed two thirds of the way across, so its trace shows behind it;
	% the view slides up one lane per slide
	xCenter = xStart + panSpeed*(frameTime - startTime) - options.ViewWidth/6;
	slideAmount = sum(min(max((frameTime - slideStarts)/options.TransitionTime, 0), 1));
	viewBottom = -laneSpacing/2 + slideAmount*laneSpacing;
	viewTop = viewBottom + lanesShown*laneSpacing;
	set(axesHandle, 'XLim', xCenter + [-0.5 0.5]*options.ViewWidth, 'YLim', [viewBottom viewTop]);
	viewBottoms(ith_frame) = viewBottom;

	for ith_lane = 1:numberOfLanes
		thisRun = runs{ith_lane};
		thisLane = laneObjects{ith_lane};
		% Where this run is now (held at its end if it stopped early)
		sampleTime = min(max(frameTime, thisRun.Time(1)), thisRun.Time(end));
		pose = [interp1(thisRun.Time, thisRun.X, sampleTime), ...
			interp1(thisRun.Time, thisRun.Y, sampleTime) + laneOffsets(ith_lane), ...
			interp1(thisRun.Time, thisRun.Phi, sampleTime)];
		rowsSoFar = thisRun.Time <= sampleTime;
		set(thisLane.Trace, 'XData', [thisRun.X(rowsSoFar); pose(1)], ...
			'YData', [thisRun.Y(rowsSoFar) + laneOffsets(ith_lane); pose(2)]);
		set(thisLane.Name, 'Position', [xCenter - 0.48*options.ViewWidth, laneCenters(ith_lane) + 0.45*laneSpacing, 0]);
		if isempty(options.DrawFunctions)
			fcn_INTERNAL_drawDot(axesHandle, pose, thisLane.Vehicle, laneColors(ith_lane,:));
		else
			options.DrawFunctions{ith_lane}(axesHandle, pose, thisLane.Vehicle, laneColors(ith_lane,:));
		end

		% How much of this lane's band is inside the window: its fade
		bandBottom = laneCenters(ith_lane) - laneSpacing/2;
		overlap = min(bandBottom + laneSpacing, viewTop) - max(bandBottom, viewBottom);
		laneAlpha = min(max(overlap/laneSpacing, 0), 1);
		laneAlphas(ith_frame, ith_lane) = laneAlpha;
		fcn_INTERNAL_fade(thisLane.AllHandles, thisLane.BaseColors, laneAlpha);
	end

	% One GIF frame
	if strlength(gifFile) > 0
		frameImage = print(figHandle, '-RGBImage', '-r0');
		[indexedImage, colorMap] = rgb2ind(frameImage, 256, 'nodither');
		if ith_frame == 1
			imwrite(indexedImage, colorMap, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', frameDelay);
		else
			imwrite(indexedImage, colorMap, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', frameDelay);
		end
	elseif flagVisible
		drawnow;
	end
end

animationInfo = struct('FrameTimes', frameTimes, 'FrameCount', numberOfFrames, ...
	'ViewBottoms', viewBottoms, 'LaneAlphas', laneAlphas, 'LaneSpacing', laneSpacing, 'GifFile', gifFile);

if flagOwnFigure
	close(figHandle);
end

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
% Nothing more is plotted here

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

%% fcn_INTERNAL_laneNames
function laneNames = fcn_INTERNAL_laneNames(runs, givenNames)
% The names shown at each lane: given, or each run's Model, or "lane k"
numberOfLanes = numel(runs);
if ~isempty(givenNames)
	laneNames = string(givenNames(:));
	return;
end
laneNames = strings(numberOfLanes,1);
for ith_lane = 1:numberOfLanes
	if isfield(runs{ith_lane}, 'Model')
		laneNames(ith_lane) = string(runs{ith_lane}.Model);
	else
		laneNames(ith_lane) = sprintf("lane %d", ith_lane);
	end
end
end % Ends fcn_INTERNAL_laneNames

%% fcn_INTERNAL_drawDot
function handles = fcn_INTERNAL_drawDot(axesHandle, pose, handles, laneColor)
% The plain drawing: a dot at the position and a 3 m line along the heading
headingEnd = pose(1:2) + 3*[cos(pose(3)) sin(pose(3))];
if isempty(handles)
	handles = [ ...
		plot(axesHandle, pose(1), pose(2), 'o', 'MarkerSize', 8, 'Color', laneColor, 'MarkerFaceColor', laneColor); ...
		plot(axesHandle, [pose(1) headingEnd(1)], [pose(2) headingEnd(2)], '-', 'Color', laneColor, 'LineWidth', 2)];
else
	set(handles(1), 'XData', pose(1), 'YData', pose(2));
	set(handles(2), 'XData', [pose(1) headingEnd(1)], 'YData', [pose(2) headingEnd(2)]);
end
end % Ends fcn_INTERNAL_drawDot

%% fcn_INTERNAL_baseColors
function baseColors = fcn_INTERNAL_baseColors(handles)
% Each handle's own colors at full strength, so fading can blend from them
colorProperties = {'Color','MarkerFaceColor','MarkerEdgeColor','FaceColor','EdgeColor'};
baseColors = cell(numel(handles),1);
for ith_handle = 1:numel(handles)
	thisColors = struct();
	for ith_property = 1:numel(colorProperties)
		propertyName = colorProperties{ith_property};
		if isprop(handles(ith_handle), propertyName)
			value = get(handles(ith_handle), propertyName);
			if isnumeric(value) && numel(value)==3
				thisColors.(propertyName) = value(:)';
			end
		end
	end
	baseColors{ith_handle} = thisColors;
end
end % Ends fcn_INTERNAL_baseColors

%% fcn_INTERNAL_fade
function fcn_INTERNAL_fade(handles, baseColors, laneAlpha)
% Fade toward the white background: alpha 1 is full color, 0 is white
for ith_handle = 1:numel(handles)
	thisColors = baseColors{ith_handle};
	propertyNames = fieldnames(thisColors);
	for ith_property = 1:numel(propertyNames)
		propertyName = propertyNames{ith_property};
		set(handles(ith_handle), propertyName, laneAlpha*thisColors.(propertyName) + (1 - laneAlpha)*[1 1 1]);
	end
end
end % Ends fcn_INTERNAL_fade

%% fcn_INTERNAL_onOff
function word = fcn_INTERNAL_onOff(flag)
% MATLAB's 'on'/'off' for a true/false
if flag
	word = 'on';
else
	word = 'off';
end
end % Ends fcn_INTERNAL_onOff
