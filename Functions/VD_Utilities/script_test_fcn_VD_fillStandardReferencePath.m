% script_test_fcn_VD_fillStandardReferencePath.m
% tests fcn_VD_fillStandardReferencePath.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_fillStandardReferencePath
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * First write (W019, D006, D007). Each section makes its own
%   %   inputs, so it passes when run alone.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * The eased corner (D037): DEMO 10004, TEST 20006 (shape, tightest
%   %   radius, curvature growing steadily), TEST 20007 (easement as long
%   %   as allowed: all spiral), fail condition for a too-long easement;
%   %   TEST 20001 now lists three paths.

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the standard lane change
figNum = 10001;
titleString = sprintf('DEMO case: the standard lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=figNum);

% Check variable types
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));

% Check variable sizes
assert(size(referencePath,2)==2);
assert(size(referencePath,1)>=2);

% Check variable values: one 12 ft lane to the left, about 160 m long
assert(isequal(referencePath(1,:), [0 0]));
assert(abs(referencePath(end,2) - 3.6576) < 1E-9);
assert(abs(pathInfo.PathLength - 160) < 0.01);
assert(pathInfo.U==20);
assert(pathInfo.LaneChangeLength==60);
assert(pathInfo.SteeringAmplitudeDegrees > 0 && pathInfo.SteeringAmplitudeDegrees < 5);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the standard intersection corner
figNum = 10002;
titleString = sprintf('DEMO case: the standard intersection corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=figNum);

% Check variable types
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));

% Check variable sizes
assert(size(referencePath,2)==2);

% Check variable values: ends 50 m below the arc's end, R=7 to the right
assert(isequal(referencePath(1,:), [0 0]));
assert(max(abs(referencePath(end,:) - [57 -57])) < 1E-12);
assert(pathInfo.CornerRadius==7);
assert(pathInfo.U==6);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: lane changes of 30, 50 and 60 m on one plot
figNum = 10003;
titleString = sprintf('DEMO case: lane changes of 30, 50 and 60 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

for changeLength = [30 50 60]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=changeLength, FigNum=figNum);
	assert(abs(referencePath(end,2) - 3.6576) < 1E-9);
	assert(abs(pathInfo.PathLength - (100 + changeLength)) < 0.01);
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the eased corner, next to the plain one
figNum = 10004;
titleString = sprintf('DEMO case: the eased intersection corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=figNum);
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));
assert(size(referencePath,2)==2);

% Check variable values
assert(isequal(referencePath(1,:), [0 0]));
assert(pathInfo.CornerRadius==7);
assert(pathInfo.EasementLength==7);
assert(pathInfo.U==6);
assert(isnan(pathInfo.LaneChangeLength));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the list of path names
figNum = 20001;
titleString = sprintf('TEST case: the list of path names');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange');
assert(isequal(allPathNames, {'laneChange','intersectionCorner','intersectionCornerEased'}));

%% TEST case: every path has no gap over the spacing and no repeated point
figNum = 20002;
titleString = sprintf('TEST case: point spacing, no repeats');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange');
for ith_path = 1:numel(allPathNames)
	for pointSpacing = [0.25 1]
		referencePath = fcn_VD_fillStandardReferencePath(allPathNames{ith_path}, PointSpacing=pointSpacing);
		gaps = sqrt(sum(diff(referencePath).^2, 2));
		assert(all(gaps > 1E-9));
		assert(all(gaps <= pointSpacing + 1E-9));
	end
end

%% TEST case: lane change shape (one 12 ft lane, flat before and after, smooth)
figNum = 20003;
titleString = sprintf('TEST case: lane change shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for changeLength = [30 50 60]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=changeLength);
	X = referencePath(:,1);
	Y = referencePath(:,2);
	assert(abs(pathInfo.LaneWidth - 3.6576) < 1E-12);

	% Straight and flat before the change
	assert(all(Y(X<=50)==0));
	% Straight in the new lane after it: the heading comes back to zero by
	% itself, so the exit stays within 1 mm of one lane over its 50 m
	exitPart = X >= 50 + changeLength + 1;
	assert(max(abs(Y(exitPart) - 3.6576)) < 1E-3);
	% Always moving forward, never shifting back to the right
	assert(all(diff(X) > 0));
	assert(all(diff(Y) >= -1E-12));
	% Half a lane is reached at the middle of the change, plus half a
	% step (0.25/2 m): the solver holds each steering value over its step,
	% which delays the whole change by half a step (measured 2026-12-03)
	distanceDriven = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
	inChange = find(diff(Y) > 1E-12) + 1;
	halfLaneDistance = interp1(Y(inChange), distanceDriven(inChange), 3.6576/2);
	assert(abs(halfLaneDistance - (50 + changeLength/2 + 0.25/2)) < 1E-3);
	% Smooth: the heading changes by only a little from one gap to the next
	headings = atan2(diff(Y), diff(X));
	assert(max(abs(diff(headings))) < 0.01);
	% Curvature starts at zero: the FIRST heading change of the lane
	% change is much smaller than the largest one (no sudden jump; a
	% cosine-shaped Y would start at its largest curvature)
	headingChanges = abs(diff(headings));
	iFirstChange = find(headingChanges > 0, 1, 'first');
	assert(headingChanges(iFirstChange) < 0.05*max(headingChanges));
end

%% TEST case: corner shape (on the circle, right turn, correct length)
figNum = 20004;
titleString = sprintf('TEST case: corner shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for cornerRadius = [7 10]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCorner', CornerRadius=cornerRadius);
	X = referencePath(:,1);
	Y = referencePath(:,2);

	% Points of the arc are exactly one radius from the center
	arcCenter = [50, -cornerRadius];
	onArc = X>=50 & Y<=0 & Y>=-cornerRadius;
	distances = sqrt(sum((referencePath(onArc,:) - arcCenter).^2, 2));
	assert(max(abs(distances - cornerRadius)) < 1E-9);

	% Ends after a 50 m exit straight, heading -Y (a right turn)
	assert(max(abs(referencePath(end,:) - [50+cornerRadius, -cornerRadius-50])) < 1E-12);
	assert(all(abs(X(Y < -cornerRadius) - (50+cornerRadius)) < 1E-12));

	% Length: two straights plus a quarter circle (chords are a bit shorter)
	trueLength = 100 + pi/2*cornerRadius;
	assert(pathInfo.PathLength <= trueLength + 1E-9);
	assert(pathInfo.PathLength >  trueLength - 0.01);
	assert(pathInfo.CornerRadius==cornerRadius);
	assert(isnan(pathInfo.LaneChangeLength));
end

%% TEST case: options that do not apply are ignored
figNum = 20005;
titleString = sprintf('TEST case: options that do not apply are ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pathDefault = fcn_VD_fillStandardReferencePath('laneChange');
pathWithRadius = fcn_VD_fillStandardReferencePath('laneChange', CornerRadius=20);
assert(isequal(pathDefault, pathWithRadius));

pathDefault = fcn_VD_fillStandardReferencePath('intersectionCorner');
pathWithLength = fcn_VD_fillStandardReferencePath('intersectionCorner', LaneChangeLength=30);
assert(isequal(pathDefault, pathWithLength));
pathWithEasement = fcn_VD_fillStandardReferencePath('intersectionCorner', EasementLength=3);
assert(isequal(pathDefault, pathWithEasement));

%% TEST case: eased corner shape (right turn, tightest radius, steady curvature)
figNum = 20006;
titleString = sprintf('TEST case: eased corner shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for cornerRadius = [7 10]
	for easementLength = [3 7]
		[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', ...
			CornerRadius=cornerRadius, EasementLength=easementLength);
		X = referencePath(:,1);
		Y = referencePath(:,2);
		gaps = sqrt(sum(diff(referencePath).^2, 2));

		% Straight and flat approach
		assert(all(Y(X<=50)==0));
		% Heading +X at the start, -Y at the end: a 90-degree right turn
		headings = unwrap(atan2(diff(Y), diff(X)));
		assert(abs(headings(1)) < 1E-12);
		assert(abs(headings(end) + pi/2) < 1E-9);
		% Exit straight: 50 m along -Y at one X
		exitPart = Y <= Y(end) + 50 + 1E-9;
		assert(max(abs(X(exitPart) - X(end))) < 1E-9);

		% Curvature from one gap to the next (heading change / distance)
		curvatures = -diff(headings) ./ ((gaps(1:end-1) + gaps(2:end))/2);
		% Never tighter than CornerRadius (within 1%), and reaching it
		assert(max(curvatures) <= 1.01/cornerRadius);
		assert(max(curvatures) >= 0.99/cornerRadius);
		assert(all(curvatures >= -1E-9));
		% Grows steadily: no jump bigger than the spiral's own slope allows
		curvatureSlope = (1/cornerRadius)/easementLength;   % 1/m per m
		assert(max(abs(diff(curvatures))) <= 2*curvatureSlope*max(gaps) + 1E-9);

		% Length: two straights, two spirals and the arc (chords a bit shorter)
		trueLength = 100 + pi/2*cornerRadius + easementLength;
		assert(pathInfo.PathLength <= trueLength + 1E-9);
		assert(pathInfo.PathLength >  trueLength - 0.01);
		assert(pathInfo.EasementLength==easementLength);
	end
end

% The plain corner, by contrast, jumps to full curvature in one gap
referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner');
headings = unwrap(atan2(diff(referencePath(:,2)), diff(referencePath(:,1))));
headingChanges = abs(diff(headings));
iFirstChange = find(headingChanges > 1E-12, 1, 'first');
assert(headingChanges(iFirstChange) > 0.3*max(headingChanges));

%% TEST case: an easement as long as allowed makes an all-spiral bend
figNum = 20007;
titleString = sprintf('TEST case: all-spiral eased corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', EasementLength=pi/2*7);
headings = unwrap(atan2(diff(referencePath(:,2)), diff(referencePath(:,1))));
assert(abs(headings(end) + pi/2) < 1E-9);
assert(abs(pathInfo.PathLength - (100 + pi*7)) < 0.01);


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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=[]);
assert(isnumeric(referencePath));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
assert(isnumeric(referencePath));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=[]);
end
slowMethod = toc;

% Do calculation with fast mode
tic;
for ith_test = 1:Niterations
	referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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

% close all;

%% BUG

%% Fail conditions
if 1==0
	% An unknown path name errors
	fcn_VD_fillStandardReferencePath('notAPath');

	% A radius that is not positive errors
	fcn_VD_fillStandardReferencePath('intersectionCorner', CornerRadius=0);

	% An easement longer than pi/2*CornerRadius errors (no room for it)
	fcn_VD_fillStandardReferencePath('intersectionCornerEased', EasementLength=20);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
