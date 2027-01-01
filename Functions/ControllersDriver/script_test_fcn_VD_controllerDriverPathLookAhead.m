% script_test_fcn_VD_controllerDriverPathLookAhead.m
% tests fcn_VD_controllerDriverPathLookAhead.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_steeringLookAheadController
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_steeringLookAheadController
%   % * First write, as a placeholder (W038)
%   % * Real cases (W028), with the README C2 conventions (W059)
%   % * Each section sets its own controller and path, so it passes
%   %   when run alone (fcn_DebugTools_testRepoForRelease runs
%   %   sections one at a time). VDCore W065.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathLookAhead
%   % * Renamed from script_test_fcn_VD_steeringLookAheadController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathLookAhead
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPathLookAhead
%   % * The heading error is path minus vehicle (README C2, W130)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: vehicle 1 m left of a straight path steers right
figNum = 10001;
titleString = sprintf('DEMO case: vehicle 1 m left of a straight path steers right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

vehicleState = struct('X',0,'Y',1,'Phi',0);
referencePath = [-10 0; 100 0];
controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);

[steeringAngle, lateralOffset, lookAheadPoint, headingError] = ...
	fcn_VD_controllerDriverPathLookAhead(vehicleState, referencePath, controllerParameters, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(steeringAngle));
assert(isnumeric(lateralOffset));
assert(isnumeric(lookAheadPoint));
assert(isnumeric(headingError));

% Check variable sizes
assert(isequal(size(steeringAngle),[1 1]));
assert(isequal(size(lateralOffset),[1 1]));
assert(isequal(size(lookAheadPoint),[1 2]));
assert(isequal(size(headingError),[1 1]));

% Check variable values
assert(max(abs(lookAheadPoint - [10 1])) < 1E-12);
assert(abs(lateralOffset - 1) < 1E-12);        % left of the path: positive
assert(abs(steeringAngle + 0.02) < 1E-12);     % so steer right: negative
assert(abs(headingError) < 1E-12);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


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
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

% Each section below sets its own controller and path (the same ones),
% so it also runs on its own.

%% TEST case: on the path and aligned, no steering
figNum = 20001;
titleString = sprintf('TEST case: on the path, no steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
steeringAngle = fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',0,'Phi',0), referencePath, controllerParameters);
assert(abs(steeringAngle) < 1E-12);

%% TEST case: right of the path steers left (positive, ISO)
figNum = 20002;
titleString = sprintf('TEST case: right of the path steers left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
[steeringAngle, lateralOffset] =fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',-2,'Phi',0), referencePath, controllerParameters);
assert(abs(lateralOffset + 2) < 1E-12);
assert(abs(steeringAngle - 0.04) < 1E-12);

%% TEST case: the steering limit holds
figNum = 20003;
titleString = sprintf('TEST case: the steering limit holds');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
steeringAngle = fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',-100,'Phi',0), referencePath, controllerParameters);
assert(abs(steeringAngle - pi/6) < 1E-12);
steeringAngle = fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',100,'Phi',0), referencePath, controllerParameters);
assert(abs(steeringAngle + pi/6) < 1E-12);

%% TEST case: the look-ahead point follows the heading
figNum = 20004;
titleString = sprintf('TEST case: look-ahead point follows the heading');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];

% Heading 0.1 rad to the left: the look-ahead point is 10*sin(0.1) left
[~, lateralOffset, lookAheadPoint, headingError] = ...
	fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',0,'Phi',0.1), referencePath, controllerParameters);
assert(max(abs(lookAheadPoint - 10*[cos(0.1) sin(0.1)])) < 1E-12);
assert(abs(lateralOffset - 10*sin(0.1)) < 1E-12);
assert(abs(headingError + 0.1) < 1E-12);

% Zero look-ahead distance: the CG itself
controllerParametersZero = controllerParameters;
controllerParametersZero.LookAheadDistance = 0;
[~, lateralOffset, lookAheadPoint] = ...
	fcn_VD_controllerDriverPathLookAhead(struct('X',3,'Y',0.5,'Phi',0.1), referencePath, controllerParametersZero);
assert(max(abs(lookAheadPoint - [3 0.5])) < 1E-12);
assert(abs(lateralOffset - 0.5) < 1E-12);

%% TEST case: heading error is wrapped to [-pi, pi)
figNum = 20005;
titleString = sprintf('TEST case: heading error is wrapped');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);

% Path heading pi (driving toward -X); vehicle heading -pi+0.1, which is
% 0.1 rad to the left of the path direction: the heading error (path minus
% vehicle, README C2) is -0.1
[~, ~, ~, headingError] = fcn_VD_controllerDriverPathLookAhead( ...
	struct('X',0,'Y',0,'Phi',-pi+0.1), [100 0; -10 0], controllerParameters);
assert(abs(headingError + 0.1) < 1E-12);

%% TEST case: extra fields in the vehicle state are ignored
figNum = 20006;
titleString = sprintf('TEST case: extra fields are ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
vehicleState = fcn_VD_st2dofStatesToStruct([0.3 0.1 0 1 0], 20);
steeringAngle = fcn_VD_controllerDriverPathLookAhead(vehicleState, referencePath, controllerParameters);
assert(abs(steeringAngle + 0.02) < 1E-12);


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

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
steeringAngle = fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',1,'Phi',0), referencePath, controllerParameters, FigNum=[]);
assert(abs(steeringAngle + 0.02) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
referencePath = [-10 0; 100 0];
steeringAngle = fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',1,'Phi',0), referencePath, controllerParameters, FigNum=-1);
assert(abs(steeringAngle + 0.02) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	% A missing field in the vehicle state
	fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',0), [0 0; 1 0], ...
		struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6));

	% A negative look-ahead distance
	fcn_VD_controllerDriverPathLookAhead(struct('X',0,'Y',0,'Phi',0), [0 0; 1 0], ...
		struct('LookAheadDistance',-1,'SteeringGain',0.02,'MaxSteeringAngle',pi/6));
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
