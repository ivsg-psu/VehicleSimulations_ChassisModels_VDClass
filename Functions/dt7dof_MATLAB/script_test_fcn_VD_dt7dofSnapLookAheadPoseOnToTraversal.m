% script_test_fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal.m
% tests fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_snapLookAheadPoseOnToTraversal
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_snapLookAheadPoseOnToTraversal
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_snapLookAheadPoseOnToTraversal
%   % * Real cases (VDClass W001): off a straight road the look-ahead
%   %   point snaps back onto it, on a 45 deg road it stays on the road,
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Renamed from script_test_fcn_VD_snapLookAheadPoseOnToTraversal (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The function calls fcn_Path_snapPointOntoNearestTraversal, which is in
%   PathClass's DEPRECATED folder and prints a deprecation warning. Its
%   replacement, fcn_Path_snapPointOntoNearestPath, takes an Nx2 path
%   instead of a traversal structure. The newer fcn_VD_pathLateralOffset
%   does this job for the VDClass controllers.
% - OLD-style controller structure (look_ahead_distance), built by hand
%   here (W006, W017). No FigNum: FAST cases wait for W007.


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

%% DEMO case: 2 m left of a straight road: the look-ahead point snaps onto it
figNum = 10001;
titleString = sprintf('DEMO case: snap onto a straight road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stations = (0:1:100)';
traversal = struct('X', stations, 'Y', 0*stations, 'Yaw', 0*stations, 'Station', stations);
controller = struct('look_ahead_distance', 5);
targetPose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal([10; 2; 0], traversal, controller);

% Check variable types and sizes: [X; Y; yaw]
assert(isnumeric(targetPose));
assert(isequal(size(targetPose), [3 1]));

% Check variable values: 5 m ahead of (10, 2) is (15, 2); nearest road point (15, 0)
assert(max(abs(targetPose - [15; 0; 0])) < 1E-12);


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

%% TEST case: on a 45 deg road, heading along it: the point stays on the road
figNum = 20001;
titleString = sprintf('TEST case: on a 45 deg road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stations = (0:1:100)';
traversal = struct('X', stations*cos(pi/4), 'Y', stations*sin(pi/4), 'Yaw', pi/4 + 0*stations, 'Station', stations);
controller = struct('look_ahead_distance', 10);
pose = [20*cos(pi/4); 20*sin(pi/4); pi/4];
targetPose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose, traversal, controller);
assert(max(abs(targetPose - [30*cos(pi/4); 30*sin(pi/4); pi/4])) < 1E-9);

%% TEST case: heading across the road: the point lands beside the car
figNum = 20002;
titleString = sprintf('TEST case: heading across the road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stations = (0:1:100)';
traversal = struct('X', stations, 'Y', 0*stations, 'Yaw', 0*stations, 'Station', stations);
controller = struct('look_ahead_distance', 5);
targetPose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal([40; -3; pi/2], traversal, controller);
assert(max(abs(targetPose - [40; 0; 0])) < 1E-12);   % look-ahead point (40, 2) snaps to (40, 0)

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stations = (0:1:100)';
traversal = struct('X', stations, 'Y', 0*stations, 'Yaw', 0*stations, 'Station', stations);
controller = struct('look_ahead_distance', 5);
badCalls = { ...
	@() fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal([10; 2], traversal, controller); ...
	@() fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal([10; 2; 0], traversal)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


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

% (none: the function has no FigNum yet; see TO-DO)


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
	% A two-element pose errors
	fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal([10; 2], struct('X', (0:100)', 'Y', zeros(101,1), 'Yaw', zeros(101,1)), ...
		struct('look_ahead_distance', 5));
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
