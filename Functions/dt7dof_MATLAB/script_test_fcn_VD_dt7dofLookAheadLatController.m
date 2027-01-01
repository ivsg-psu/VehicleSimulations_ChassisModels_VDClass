% script_test_fcn_VD_dt7dofLookAheadLatController.m
% tests fcn_VD_dt7dofLookAheadLatController.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_lookAheadLatController
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_lookAheadLatController
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_lookAheadLatController
%   % * Real cases (VDClass W001): first call gives 0, then a lag
%   %   (half old, half new), on the path no steering, target to the left
%   %   steers left, 30 deg limit, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * Renamed from script_test_fcn_VD_lookAheadLatController (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * The controller has no lag and no memory any more (W146): the first
%   %   call gives the full angle, and repeated calls give the same one
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * TEST 20006: the controller's own steering limit (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofLookAheadLatController
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style controller structure (steering_Pgain, look_ahead_distance),
%   built by hand here (W006, W017). No FigNum: FAST cases wait for W007.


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

%% DEMO case: the path is 1 m to the left: steer left
figNum = 10001;
titleString = sprintf('DEMO case: steer toward the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 0.05, 'look_ahead_distance', 10);
pose = [0; 0; 0];                      % at the origin, heading along +X
targetPose = [10; 1; 0];               % path point 10 m ahead, 1 m left
steeringAngle = fcn_VD_dt7dofLookAheadLatController(pose, targetPose, controller);

% Check variable types and sizes: [FL; RL; RR; FR] (README C5)
assert(isnumeric(steeringAngle));
assert(isequal(size(steeringAngle), [4 1]));

% Check variable values: the gain times the 1 m offset, at the first call
desiredAngle = 0.05*1;
assert(max(abs(steeringAngle - [desiredAngle; 0; 0; desiredAngle])) < 1E-15);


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

%% TEST case: on the path, along a tilted road: no steering
figNum = 20001;
titleString = sprintf('TEST case: on the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 0.05, 'look_ahead_distance', 10);
heading = 0.7;
pose = [3; 4; heading];
targetPose = [3 + 10*cos(heading); 4 + 10*sin(heading); heading];
steeringAngle = fcn_VD_dt7dofLookAheadLatController(pose, targetPose, controller);
assert(max(abs(steeringAngle)) < 1E-14);

%% TEST case: path to the right: steer right (negative)
figNum = 20002;
titleString = sprintf('TEST case: steer right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 0.05, 'look_ahead_distance', 10);
steeringAngle = fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; -2; 0], controller);
assert(steeringAngle(1) < 0 && steeringAngle(1)==steeringAngle(4));   % FL and FR
assert(isequal(steeringAngle(2:3), [0; 0]));                             % RL and RR

%% TEST case: the steering limit is 30 degrees
figNum = 20003;
titleString = sprintf('TEST case: steering limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 5, 'look_ahead_distance', 10);
steeringAngle = fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; 5; 0], controller);
assert(isequal(steeringAngle, [pi/6; 0; 0; pi/6]));   % [FL; RL; RR; FR]

%% TEST case: the controller's own steering limit
figNum = 20006;
fprintf(1,'Figure %.0f: TEST case: own steering limit\n',figNum);
limitedController = struct('look_ahead_distance', 20, 'steering_Pgain', 0.1, 'MaxSteeringAngle', 0.05);
limitedAngle = fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [20; 100; 0], limitedController);
assert(isequal(limitedAngle, [0.05; 0; 0; 0.05]));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 0.05, 'look_ahead_distance', 10);
badCalls = { ...
	@() fcn_VD_dt7dofLookAheadLatController([0; 0], [10; 1; 0], controller); ...
	@() fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; 1], controller); ...
	@() fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; 1; 0])};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: no memory: earlier calls do not change the answer (W146)
figNum = 20005;
titleString = sprintf('TEST case: no memory');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('steering_Pgain', 0.05, 'look_ahead_distance', 10);
firstAnswer = fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; 1; 0], controller);
fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; -5; 0], controller);   % a very different call in between
assert(isequal(fcn_VD_dt7dofLookAheadLatController([0; 0; 0], [10; 1; 0], controller), firstAnswer));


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
	fcn_VD_dt7dofLookAheadLatController([0; 0], [10; 1; 0], struct('steering_Pgain', 0.05, 'look_ahead_distance', 10));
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
