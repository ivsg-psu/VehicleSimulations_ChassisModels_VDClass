% script_test_fcn_VD_dt7dofVelocityController.m
% tests fcn_VD_dt7dofVelocityController.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_velocityController
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_velocityController
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_velocityController
%   % * Real cases (VDClass W001): rear-wheel torque by hand, at target
%   %   speed no torque, drive limit 200 N-m, brake limit -400 N-m, bad
%   %   inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofVelocityController
%   % * Renamed from script_test_fcn_VD_velocityController (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofVelocityController
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofVelocityController
%   % * TEST 20004: the controller's own torque limits (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofVelocityController
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style controller structure (velocity_Pgain), built by hand here
%   (W006, W017). The torque limits are fixed in the code; they could be
%   parameters. No FigNum: FAST cases wait for W007.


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

%% DEMO case: a little below the target speed: rear-wheel drive torque
figNum = 10001;
titleString = sprintf('DEMO case: rear-wheel drive torque');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('velocity_Pgain', 50);
wheelTorque = fcn_VD_dt7dofVelocityController(19, 20, controller);

% Check variable types and sizes: [FL; FR; RL; RR]
assert(isnumeric(wheelTorque));
assert(isequal(size(wheelTorque), [4 1]));

% Check variable values: only the rear wheels drive, Kp*(target - speed)
assert(isequal(wheelTorque, [0; 50; 50; 0]));   % rear wheels: [FL RL RR FR] (README C5)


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

%% TEST case: at the target speed: no torque
figNum = 20001;
titleString = sprintf('TEST case: at target speed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_dt7dofVelocityController(20, 20, struct('velocity_Pgain', 50)), zeros(4,1)));

%% TEST case: torque limits: drive 200 N-m, brake -400 N-m
figNum = 20002;
titleString = sprintf('TEST case: torque limits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('velocity_Pgain', 50);
assert(isequal(fcn_VD_dt7dofVelocityController(0, 30, controller), [0; 200; 200; 0]));
assert(isequal(fcn_VD_dt7dofVelocityController(30, 0, controller), [0; -400; -400; 0]));
assert(isequal(fcn_VD_dt7dofVelocityController(22, 20, controller), [0; -100; -100; 0]));   % inside the limits

%% TEST case: the controller's own torque limits
figNum = 20004;
fprintf(1,'Figure %.0f: TEST case: own torque limits\n',figNum);
controller = struct('velocity_Pgain', 50, 'MaxDriveTorque', 80, 'MaxBrakeTorque', 120);
assert(isequal(fcn_VD_dt7dofVelocityController(0, 30, controller), [0; 80; 80; 0]));
assert(isequal(fcn_VD_dt7dofVelocityController(30, 0, controller), [0; -120; -120; 0]));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controller = struct('velocity_Pgain', 50);
badCalls = { ...
	@() fcn_VD_dt7dofVelocityController(-1, 20, controller); ...
	@() fcn_VD_dt7dofVelocityController(20, -1, controller); ...
	@() fcn_VD_dt7dofVelocityController(20, 20)};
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
	% A negative speed errors
	fcn_VD_dt7dofVelocityController(-1, 20, struct('velocity_Pgain', 50));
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
