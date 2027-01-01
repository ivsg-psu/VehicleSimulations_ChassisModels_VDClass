% script_test_fcn_VD_dt7dofModel.m
% tests fcn_VD_dt7dofModel.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofModel
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * Real cases (VDClass W001): the built-in steering input is one sine
%   %   period then zero, and the model gives the same answer as
%   %   fcn_VD_dt7dofModelForController with that steering; bad inputs.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * previous_acceleration is given in every case but the old-way one;
%   %   TEST 20005: no memory between calls (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * Comments name the shared wheel and brush-tire functions (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - Same GLOBAL and PERSISTENT memory as fcn_VD_dt7dofModelForController
%   (see its test script); each case resets it first.
% - OLD-style vehicle and road structures, built by hand here (W006,
%   W017). No FigNum: FAST cases wait for W007.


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

%% DEMO case: a quarter of the way through the sine steer
figNum = 10001;
titleString = sprintf('DEMO case: during the sine steer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
steeringAmplitude = 2*pi/180; period = 2;
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
wheelTorque = [0; 50; 50; 0];   % rear wheels drive: [FL RL RR FR] (README C5)
time = period/4;                           % sine at its peak

dydt = fcn_VD_dt7dofModel(time, y, steeringAmplitude, period, wheelTorque, vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [10 1]));

% Check variable values: the same as the controller version, front wheels
% steered by the full amplitude
expected = fcn_VD_dt7dofModelForController(time, y, steeringAmplitude*[1; 0; 0; 1], wheelTorque, vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(max(abs(dydt - expected)) < 1E-9);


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

%% TEST case: after one period the steering is zero
figNum = 20001;
titleString = sprintf('TEST case: steering off after one period');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
steeringAmplitude = 2*pi/180; period = 2;
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
time = 1.25*period;                        % sine would be at its peak, but the steer is over

dydt = fcn_VD_dt7dofModel(time, y, steeringAmplitude, period, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
expected = fcn_VD_dt7dofModelForController(time, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(max(abs(dydt - expected)) < 1E-9);

%% TEST case: rolling straight at t = 0 (sine is zero): only the position moves
figNum = 20002;
titleString = sprintf('TEST case: rolling straight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
U = 20;
dydt = fcn_VD_dt7dofModel(0, [U; 0; 0; U/vehicle.Re*ones(4,1); 0; 0; 0], 2*pi/180, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(max(abs(dydt - [0; 0; 0; 0; 0; 0; 0; U; 0; 0])) < 1E-9);

%% TEST case: no memory: a run before does not change this one (W135)
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: no memory between calls\n',figNum);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
[firstRates, firstAcceleration] = fcn_VD_dt7dofModel(0.5, y, 0.02, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
otherRates = fcn_VD_dt7dofModel(0.5, y, 0.02, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [3; 5]);   % as after a hard turn
againRates = fcn_VD_dt7dofModel(0.5, y, 0.02, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(isequal(firstRates, againRates));
assert(isequal(size(firstAcceleration), [7 1]));
assert(~isequal(firstRates, otherRates));   % the last step's acceleration does move load
% ... and that load transfer is fcn_VD_wheelsNormalForces': nothing else changes
assert(isequal(firstRates(8:10), otherRates(8:10)));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0; 0; 66*ones(4,1); 0; 0; 0];
badCalls = { ...
	@() fcn_VD_dt7dofModel(0, y(1:7), 0.03, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModel(-1, y, 0.03, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModel(0, y, 0.03, 2, zeros(4,1), vehicle, road, 0.9*ones(2,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModel(0, y, 0.03, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1))};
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
	% Seven states instead of ten errors
	[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
	fcn_VD_dt7dofModel(0, zeros(7,1), 0.03, 2, zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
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

%% fcn_INTERNAL_vehicleAndRoad
function [vehicle, road] = fcn_INTERNAL_vehicleAndRoad()
% An OLD-style vehicle and a flat road, with every field the 7-DoF
% building blocks read (values are typical of a mid-size car)
vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, ...
	'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, 'Ca', 60000, 'Cx', 70000, ...
	'contact_patch_length', 0.15, 'friction_ratio', 1);
road = struct('bank_angle', 0, 'grade', 0);
end % Ends fcn_INTERNAL_vehicleAndRoad
