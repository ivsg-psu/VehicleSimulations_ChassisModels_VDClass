% script_test_fcn_VD_dt7dofModelForController.m
% tests fcn_VD_dt7dofModelForController.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofModelForController
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Real cases (VDClass W001): straight rolling gives only dX = U,
%   %   heading moves the velocity into Y, the same answer as calling the
%   %   building blocks one by one, the load-transfer memory (globals),
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * previous_acceleration is given in every case but the old-way one;
%   %   TEST 20005: no memory between calls (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: rolling straight, no steering or torque: only the position moves
figNum = 10001;
titleString = sprintf('DEMO case: rolling straight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
U = 20;
y = [U; 0; 0; U/vehicle.Re*ones(4,1); 0; 0; 0];   % [U V r omega(FL RL RR FR) X Y Phi]
dydt = fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [10 1]));

% Check variable values: nothing changes except X, which grows at U
assert(max(abs(dydt - [0; 0; 0; 0; 0; 0; 0; U; 0; 0])) < 1E-9);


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

%% TEST case: heading 90 degrees: the car moves along +Y
figNum = 20001;
titleString = sprintf('TEST case: heading 90 deg');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
U = 20;
y = [U; 0; 0; U/vehicle.Re*ones(4,1); 5; 7; pi/2];
dydt = fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(max(abs(dydt(8:10) - [0; U; 0])) < 1E-9);

%% TEST case: same answer as calling the building blocks one by one
figNum = 20002;
titleString = sprintf('TEST case: same as the building blocks');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
steeringAngle = [0.03; 0; 0; 0.03]; % [FL; RL; RR; FR] (README C5)
wheelTorque = [0; 80; 80; 0];
friction = [0.9; 0.8; 0.8; 0.9];
dydt = fcn_VD_dt7dofModelForController(0, y, steeringAngle, wheelTorque, vehicle, road, friction, 'both', [0; 0]);

% By hand, with no load transfer yet (the remembered acceleration starts at zero)
slipAngle = fcn_VD_wheelsSlipAngles(y(1), y(2), y(3), steeringAngle, vehicle);
wheelSlip = fcn_VD_wheelsSlipRatios(y(1), y(2), y(3), y(4:7), steeringAngle, vehicle);
normalForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);
tireForce = fcn_VD_tireBrushForces(slipAngle, wheelSlip, normalForce, friction, vehicle);
acceleration = fcn_VD_wheelsBodyAcceleration(tireForce, wheelTorque, steeringAngle, vehicle, road);
expected = [fcn_VD_wheelsStateEquation(0, y(1:7), acceleration); ...
	y(1)*cos(y(10)) - y(2)*sin(y(10)); y(1)*sin(y(10)) + y(2)*cos(y(10)); y(3)];
assert(max(abs(dydt - expected)) < 1E-9);

%% TEST case: the old way, without previous_acceleration: works as before, and warns
% (the memory in two global variables, saved on the first call of a step only)
figNum = 20003;
titleString = sprintf('TEST case: load-transfer memory');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

global flag_update global_acceleration %#ok<GVMIS>
[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
fcn_INTERNAL_resetModel('fcn_VD_dt7dofModelForController');
lastwarn('');
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
fcn_VD_dt7dofModelForController(0, y, [0.03; 0.03; 0; 0], [0; 0; 80; 80], vehicle, road, 0.9*ones(4,1), 'both');
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'VDClass:deprecatedCall'));
assert(flag_update==false);                      % turned off after the first call
assert(isequal(size(global_acceleration), [7 1]));
assert(any(global_acceleration~=0));             % this step's acceleration was saved
savedAcceleration = global_acceleration;
fcn_VD_dt7dofModelForController(0, 2*y, [0.1; 0.1; 0; 0], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both');
assert(isequal(global_acceleration, savedAcceleration));   % later calls in the step leave it alone
clear global flag_update global_acceleration

%% TEST case: no memory: a run before does not change this one (W135)
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: no memory between calls\n',figNum);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
[firstRates, firstAcceleration] = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
otherRates = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [3; 5]);   % as after a hard turn
againRates = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(isequal(firstRates, againRates));
assert(isequal(size(firstAcceleration), [7 1]));
assert(~isequal(firstRates, otherRates));   % the last step's acceleration does move load
% ... and that load transfer is fcn_VD_wheelsNormalForces': nothing else changes
assert(isequal(firstRates(8:10), otherRates(8:10)));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0; 0; 66*ones(4,1); 0; 0; 0];
badCalls = { ...
	@() fcn_VD_dt7dofModelForController(0, y(1:7), zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(0, y, zeros(2,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(-1, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1))};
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
	fcn_VD_dt7dofModelForController(0, zeros(7,1), zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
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

%% fcn_INTERNAL_resetModel
function fcn_INTERNAL_resetModel(modelName)
% Forgets the model's remembered acceleration (its persistent variable) and
% starts a new step with zero acceleration remembered (its two globals)
global flag_update global_acceleration %#ok<GVMIS>
clear(modelName);
flag_update = true;
global_acceleration = zeros(7,1);
end % Ends fcn_INTERNAL_resetModel
