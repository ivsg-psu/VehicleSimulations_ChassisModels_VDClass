% script_test_fcn_VD_wheelsVelocities.m
% tests fcn_VD_wheelsVelocities.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtWheelVelocity
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheelVelocity
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheelVelocity
%   % * Real cases (VDClass W001): rigid-body velocity at each wheel, no
%   %   yaw, pure yaw, bad inputs. Wheel order as the function has it now:
%   %   [front left; front right; rear left; rear right] (W018 may change it).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheelVelocities
%   % * Renamed from script_test_fcn_VD_dtWheelVelocity (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheelVelocities
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsVelocities
%   % * Renamed from script_test_fcn_VD_dt7dofWheelVelocities (W172)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsVelocities
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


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

%% DEMO case: wheel velocities of a cornering car are the rigid-body velocities at each wheel
figNum = 10001;
titleString = sprintf('DEMO case: wheel velocities while cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);   % CG to front axle, CG to rear axle, track width (m)
U = 20; V = 0.3; r = 0.2;
wheelVelocity = fcn_VD_wheelsVelocities(U, V, r, 4, vehicle);

% Check variable types and sizes
assert(isnumeric(wheelVelocity));
assert(isequal(size(wheelVelocity), [4 2]));

% Check variable values: v = [U V] + r x (wheel position), positions in
% the body frame (x forward, y left)
wheelPositions = [vehicle.a vehicle.d/2; -vehicle.b vehicle.d/2; -vehicle.b -vehicle.d/2; vehicle.a -vehicle.d/2];   % [FL RL RR FR] (README C5)
expected = [U - r*wheelPositions(:,2), V + r*wheelPositions(:,1)];
assert(max(abs(wheelVelocity - expected), [], 'all') < 1E-12);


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

%% TEST case: no yaw: every wheel moves with the CG
figNum = 20001;
titleString = sprintf('TEST case: no yaw');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
assert(isequal(fcn_VD_wheelsVelocities(15, -0.5, 0, 4, vehicle), repmat([15 -0.5], 4, 1)));

%% TEST case: pure yaw to the left: left wheels slower, front wheels move left, rear right
figNum = 20002;
titleString = sprintf('TEST case: pure yaw');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
wheelVelocity = fcn_VD_wheelsVelocities(0, 0, 1, 4, vehicle);
assert(isequal(wheelVelocity, [-0.8 1.2; -0.8 -1.4; 0.8 -1.4; 0.8 1.2]));   % [FL; RL; RR; FR]

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
badCalls = { ...
	@() fcn_VD_wheelsVelocities(-1, 0, 0, 4, vehicle); ...
	@() fcn_VD_wheelsVelocities(20, [0 1], 0, 4, vehicle); ...
	@() fcn_VD_wheelsVelocities(20, 0, 0)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: two wheels: the center line, so the forward speed is U on both
figNum = 20051;
titleString = sprintf('TEST case: a single-track car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelVelocity = fcn_VD_wheelsVelocities(20, 0.3, 0.2, 2, struct('a', 1.2, 'b', 1.4));
assert(max(abs(wheelVelocity - [20, 0.3 + 1.2*0.2; 20, 0.3 - 1.4*0.2]), [], 'all') < 1E-12);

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



%% FAST case: fast mode gives the same answer as the checked call
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, ...
	'Ca', 45000, 'Cx', 90000, 'contact_patch_length', 0.18, 'friction_ratio', 1);
theseInputs = {20, 0.3, 0.2, 4, vehicle};
assert(isequal(fcn_VD_wheelsVelocities(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsVelocities(theseInputs{:})));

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
	% A negative forward speed errors
	fcn_VD_wheelsVelocities(-1, 0, 0, 4, struct('a', 1.2, 'b', 1.4, 'd', 1.6));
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
