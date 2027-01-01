% script_test_fcn_VD_st5dofLateralDynamics.m
% tests fcn_VD_st5dofLateralDynamics.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_stLateralDynamics
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stLateralDynamics
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stLateralDynamics
%   % * Real cases (VDClass W001): Newton's laws by hand, the r*U term,
%   %   balanced yaw moment, time ignored, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofLateralDynamics
%   % * Renamed from script_test_fcn_VD_stLateralDynamics (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofLateralDynamics
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The function reads an OLD-style vehicle structure (fields m, Iz, a,
%   b), not the one fcn_VD_fillStandardTestCase gives (Izz, ...), so the
%   cases below build a small structure by hand. Switch when st5dof moves
%   to the current parameters (W006, W017).
% - No FigNum (old positional form): FAST cases wait for W007.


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

%% DEMO case: sideways and yaw acceleration from two tire forces
figNum = 10001;
titleString = sprintf('DEMO case: lateral and yaw acceleration');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);   % kg, kg-m^2, m, m
y = [0.5; 0.2];               % lateral velocity m/s, yaw rate rad/s
U = 20;                       % m/s
lateralForces = [3000; 2500]; % front, rear, N
dydt = fcn_VD_st5dofLateralDynamics(0, y, U, lateralForces, vehicle);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [2 1]));

% Check variable values: Newton's laws, by hand
assert(abs(dydt(1) - ((3000 + 2500)/1500 - 0.2*20)) < 1E-12);
assert(abs(dydt(2) - (1.2*3000 - 1.4*2500)/2500) < 1E-12);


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

%% TEST case: no forces and no yaw: nothing changes
figNum = 20001;
titleString = sprintf('TEST case: no forces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);
assert(isequal(fcn_VD_st5dofLateralDynamics(0, [0.3; 0], 20, [0; 0], vehicle), [0; 0]));

%% TEST case: yawing with no forces: V changes by -r*U only
figNum = 20002;
titleString = sprintf('TEST case: the -r*U term');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);
dydt = fcn_VD_st5dofLateralDynamics(0, [0; 0.1], 15, [0; 0], vehicle);
assert(abs(dydt(1) - (-1.5)) < 1E-12);
assert(dydt(2)==0);

%% TEST case: forces balanced about the CG give no yaw acceleration
figNum = 20003;
titleString = sprintf('TEST case: balanced yaw moment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);
frontForce = 1400;
rearForce = frontForce*vehicle.a/vehicle.b;   % a*Ff = b*Fr
dydt = fcn_VD_st5dofLateralDynamics(0, [0; 0], 20, [frontForce; rearForce], vehicle);
assert(abs(dydt(2)) < 1E-12);
assert(abs(dydt(1) - (frontForce + rearForce)/vehicle.m) < 1E-12);

%% TEST case: the time input is ignored (for ODE solvers)
figNum = 20004;
titleString = sprintf('TEST case: time ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);
assert(isequal(fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2], 20, [3000; 2500], vehicle), ...
	fcn_VD_st5dofLateralDynamics(123.4, [0.5; 0.2], 20, [3000; 2500], vehicle)));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4);
badCalls = { ...
	@() fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2; 1], 20, [3000; 2500], vehicle); ...
	@() fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2], -20, [3000; 2500], vehicle); ...
	@() fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2], 20, [3000; 2500; 1], vehicle); ...
	@() fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2], 20, [3000; 2500])};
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
	fcn_VD_st5dofLateralDynamics(0, [0.5; 0.2], -20, [3000; 2500], struct('m', 1500, 'Iz', 2500, 'a', 1.2, 'b', 1.4));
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
