% script_test_fcn_VD_dt7dofSlipAngles.m
% tests fcn_VD_dt7dofSlipAngles.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtSlipAngle
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtSlipAngle
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtSlipAngle
%   % * Real cases (VDClass W001): by hand from the wheel velocities,
%   %   straight driving, steering only, sideways sliding, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSlipAngles
%   % * Renamed from script_test_fcn_VD_dtSlipAngle (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style vehicle structure (a, b, d), built by hand here (W006,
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

%% DEMO case: slip angles of a cornering car
figNum = 10001;
titleString = sprintf('DEMO case: slip angles while cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
U = 20; V = 0.3; r = 0.2;
steeringAngles = [0.05; 0.05; 0; 0];
slipAngles = fcn_VD_dt7dofSlipAngles(U, V, r, steeringAngles, vehicle);

% Check variable types and sizes
assert(isnumeric(slipAngles));
assert(isequal(size(slipAngles), [4 1]));

% Check variable values: the direction each wheel moves, minus where it points
wheelVelocity = fcn_VD_dt7dofWheelVelocities(U, V, r, vehicle);
assert(max(abs(slipAngles - (atan(wheelVelocity(:,2)./wheelVelocity(:,1)) - steeringAngles))) < 1E-12);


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

%% TEST case: driving straight with no steering: no slip
figNum = 20001;
titleString = sprintf('TEST case: straight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
assert(isequal(fcn_VD_dt7dofSlipAngles(20, 0, 0, zeros(4,1), vehicle), zeros(4,1)));

%% TEST case: steering while still moving straight: slip = -steering
figNum = 20002;
titleString = sprintf('TEST case: steering only');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
steeringAngles = [0.1; 0.08; 0; 0];
assert(max(abs(fcn_VD_dt7dofSlipAngles(20, 0, 0, steeringAngles, vehicle) + steeringAngles)) < 1E-15);

%% TEST case: sliding sideways with no yaw: every wheel slips atan(V/U)
figNum = 20003;
titleString = sprintf('TEST case: sideways sliding');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
assert(max(abs(fcn_VD_dt7dofSlipAngles(10, 1, 0, zeros(4,1), vehicle) - atan(0.1))) < 1E-15);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
badCalls = { ...
	@() fcn_VD_dt7dofSlipAngles(-1, 0, 0, zeros(4,1), vehicle); ...
	@() fcn_VD_dt7dofSlipAngles(20, 0, 0, zeros(2,1), vehicle); ...
	@() fcn_VD_dt7dofSlipAngles(20, 0, 0, zeros(4,1))};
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
	% Two steering angles for four wheels errors
	fcn_VD_dt7dofSlipAngles(20, 0, 0, zeros(2,1), struct('a', 1.2, 'b', 1.4, 'd', 1.6));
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
