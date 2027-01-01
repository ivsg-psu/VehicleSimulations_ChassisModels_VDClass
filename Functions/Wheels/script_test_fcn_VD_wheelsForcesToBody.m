% script_test_fcn_VD_wheelsForcesToBody.m
% tests fcn_VD_wheelsForcesToBody.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtWheel2BodyCoordinates
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheel2BodyCoordinates
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheel2BodyCoordinates
%   % * Real cases (VDClass W001): same rotation as the single-track
%   %   fcn_VD_stWheel2BodyCoordinates, no steering, quarter turn, bad
%   %   inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheel2BodyCoordinates
%   % * Renamed from script_test_fcn_VD_dtWheel2BodyCoordinates (W043, D066)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsForcesToBody
%   % * From script_test_fcn_VD_dt7dofWheel2BodyCoordinates, with the cases of
%   %   script_test_fcn_VD_st5dofWheel2BodyCoordinates added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsForcesToBody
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

%% DEMO case: four tire forces turned into the body's frame
figNum = 10001;
titleString = sprintf('DEMO case: front wheels steered');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelForces = [100 1000; 120 1100; 0 900; 0 950];   % rows FL RL RR FR; [along wheel, sideways]
steeringAngles = [0.10; 0.09; 0; 0];
bodyForces = fcn_VD_wheelsForcesToBody(wheelForces, steeringAngles);

% Check variable types and sizes
assert(isnumeric(bodyForces));
assert(isequal(size(bodyForces), [4 2]));

% Check variable values: the same as the single-track version, two rows at a time
assert(max(abs(bodyForces([1 3],:) - fcn_VD_wheelsForcesToBody(wheelForces([1 3],:), steeringAngles([1 3]))), [], 'all') < 1E-12);
assert(max(abs(bodyForces([2 4],:) - fcn_VD_wheelsForcesToBody(wheelForces([2 4],:), steeringAngles([2 4]))), [], 'all') < 1E-12);


%% DEMO case: a front tire force turned into the body's frame (two wheels)
figNum = 10051;
titleString = sprintf('DEMO case: front wheel steered 10 deg');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Rows: front, rear wheel. Columns: [along the wheel, sideways to the
% wheel], here a 1000 N sideways (cornering) force on each tire
wheelForces = [0 1000; 0 1000];
steeringAngles = [10*pi/180; 0];
bodyForces = fcn_VD_wheelsForcesToBody(wheelForces, steeringAngles);

% Check variable types and sizes
assert(isnumeric(bodyForces));
assert(isequal(size(bodyForces), [2 2]));

% Check variable values: the steered front force tips backward (drag) and
% keeps most of its sideways part; the rear force is unchanged
assert(max(abs(bodyForces(1,:) - 1000*[-sin(10*pi/180) cos(10*pi/180)])) < 1E-9);
assert(isequal(bodyForces(2,:), [0 1000]));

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

%% TEST case: no steering changes nothing
figNum = 20001;
titleString = sprintf('TEST case: no steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelVariable = [1 2; 3 4; 5 6; 7 8];
assert(isequal(fcn_VD_wheelsForcesToBody(wheelVariable, zeros(4,1)), wheelVariable));

%% TEST case: a quarter turn to the left on every wheel
figNum = 20002;
titleString = sprintf('TEST case: 90 deg steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bodyVariable = fcn_VD_wheelsForcesToBody(repmat([1 0], 4, 1), pi/2*ones(4,1));
assert(max(abs(bodyVariable - repmat([0 1], 4, 1)), [], 'all') < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_wheelsForcesToBody(zeros(2,2), zeros(4,1)); ...
	@() fcn_VD_wheelsForcesToBody(zeros(4,2), zeros(2,1)); ...
	@() fcn_VD_wheelsForcesToBody(zeros(4,2))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: no steering changes nothing (two wheels)
figNum = 20051;
titleString = sprintf('TEST case: no steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelVariable = [1 2; 3 4];
assert(isequal(fcn_VD_wheelsForcesToBody(wheelVariable, [0; 0]), wheelVariable));

%% TEST case: a quarter turn to the left (two wheels)
figNum = 20052;
titleString = sprintf('TEST case: 90 deg steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Along the wheel becomes sideways (left) in the body; sideways becomes
% backward
bodyVariable = fcn_VD_wheelsForcesToBody([1 0; 0 1], [pi/2; pi/2]);
assert(max(abs(bodyVariable - [0 1; -1 0]), [], 'all') < 1E-12);

%% TEST case: each wheel uses its own steering angle, and lengths are kept (two wheels)
figNum = 20053;
titleString = sprintf('TEST case: separate angles; lengths kept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelVariable = [3 4; -2 7];
steeringAngles = [0.3; -0.8];
bodyVariable = fcn_VD_wheelsForcesToBody(wheelVariable, steeringAngles);
for ith_wheel = 1:2
	angle = steeringAngles(ith_wheel);
	rotation = [cos(angle) -sin(angle); sin(angle) cos(angle)];
	assert(max(abs(bodyVariable(ith_wheel,:)' - rotation*wheelVariable(ith_wheel,:)')) < 1E-12);
	assert(abs(norm(bodyVariable(ith_wheel,:)) - norm(wheelVariable(ith_wheel,:))) < 1E-12);
end

%% TEST case: wrong-sized inputs stop with an error (two wheels)
figNum = 20054;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_wheelsForcesToBody([1 2 3; 4 5 6], [0; 0]); ...
	@() fcn_VD_wheelsForcesToBody([1 2; 3 4], [0; 0; 0]); ...
	@() fcn_VD_wheelsForcesToBody([1 2; 3 4])};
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



%% FAST case: fast mode gives the same answer as the checked call
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, ...
	'Ca', 45000, 'Cx', 90000, 'contact_patch_length', 0.18, 'friction_ratio', 1);
theseInputs = {[1 2; 3 4; 5 6; 7 8], [0.05; 0; 0; 0.05]};
assert(isequal(fcn_VD_wheelsForcesToBody(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsForcesToBody(theseInputs{:})));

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
	% Two rows for four wheels errors
	fcn_VD_wheelsForcesToBody(zeros(2,2), zeros(4,1));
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
