% script_test_fcn_VD_wheelsStateEquation.m
% tests fcn_VD_wheelsStateEquation.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_7dofStateEquation
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_7dofStateEquation
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_7dofStateEquation
%   % * Real cases (VDClass W001): by hand (body-frame terms r*V and
%   %   -r*U), steady turn, time ignored, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofStateEquation
%   % * Renamed from script_test_fcn_VD_7dofStateEquation (W043, D066)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsStateEquation
%   % * From script_test_fcn_VD_dt7dofStateEquation, with the cases of
%   %   script_test_fcn_VD_st5dofStateEquation added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsStateEquation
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

%% DEMO case: state derivatives of a cornering car
figNum = 10001;
titleString = sprintf('DEMO case: state derivatives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

y = [20; 0.3; 0.2; 66; 67; 66.5; 67.5];          % [U; V; r; wheel speeds FL RL RR FR]
acceleration = [-1; 4; 0.1; 2; 2; -1; -1];        % from fcn_VD_wheelsBodyAcceleration
dydt = fcn_VD_wheelsStateEquation(0, y, acceleration);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [7 1]));

% Check variable values, by hand: dU = ax + r*V, dV = ay - r*U
assert(max(abs(dydt - [-1 + 0.2*0.3; 4 - 0.2*20; 0.1; 2; 2; -1; -1])) < 1E-12);


%% DEMO case: basic function call (two wheels)
figNum = 10051;
titleString = sprintf('DEMO case: basic function call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Load some test data
dummyVariable = [];
y = [1; 2; 3; 5; 7];
acceleration = [11; 13; 17; 19; 23];

% Call the function
dydt = fcn_VD_wheelsStateEquation(dummyVariable, y, acceleration, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(dydt));

% Check variable sizes
assert(size(dydt,1)==5);
assert(size(dydt,2)==1);

% Check variable values
assert(isequal(dydt,[17    10    17    19    23]'));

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

%% TEST case: a steady turn: the sideways force exactly supplies r*U
figNum = 20001;
titleString = sprintf('TEST case: steady turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

U = 20; r = 0.25;
dydt = fcn_VD_wheelsStateEquation(0, [U; 0; r; 0; 0; 0; 0], [0; r*U; 0; 0; 0; 0; 0]);
assert(isequal(dydt, zeros(7,1)));

%% TEST case: the time input is ignored
figNum = 20002;
titleString = sprintf('TEST case: time ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

y = [20; 0.3; 0.2; 66; 67; 66.5; 67.5];
acceleration = [-1; 4; 0.1; 2; 2; -1; -1];
assert(isequal(fcn_VD_wheelsStateEquation(0, y, acceleration), fcn_VD_wheelsStateEquation(55.5, y, acceleration)));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_wheelsStateEquation(0, zeros(5,1), zeros(7,1)); ...
	@() fcn_VD_wheelsStateEquation(0, zeros(7,1), zeros(5,1)); ...
	@() fcn_VD_wheelsStateEquation(0, zeros(7,1))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: This one returns nothing since there is no portion of the path in criteria (two wheels)
figNum = 20051;
titleString = sprintf('TEST case: This one returns nothing since there is no portion of the path in criteria');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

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
theseInputs = {0, [20; 0.3; 0.2; 66; 67], [-1; 4; 0.1; 2; 2]};
assert(isequal(fcn_VD_wheelsStateEquation(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsStateEquation(theseInputs{:})));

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
	% Five states instead of seven errors
	fcn_VD_wheelsStateEquation(0, zeros(5,1), zeros(7,1));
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
