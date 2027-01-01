% script_test_fcn_VD_tireBrushCombinedSlips.m
% tests fcn_VD_tireBrushCombinedSlips.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtCombinedSlip
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtCombinedSlip
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtCombinedSlip
%   % * Real cases (VDClass W001): the formulas by hand, same as the
%   %   single-track fcn_VD_stCombinedSlip, locked wheel, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofCombinedSlips
%   % * Renamed from script_test_fcn_VD_dtCombinedSlip (W043, D066)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushCombinedSlips
%   % * From script_test_fcn_VD_dt7dofCombinedSlips, with the cases of
%   %   script_test_fcn_VD_st5dofCombinedSlips added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushCombinedSlips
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

%% DEMO case: combined slip of four tires
figNum = 10001;
titleString = sprintf('DEMO case: combined slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [3; 2.8; 1; 0.9]*pi/180;
wheelSlips = [-0.05; -0.04; 0.02; 0];
combinedSlip = fcn_VD_tireBrushCombinedSlips(slipAngles, wheelSlips);

% Check variable types and sizes: rows FL RL RR FR, columns [sigma-x sigma-y]
assert(isnumeric(combinedSlip));
assert(isequal(size(combinedSlip), [4 2]));

% Check variable values, by hand, and against the single-track version
assert(max(abs(combinedSlip - [wheelSlips./(1+wheelSlips), tan(slipAngles)./(1+wheelSlips)]), [], 'all') < 1E-15);
assert(isequal(combinedSlip([1 3],:), fcn_VD_tireBrushCombinedSlips(slipAngles([1 3]), wheelSlips([1 3]))));


%% DEMO case: combined slip of a braking, cornering front tire and a free-rolling rear tire (two wheels)
figNum = 10051;
titleString = sprintf('DEMO case: combined slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [3*pi/180; 1*pi/180];   % front, rear, rad
wheelSlips = [-0.05; 0];             % front braking, rear free rolling
combinedSlip = fcn_VD_tireBrushCombinedSlips(slipAngles, wheelSlips);

% Check variable types and sizes: rows front/rear, columns [sigma-x sigma-y]
assert(isnumeric(combinedSlip));
assert(isequal(size(combinedSlip), [2 2]));

% Check variable values, by hand: sigma-x = s/(1+s), sigma-y = tan(alpha)/(1+s)
assert(max(abs(combinedSlip(1,:) - [-0.05/0.95, tan(3*pi/180)/0.95])) < 1E-12);
assert(max(abs(combinedSlip(2,:) - [0, tan(1*pi/180)])) < 1E-12);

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

%% TEST case: no slip at all
figNum = 20001;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_tireBrushCombinedSlips(zeros(4,1), zeros(4,1)), zeros(4,2)));

%% TEST case: a locked wheel (slip -1) does not divide by zero
figNum = 20002;
titleString = sprintf('TEST case: locked wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_tireBrushCombinedSlips([0.01; 0; 0; 0], [-1; 0; 0; 0]);
assert(all(isfinite(combinedSlip(:))));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_tireBrushCombinedSlips(zeros(2,1), zeros(4,1)); ...
	@() fcn_VD_tireBrushCombinedSlips(zeros(4,1), zeros(2,1)); ...
	@() fcn_VD_tireBrushCombinedSlips(zeros(4,1))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: no slip at all (two wheels)
figNum = 20051;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_tireBrushCombinedSlips([0; 0], [0; 0]), zeros(2,2)));

%% TEST case: pure cornering (no wheel slip): sigma-y = tan(slip angle) (two wheels)
figNum = 20052;
titleString = sprintf('TEST case: pure cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [0.05; -0.02];
combinedSlip = fcn_VD_tireBrushCombinedSlips(slipAngles, [0; 0]);
assert(isequal(combinedSlip(:,1), [0; 0]));
assert(max(abs(combinedSlip(:,2) - tan(slipAngles))) < 1E-15);

%% TEST case: pure braking or driving (no slip angle): sigma-y = 0 (two wheels)
figNum = 20053;
titleString = sprintf('TEST case: pure longitudinal slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_tireBrushCombinedSlips([0; 0], [0.1; -0.1]);
assert(max(abs(combinedSlip(:,1) - [0.1/1.1; -0.1/0.9])) < 1E-15);
assert(isequal(combinedSlip(:,2), [0; 0]));

%% TEST case: a locked wheel (slip -1) does not divide by zero (two wheels)
figNum = 20054;
titleString = sprintf('TEST case: locked wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_tireBrushCombinedSlips([0.01; 0], [-1; 0]);
assert(all(isfinite(combinedSlip(:))));
assert(abs(combinedSlip(1,1) - (-1/eps)) < 1);   % the guard divides by eps instead of 0

%% TEST case: bad inputs stop with an error (two wheels)
figNum = 20055;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_tireBrushCombinedSlips([0; 0; 0], [0; 0]); ...
	@() fcn_VD_tireBrushCombinedSlips([0; 0], [0; 0; 0]); ...
	@() fcn_VD_tireBrushCombinedSlips([0; 0])};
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
theseInputs = {[0.05; 0.02], [-0.05; -1]};
assert(isequal(fcn_VD_tireBrushCombinedSlips(theseInputs{:}, 'FigNum', -1), fcn_VD_tireBrushCombinedSlips(theseInputs{:})));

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
	% Two slip angles for four wheels errors
	fcn_VD_tireBrushCombinedSlips(zeros(2,1), zeros(4,1));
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
