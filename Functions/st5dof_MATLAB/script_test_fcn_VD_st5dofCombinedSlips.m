% script_test_fcn_VD_st5dofCombinedSlips.m
% tests fcn_VD_st5dofCombinedSlips.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_stCombinedSlip
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stCombinedSlip
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stCombinedSlip
%   % * Real cases (VDClass W001): the formulas by hand, pure lateral and
%   %   pure longitudinal slip, the divide-by-zero guard, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofCombinedSlips
%   % * Renamed from script_test_fcn_VD_stCombinedSlip (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: combined slip of a braking, cornering front tire and a free-rolling rear tire
figNum = 10001;
titleString = sprintf('DEMO case: combined slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [3*pi/180; 1*pi/180];   % front, rear, rad
wheelSlips = [-0.05; 0];             % front braking, rear free rolling
combinedSlip = fcn_VD_st5dofCombinedSlips(slipAngles, wheelSlips);

% Check variable types and sizes: rows front/rear, columns [sigma-x sigma-y]
assert(isnumeric(combinedSlip));
assert(isequal(size(combinedSlip), [2 2]));

% Check variable values, by hand: sigma-x = s/(1+s), sigma-y = tan(alpha)/(1+s)
assert(max(abs(combinedSlip(1,:) - [-0.05/0.95, tan(3*pi/180)/0.95])) < 1E-12);
assert(max(abs(combinedSlip(2,:) - [0, tan(1*pi/180)])) < 1E-12);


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

%% TEST case: no slip at all
figNum = 20001;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_st5dofCombinedSlips([0; 0], [0; 0]), zeros(2,2)));

%% TEST case: pure cornering (no wheel slip): sigma-y = tan(slip angle)
figNum = 20002;
titleString = sprintf('TEST case: pure cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [0.05; -0.02];
combinedSlip = fcn_VD_st5dofCombinedSlips(slipAngles, [0; 0]);
assert(isequal(combinedSlip(:,1), [0; 0]));
assert(max(abs(combinedSlip(:,2) - tan(slipAngles))) < 1E-15);

%% TEST case: pure braking or driving (no slip angle): sigma-y = 0
figNum = 20003;
titleString = sprintf('TEST case: pure longitudinal slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_st5dofCombinedSlips([0; 0], [0.1; -0.1]);
assert(max(abs(combinedSlip(:,1) - [0.1/1.1; -0.1/0.9])) < 1E-15);
assert(isequal(combinedSlip(:,2), [0; 0]));

%% TEST case: a locked wheel (slip -1) does not divide by zero
figNum = 20004;
titleString = sprintf('TEST case: locked wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_st5dofCombinedSlips([0.01; 0], [-1; 0]);
assert(all(isfinite(combinedSlip(:))));
assert(abs(combinedSlip(1,1) - (-1/eps)) < 1);   % the guard divides by eps instead of 0

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_st5dofCombinedSlips([0; 0; 0], [0; 0]); ...
	@() fcn_VD_st5dofCombinedSlips([0; 0], [0; 0; 0]); ...
	@() fcn_VD_st5dofCombinedSlips([0; 0])};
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
	% Three slip angles for two wheels errors
	fcn_VD_st5dofCombinedSlips([0; 0; 0], [0; 0]);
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
