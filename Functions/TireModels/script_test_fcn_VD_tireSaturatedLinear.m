% script_test_fcn_VD_tireSaturatedLinear.m
% tests fcn_VD_tireSaturatedLinear.m
%
% The saturated linear tire on the tire-model comparison plot is DEMO case
% 10001 of script_test_fcn_VD_plotTireCurves (with the linear and brush
% tires); the cases here check the function itself.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireSaturatedLinear
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireSaturatedLinear
%   % * First write (W083)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireSaturatedLinear
%   % * TEST case 20005: the TrailZeroCrossing option (D201 (b))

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

%% DEMO case: force over load and moment, cornering coefficient 10.2, friction 1
figNum = 10001;
titleString = sprintf('DEMO case: saturated linear, 10.2 per rad, friction 1, trail 0.03 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = (-0.3:0.005:0.3)';
[curveValues, momentValues] = fcn_VD_tireSaturatedLinear(slipAngles, 10.2, 1.0, ...
	PneumaticTrail=0.03, FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(curveValues) && isnumeric(momentValues));
assert(isequal(size(curveValues), size(slipAngles)));
assert(isequal(size(momentValues), size(slipAngles)));

% Check variable values: linear up to 1/10.2 rad, then flat at +/- 1
assert(max(abs(curveValues)) == 1);
[~, index05] = min(abs(slipAngles - 0.05));
assert(abs(curveValues(index05) - 10.2*slipAngles(index05)) < 1E-12);
assert(all(curveValues(slipAngles >= 1/10.2) == 1));
assert(max(abs(momentValues - 0.03*curveValues)) < 1E-15);

% Make sure the plot opened up, with two panels
assert(isequal(get(gcf,'Number'),figNum));
assert(numel(findobj(gcf, 'Type', 'Axes')) == 2);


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

%% TEST case: odd in the slip, so a negative slip gives the mirror image
figNum = 20001;
titleString = sprintf('TEST case: odd symmetry');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipValues = (-1:0.01:1)';
[curveValues, momentValues] = fcn_VD_tireSaturatedLinear(slipValues, 25, 0.9, PneumaticTrail=0.02);
assert(max(abs(curveValues + flipud(curveValues))) < 1E-12);
assert(max(abs(momentValues + flipud(momentValues))) < 1E-12);
assert(isempty(findall(groot, 'Type', 'figure')));   % no figure number: no plot

%% TEST case: the moment never falls back (unlike the brush tire's)
figNum = 20002;
titleString = sprintf('TEST case: the moment stays at its largest value');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipValues = (0:0.01:1)';
[~, momentValues] = fcn_VD_tireSaturatedLinear(slipValues, 25, 0.9, PneumaticTrail=0.02);
assert(all(diff(momentValues) >= 0));
assert(abs(momentValues(end) - 0.02*0.9) < 1E-15);

%% TEST case: no trail, no moment
figNum = 20003;
titleString = sprintf('TEST case: no trail given');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[curveValues, momentValues] = fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', 10, 1, FigNum=figNum);
assert(isempty(momentValues));
assert(numel(curveValues) == 21);
assert(numel(findobj(gcf, 'Type', 'Axes')) == 1);

%% TEST case: zero friction gives zero force; zero stiffness too
figNum = 20004;
titleString = sprintf('TEST case: zero limit, zero stiffness');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(all(fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', 10, 0) == 0));
assert(all(fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', 0, 1) == 0));

%% TEST case: a trail that falls to zero at TrailZeroCrossing (D201 (b))
figNum = 20005;
titleString = sprintf('TEST case: the moment falls back to zero at 0.11 rad');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipValues = (-0.3:0.001:0.3)';
[curveValues, momentValues] = fcn_VD_tireSaturatedLinear(slipValues, 10.2, 0.8625, ...
	PneumaticTrail=0.03, TrailZeroCrossing=0.11);
[~, constantTrailMoment] = fcn_VD_tireSaturatedLinear(slipValues, 10.2, 0.8625, PneumaticTrail=0.03);
% Near zero slip: the same slope as the constant trail
[~, index001] = min(abs(slipValues - 0.001));
assert(abs(momentValues(index001)/constantTrailMoment(index001) - (1 - 0.001/0.11)) < 1E-12);
% Zero at and beyond 0.11 rad, odd in the slip, never negative for positive slip
assert(all(momentValues(abs(slipValues) >= 0.11) == 0));
assert(max(abs(momentValues + flipud(momentValues))) < 1E-12);
assert(all(momentValues(slipValues > 0) >= 0));
% The force is not changed by the option
assert(isequal(curveValues, fcn_VD_tireSaturatedLinear(slipValues, 10.2, 0.8625)));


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

%% Basic fast mode - FigNum=-1 gives the same values and draws nothing
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
slipValues = (-0.3:0.01:0.3)';
[normalY, normalM] = fcn_VD_tireSaturatedLinear(slipValues, 10.2, 1, PneumaticTrail=0.03);
[fastY, fastM] = fcn_VD_tireSaturatedLinear(slipValues, 10.2, 1, PneumaticTrail=0.03, FigNum=-1);
assert(isequal(normalY, fastY) && isequal(normalM, fastM));
assert(isempty(findall(groot, 'Type', 'figure')));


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
	% A row of slips, not a column
	fcn_VD_tireSaturatedLinear(-0.1:0.01:0.1, 10, 1);

	% A negative stiffness
	fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', -10, 1);

	% A negative limit
	fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', 10, -1);

	% A negative trail
	fcn_VD_tireSaturatedLinear((-0.1:0.01:0.1)', 10, 1, PneumaticTrail=-0.03);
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

% (none)
