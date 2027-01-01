% script_test_fcn_VD_tireMeasureAnchors.m
% tests fcn_VD_tireMeasureAnchors.m
%
% Run from the repo root (the data is loaded as Data/...). TEST case 20002
% holds the result of card #2's anchor work: which anchors each tire model
% meets (D197, D198); Documents/Documentation_VDClass_TireAnchors.md
% shows the same table with the measured values.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireMeasureAnchors
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * First write (card #2, D197, D198)
%   % * Sean's final scope (D203): the kept table for his five models
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * Follows the anchors of D209: cornering coefficients from the
%   %   file (8 and 11), rated load 5690 N, peak at 0.16 rad
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * A 13th check, where the aligning moment peaks (D217)
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * Dugoff's row: its textbook form has no peak (D245)
%   % * The brush: peaks met by its static friction, their slips from
%   %   Svendenius's eq. 4.10 (D247)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * The brush's rows: friction falling with sliding speed (Svendenius
%   %   2003, eq. 4.14) in place of a constant static friction
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMeasureAnchors
%   % * The moment's zero crossing is 0.298 rad (D255): the brush meets it
%   % * The brush's friction fall, exponent 2 and scale V/2 (D256): it now
%   %   meets the braking peak's slip too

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

%% DEMO case: the brush tire held to the front tire's anchors
figNum = 10001;
titleString = sprintf('DEMO case: which anchors the brush tire meets, front tire, 4086 N');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
% Zero, a very small slip for the slope, then on past the peaks
slipAngles = [0; 1E-5; (0.0005:0.0005:1.2)'];
slipRatios = [0; -1E-5; (-0.0005:-0.0005:-0.99)'];
curves = fcn_VD_tireFromAnchors(anchor, "brush", slipAngles, slipRatios);
% Inputs: one tire's anchors; the model's curves; the figure for the
% bar chart of the errors
results = fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=figNum);

% Check variable types and sizes
assert(isstruct(results) && isequal(size(results), [13 1]));
assert(all(isfield(results, {'Anchor','Units','Target','Measured','RelativeError','Verdict'})));

% Check variable values: the brush tire's friction falls with the sliding
% speed (Svendenius 2003, eq. 4.14, p. 74), set so the BRAKING peak meets
% its anchor. The cornering peak then follows: about 3 percent low, at
% about 0.26 rad where the anchor has 0.16, since the softer tire reaches
% its peak at a larger slip, where the friction has fallen further
verdicts = [results.Verdict];
assert(verdicts(2) == "meets" && verdicts(5) == "misses" && verdicts(7) == "meets");
assert(results(4).RelativeError < 0 && results(4).RelativeError > -0.07);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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

%% TEST case: the simple Magic Formula (B C D E) meets every anchor, front and rear, three loads
figNum = 20001;
titleString = sprintf('TEST case: mfSimple meets all 13 anchor checks');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
slipAngles = [0; 1E-5; (0.0005:0.0005:1.2)'];
slipRatios = [0; -1E-5; (-0.0005:-0.0005:-0.99)'];
anchors = [fcn_VD_tireAnchors(vehicleParameters, [2043; 4086; 5690], "front"); ...
	fcn_VD_tireAnchors(vehicleParameters, [1341; 2682; 5690], "rear")];
for ith_anchor = 1:numel(anchors)
	curves = fcn_VD_tireFromAnchors(anchors(ith_anchor), "mfSimple", slipAngles, slipRatios);
	results = fcn_VD_tireMeasureAnchors(anchors(ith_anchor), curves);
	assert(all([results.Verdict] == "meets"), 'mfSimple misses an anchor at %.0f N', anchors(ith_anchor).NormalForce);
end

%% TEST case: the result: which anchors each model meets, front tire at its static load
figNum = 20002;
titleString = sprintf('TEST case: the anchor table, every model, front tire, 4086 N');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% One row per model; the columns are the 13 checks, in the order of
% fcn_VD_tireMeasureAnchors: zero, C_alpha, C_x, lateral peak, its slip,
% lateral sliding, longitudinal peak, its slip, longitudinal sliding,
% trail, moment zero crossing, steering trail, where the moment peaks
% (D217). m: meets; x: misses;
% p: no peak (still rising at the largest slip); z: no zero crossing;
% n: not modeled. The models are Sean's five (D203), their fits his grid
% (D201). If a model changes, this table changes; then the results file
% (Documents/Documentation_VDClass_TireAnchors.md) must be redone too.
expectedTable = [ ...
	"linear",           "m m m p p x p p x m z m p"; ...
	"saturatedLinear",  "m m m m x x m x x m z m x"; ...
	"dugoff",           "m m m p p m p p m m z m p"; ...   % textbook form (D245): rises toward sliding, no peak
	"mfSimple",         "m m m m m m m m m m m m m"; ...
	"brush",            "m m m m x m m m m m m m x"];   % missed: the cornering peak's slip and the moment's peak (D250, D255, D256)
verdictLetters = dictionary(["meets","misses","no peak","no zero crossing","not modeled"], ["m","x","p","z","n"]);
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
for ith_model = 1:size(expectedTable, 1)
	curves = fcn_VD_tireFromAnchors(anchor, expectedTable(ith_model, 1), slipAngles, slipRatios);
	results = fcn_VD_tireMeasureAnchors(anchor, curves);
	measuredLetters = strjoin(verdictLetters([results.Verdict]), " ");
	fprintf(1,'   %-16s %s\n', expectedTable(ith_model, 1), measuredLetters);
	assert(measuredLetters == expectedTable(ith_model, 2), 'Model %s: expected %s, measured %s', ...
		expectedTable(ith_model, 1), expectedTable(ith_model, 2), measuredLetters);
end

%% TEST case: a perfect curve meets everything; a wrong slope is caught
figNum = 20003;
titleString = sprintf('TEST case: the measurement itself');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curves = fcn_VD_tireFromAnchors(anchor, "mfSimple", slipAngles, slipRatios);
results = fcn_VD_tireMeasureAnchors(anchor, curves);
assert(abs(results(2).Measured - anchor.CorneringCoefficient) < 1E-3);
assert(abs(results(10).Measured - 0.030) < 1E-5);
assert(abs(results(12).Measured - (0.030 + vehicleParameters.SteeringMechanicalTrail)) < 1E-5);   % pneumatic + mechanical
% The same curves with the lateral force 10 percent too large: the slope
% and the peak miss, the slips do not move
curves.Fy = 1.10*curves.Fy;
results = fcn_VD_tireMeasureAnchors(anchor, curves);
assert(results(2).Verdict == "misses" && abs(results(2).RelativeError - 0.10) < 1E-3);
assert(results(4).Verdict == "misses" && results(5).Verdict == "meets");
% A looser tolerance lets the 10 percent pass
results = fcn_VD_tireMeasureAnchors(anchor, curves, Tolerance=0.12);
assert(results(2).Verdict == "meets");


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

curves = fcn_VD_tireFromAnchors(anchor, "dugoff", slipAngles, slipRatios);

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

resultsSlow = fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

resultsFast = fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=-1);
assert(isequaln(resultsFast, resultsSlow));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 20;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
	%% Slip angles without a zero
	badCurves = fcn_VD_tireFromAnchors(anchor, "linear", (0.01:0.01:0.5)', [0; -0.01; -0.02]);
	fcn_VD_tireMeasureAnchors(anchor, badCurves);

	%% Not the curves output
	fcn_VD_tireMeasureAnchors(anchor, struct('Fy', 1));

	%% A tolerance of zero
	fcn_VD_tireMeasureAnchors(anchor, curves, Tolerance=0);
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
