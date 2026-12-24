% script_test_fcn_VD_tireMagicFormulaCoefficientsMF52.m
% tests fcn_VD_tireMagicFormulaCoefficientsMF52.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireMagicFormulaCoefficientsMF52
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormulaCoefficientsMF52
%   % * First write (W077)

% TO-DO:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu
% - A full published parameter set (Pacejka's book, Appendix 3) when
%   available, with a figure reproduced from it as a check.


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

%% DEMO case: MF 5.2 at three loads
figNum = 10001;
titleString = sprintf('DEMO case: MF 5.2 load form at 2, 4 and 6 kN (Fx: TNO 2013 fitted set; Fy: Racer example)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[longitudinalSet, lateralSet] = fcn_INTERNAL_exampleSets();
slipAngles = (-0.3:0.0025:0.3)';
slipPercent = [(-100:1:-1)'; 0; (1:1:99)'];
kappa = slipPercent/100;
traction = slipPercent > 0;
kappa(traction) = (slipPercent(traction)/100)./(1 - slipPercent(traction)/100);
loads = [2000 4000 6000];
tireCurves = struct('Name', {}, 'SlipAngle', {}, 'FyOverFz', {}, 'MzOverFzPatch', {}, 'SlipPercent', {}, 'FxOverFz', {}, 'LineStyle', {});
for ith_load = 1:numel(loads)
	thisLoad = loads(ith_load);
	longitudinal = fcn_VD_tireMagicFormulaCoefficientsMF52(thisLoad, longitudinalSet, "longitudinal");
	lateral = fcn_VD_tireMagicFormulaCoefficientsMF52(thisLoad, lateralSet, "lateral");
	tireCurves(ith_load).Name = sprintf('Fz = %.0f kN', thisLoad/1000);
	tireCurves(ith_load).SlipAngle = slipAngles;
	% The lateral set is in adapted ISO (PKY1 < 0): Y is already Fy
	tireCurves(ith_load).FyOverFz = fcn_VD_tireMagicFormula(slipAngles, lateral, Stage=3)/thisLoad;
	tireCurves(ith_load).MzOverFzPatch = [];
	tireCurves(ith_load).SlipPercent = slipPercent;
	tireCurves(ith_load).FxOverFz = fcn_VD_tireMagicFormula(kappa, longitudinal, Stage=3)/thisLoad;
	tireCurves(ith_load).LineStyle = '-';
end
plotHandles = fcn_VD_plotTireCurves(tireCurves, Title=titleString, FigNum=figNum);
assert(isequal(get(gcf,'Number'),figNum));
assert(numel(plotHandles.Lines) == 3);
% Load sensitivity: the peak of Fx/Fz falls as the load rises (PDX2 < 0),
% and ISO signs hold (positive slip angle, negative Fy)
peakFriction = arrayfun(@(ith) max(abs(tireCurves(ith).FxOverFz)), 1:3);
assert(all(diff(peakFriction) < 0));
for ith_load = 1:3
	assert(all(tireCurves(ith_load).FyOverFz(slipAngles > 0) < 0));
end
fprintf(1,'   peak Fx/Fz at 2, 4, 6 kN: %.3f, %.3f, %.3f\n', peakFriction);


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: at the nominal load (dfz = 0) the factors are the first coefficients
figNum = 20001;
titleString = sprintf('TEST case: nominal load');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[longitudinalSet, ~] = fcn_INTERNAL_exampleSets();
Fz0 = longitudinalSet.FNOMIN;
coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(Fz0, longitudinalSet, "longitudinal");
assert(coefficients.C == longitudinalSet.PCX1);
assert(abs(coefficients.D - longitudinalSet.PDX1*Fz0) < 1E-9);
assert(abs(coefficients.B*coefficients.C*coefficients.D - longitudinalSet.PKX1*Fz0) < 1E-9);
assert(abs(coefficients.E - longitudinalSet.PEX1) < 1E-12);
assert(abs(coefficients.Sh - longitudinalSet.PHX1) < 1E-12);
assert(coefficients.Sv == 0);   % PVX1, PVX2 not given: zero

%% TEST case: load sensitivity, by hand, at 1.5 times the nominal load
figNum = 20002;
titleString = sprintf('TEST case: load sensitivity by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

Fz = 1.5*Fz0;
dfz = 0.5;
coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(Fz, longitudinalSet, "longitudinal");
assert(abs(coefficients.D - (longitudinalSet.PDX1 + longitudinalSet.PDX2*dfz)*Fz) < 1E-9);
assert(abs(coefficients.B*coefficients.C*coefficients.D - Fz*(longitudinalSet.PKX1 + longitudinalSet.PKX2*dfz)) < 1E-9);
expectedE = longitudinalSet.PEX1 + longitudinalSet.PEX2*dfz + longitudinalSet.PEX3*dfz^2;
assert(abs(coefficients.E - expectedE) < 1E-12);
assert(abs(coefficients.Sh - (longitudinalSet.PHX1 + longitudinalSet.PHX2*dfz)) < 1E-12);

%% TEST case: the cornering stiffness peaks at PKY2 x Fz0, at PKY1 x Fz0
figNum = 20003;
titleString = sprintf('TEST case: cornering stiffness against load');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, lateralSet] = fcn_INTERNAL_exampleSets();
someLoads = (500:100:20000)';
stiffness = zeros(size(someLoads));
for ith_load = 1:numel(someLoads)
	coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(someLoads(ith_load), lateralSet, "lateral");
	stiffness(ith_load) = coefficients.B*coefficients.C*coefficients.D;
end
[largestStiffness, largestIndex] = max(abs(stiffness));
assert(abs(largestStiffness - abs(lateralSet.PKY1)*lateralSet.FNOMIN) < 1);
assert(abs(someLoads(largestIndex) - lateralSet.PKY2*lateralSet.FNOMIN) <= 100);
assert(all(stiffness < 0));   % adapted ISO: PKY1 < 0

%% TEST case: E is kept below 1
figNum = 20004;
titleString = sprintf('TEST case: E limiter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

limitedSet = longitudinalSet;
limitedSet.PEX1 = 5;
coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(Fz0, limitedSet, "longitudinal");
assert(coefficients.E < 1 && coefficients.E > 0.999);
% and the curve can still be drawn
fcn_VD_tireMagicFormula((-0.2:0.01:0.2)', coefficients, Stage=3);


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

%% Basic fast mode - FigNum=-1 gives the same values
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
[longitudinalSet, ~] = fcn_INTERNAL_exampleSets();
normalCoefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(5000, longitudinalSet, "longitudinal");
fastCoefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(5000, longitudinalSet, "longitudinal", FigNum=-1);
assert(isequal(normalCoefficients, fastCoefficients));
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
	% The slip-sign term is not supported yet
	[longitudinalSet, ~] = fcn_INTERNAL_exampleSets();
	longitudinalSet.PEX4 = 0.1;
	fcn_VD_tireMagicFormulaCoefficientsMF52(4000, longitudinalSet, "longitudinal");

	% A lateral set without PKY2
	fcn_VD_tireMagicFormulaCoefficientsMF52(4000, struct('FNOMIN', 4000, 'PCY1', 1.3, 'PDY1', 1, 'PKY1', -20), "lateral");

	% An unknown kind
	fcn_VD_tireMagicFormulaCoefficientsMF52(4000, longitudinalSet, "moment");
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

%% fcn_INTERNAL_exampleSets
function [longitudinalSet, lateralSet] = fcn_INTERNAL_exampleSets()
% Longitudinal: the fitted pure-longitudinal set in the TNO 2013
% presentation (A. Schmeitz, "MF-Tyre/MF-Swift", its fitting example),
% as read by Claude on 2026-12-09. PKX3, PVX1, PVX2 are not given there:
% zero here.
longitudinalSet = struct('FNOMIN', 4000, ...
	'PCX1', 1.5676, 'PDX1', 1.1887, 'PDX2', -0.0665, ...
	'PEX1', 0.1620, 'PEX2', -0.1578, 'PEX3', 0.1532, ...
	'PHX1', -0.0153, 'PHX2', -0.0024, ...
	'PKX1', 21.13, 'PKX2', 0.3673);
% Lateral: the example extract on the Racer page (PCY1, PDY1, PKY1,
% PKY2). Its nominal load is not given; 4000 N is assumed (E), the same
% as the TNO set. An illustration, not a fitted tire.
lateralSet = struct('FNOMIN', 4000, 'PCY1', 1.34, 'PDY1', 1.04, 'PKY1', -25.0, 'PKY2', 2.71);
end % Ends fcn_INTERNAL_exampleSets
