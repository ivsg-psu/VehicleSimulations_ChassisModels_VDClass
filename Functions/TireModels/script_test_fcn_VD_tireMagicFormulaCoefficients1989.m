% script_test_fcn_VD_tireMagicFormulaCoefficients1989.m
% tests fcn_VD_tireMagicFormulaCoefficients1989.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireMagicFormulaCoefficients1989
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormulaCoefficients1989
%   % * First write (W077)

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

%% DEMO case: the 1989 form at three loads
figNum = 10001;
titleString = sprintf('DEMO case: 1989 load form at 2, 4 and 6 kN (Fx: Racer''s example b0..b10; Fy: illustration a0..a8)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[bCoefficients, aCoefficients] = fcn_INTERNAL_exampleSets();
slipAngles = (-0.3:0.0025:0.3)';                     % rad, for the plot
slipPercent = [(-100:1:-1)'; 0; (1:1:99)'];          % the plot's percent slip
kappa = slipPercent/100;
traction = slipPercent > 0;
kappa(traction) = (slipPercent(traction)/100)./(1 - slipPercent(traction)/100);
loads = [2000 4000 6000];
tireCurves = struct('Name', {}, 'SlipAngle', {}, 'FyOverFz', {}, 'MzOverFzPatch', {}, 'SlipPercent', {}, 'FxOverFz', {}, 'LineStyle', {});
for ith_load = 1:numel(loads)
	thisLoad = loads(ith_load);
	lateral = fcn_VD_tireMagicFormulaCoefficients1989(thisLoad, aCoefficients, "lateral");
	longitudinal = fcn_VD_tireMagicFormulaCoefficients1989(thisLoad, bCoefficients, "longitudinal");
	tireCurves(ith_load).Name = sprintf('Fz = %.0f kN', thisLoad/1000);
	tireCurves(ith_load).SlipAngle = slipAngles;
	% The 1989 form takes degrees and percent (100 x slip ratio). ISO: Fy = -Y
	tireCurves(ith_load).FyOverFz = -fcn_VD_tireMagicFormula(slipAngles*180/pi, lateral, Stage=3)/thisLoad;
	tireCurves(ith_load).MzOverFzPatch = [];
	tireCurves(ith_load).SlipPercent = slipPercent;
	tireCurves(ith_load).FxOverFz = fcn_VD_tireMagicFormula(100*kappa, longitudinal, Stage=3)/thisLoad;
	tireCurves(ith_load).LineStyle = '-';
end
plotHandles = fcn_VD_plotTireCurves(tireCurves, Title=titleString, FigNum=figNum);
assert(isequal(get(gcf,'Number'),figNum));
assert(numel(plotHandles.Lines) == 3);
% Racer's b set has b1 = 0 (no load sensitivity in the peak, as the Racer
% page notes), so the peak of Fx/Fz is b2/1000 at every load
for ith_load = 1:3
	assert(abs(max(abs(tireCurves(ith_load).FxOverFz)) - bCoefficients(3)/1000) < 1E-3);
end
% The illustration a set: the cornering coefficient (stiffness / load)
% falls as the load rises (a sine in the load, not a straight line)
corneringCoefficients = zeros(3,1);
for ith_load = 1:3
	lateral = fcn_VD_tireMagicFormulaCoefficients1989(loads(ith_load), aCoefficients, "lateral");
	corneringCoefficients(ith_load) = lateral.B*lateral.C*lateral.D*180/pi/loads(ith_load);   % per rad
end
assert(all(diff(corneringCoefficients) < 0));
fprintf(1,'   cornering coefficient at 2, 4, 6 kN: %.2f, %.2f, %.2f per rad\n', corneringCoefficients);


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

%% TEST case: longitudinal, by hand (Racer's example set at 4 kN)
figNum = 20001;
titleString = sprintf('TEST case: longitudinal by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[bCoefficients, ~] = fcn_INTERNAL_exampleSets();
coefficients = fcn_VD_tireMagicFormulaCoefficients1989(4000, bCoefficients, "longitudinal");
assert(coefficients.C == 1.65);
assert(abs(coefficients.D - 1688*4) < 1E-9);           % (b1 Fz + b2) Fz, Fz in kN
assert(abs(coefficients.B - 229*4/(1.65*1688*4)) < 1E-12);
assert(coefficients.E == -10);
assert(coefficients.Sh == 0 && coefficients.Sv == 0);

%% TEST case: lateral, by hand
figNum = 20002;
titleString = sprintf('TEST case: lateral by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

aCoefficients = [1.3 -2 1100 800 2 0.2 0.01 -0.1 0.5];
Fz = 5;   % kN
coefficients = fcn_VD_tireMagicFormulaCoefficients1989(Fz*1000, aCoefficients, "lateral");
expectedD = -2*Fz^2 + 1100*Fz;
expectedBCD = 800*sin(2*atan(0.2*Fz));
assert(abs(coefficients.D - expectedD) < 1E-9);
assert(abs(coefficients.B*coefficients.C*coefficients.D - expectedBCD) < 1E-9);
assert(abs(coefficients.E - (0.01*Fz^2 - 0.1*Fz + 0.5)) < 1E-12);

%% TEST case: moment, by hand (zero camber)
figNum = 20003;
titleString = sprintf('TEST case: moment by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

cCoefficients = (0:17)/10;   % c_n = n/10, every term different
cCoefficients(1) = 2.4;      % c0, the shape factor
Fz = 3;   % kN
coefficients = fcn_VD_tireMagicFormulaCoefficients1989(Fz*1000, cCoefficients, "moment");
c = @(n) cCoefficients(n+1);
assert(coefficients.C == 2.4);
assert(abs(coefficients.D - (c(1)*Fz^2 + c(2)*Fz)) < 1E-12);
assert(abs(coefficients.B*coefficients.C*coefficients.D - (c(3)*Fz^2 + c(4)*Fz)*exp(-c(5)*Fz)) < 1E-12);
assert(abs(coefficients.E - (c(7)*Fz^2 + c(8)*Fz + c(9))) < 1E-12);
assert(abs(coefficients.Sh - (c(12)*Fz + c(13))) < 1E-12);
assert(abs(coefficients.Sv - (c(16)*Fz + c(17))) < 1E-12);

%% TEST case: no peak gives B = 0 and a zero curve
figNum = 20004;
titleString = sprintf('TEST case: zero peak');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

coefficients = fcn_VD_tireMagicFormulaCoefficients1989(4000, zeros(1,11), "longitudinal");
assert(coefficients.B == 0);
assert(all(fcn_VD_tireMagicFormula((-10:10)', coefficients) == 0));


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
[bCoefficients, ~] = fcn_INTERNAL_exampleSets();
normalCoefficients = fcn_VD_tireMagicFormulaCoefficients1989(4000, bCoefficients, "longitudinal");
fastCoefficients = fcn_VD_tireMagicFormulaCoefficients1989(4000, bCoefficients, "longitudinal", FigNum=-1);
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
	% Too few coefficients for the kind
	fcn_VD_tireMagicFormulaCoefficients1989(4000, zeros(1,9), "longitudinal");

	% An unknown kind
	fcn_VD_tireMagicFormulaCoefficients1989(4000, zeros(1,9), "vertical");

	% A load of zero
	fcn_VD_tireMagicFormulaCoefficients1989(0, zeros(1,9), "lateral");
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
function [bCoefficients, aCoefficients] = fcn_INTERNAL_exampleSets()
% b0..b10: the example values on the Racer page (from Genta's book, a
% Ferrari). Peak friction b2/1000 = 1.688, a race tire.
bCoefficients = [1.65 0 1688 0 229 0 0 0 -10 0 0];
% a0..a8: ILLUSTRATION values, not a published set. Chosen so that at the
% Prius front wheel load (4.09 kN) the peak is friction 1.0 and the
% stiffness is the Prius file's 10.2 per rad (727 N per degree), with the
% stiffness at its largest near 6 kN (a4 = 2, a5 = 1/6) and E = -1.
aCoefficients = [1.3 0 1000 769 2 1/6 0 0 -1];
end % Ends fcn_INTERNAL_exampleSets
