% script_test_fcn_VD_tireGeometryFromSidewall.m
% tests fcn_VD_tireGeometryFromSidewall.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireGeometryFromSidewall
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireGeometryFromSidewall
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireGeometryFromSidewall
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: 2013 Prius, front and rear wheels
figNum = 10001;
titleString = sprintf('DEMO case: 2013 Prius tires, front and rear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Static wheel loads from the CG position (a = 1.07 m, b = 1.63 m, L = 2.7 m)
psiToPa = 6894.76;
wheelLoads = 1380*9.81*[1.63; 1.07]/2.7/2;
tireGeometry = fcn_VD_tireGeometryFromSidewall('P195/65R15 89S', wheelLoads, [35; 33]*psiToPa, WheelMass=16.56, FigNum=figNum);

% Check variable types
assert(isstruct(tireGeometry));

% Check variable sizes
assert(isequal(size(tireGeometry.ContactPatchLength), [2 1]));
assert(isscalar(tireGeometry.UnloadedRadius));

% Check variable values (hand calculation in README "Vehicle and road parameters" B)
fprintf(1,'   R0 %.4f m; patch %.1f / %.1f mm; loaded R %.4f / %.4f m; rolling R %.4f / %.4f m; Iw %.3f kg-m^2\n', ...
	tireGeometry.UnloadedRadius, 1000*tireGeometry.ContactPatchLength, tireGeometry.LoadedRadius, ...
	tireGeometry.EffectiveRollingRadius, tireGeometry.WheelSpinInertia);
assert(abs(tireGeometry.UnloadedRadius - 0.31725) < 1E-9);
assert(max(abs(1000*tireGeometry.ContactPatchLength - [86.8; 60.5])) < 0.1);
assert(abs(tireGeometry.WheelSpinInertia - 0.833) < 0.001);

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

%% TEST case: different ways of writing the markings read the same
figNum = 20001;
titleString = sprintf('TEST case: marking formats');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

reference = fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5);
% (The markings are read by fcn_PlotTire_parseTireSidewallCode, D057; it
% does not read 'ZR' or a space before the R, so those are not tried.)
for markings = {'P195/65R15 89S', 'p195/65r15', 'LT195/65R15', "195/65R15"}
	thisGeometry = fcn_VD_tireGeometryFromSidewall(markings{1}, 4000, 2.4E5);
	assert(isequaln(thisGeometry, reference));   % isequaln: WheelSpinInertia is NaN in both
end
% A different tire: 215/45R17
otherTire = fcn_VD_tireGeometryFromSidewall('215/45R17 87W', 4000, 2.4E5);
assert(abs(otherTire.UnloadedRadius - (17*0.0254/2 + 0.45*0.215)) < 1E-12);

%% TEST case: patch area times pressure holds up the load
figNum = 20002;
titleString = sprintf('TEST case: force balance on the patch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loads = [2000; 4000; 6000];
pressure = 2.2E5;
tireGeometry = fcn_VD_tireGeometryFromSidewall('205/55R16', loads, pressure);
assert(max(abs(tireGeometry.ContactPatchArea*pressure - loads)) < 1E-9);
assert(max(abs(tireGeometry.ContactPatchLength.*tireGeometry.ContactPatchWidth - tireGeometry.ContactPatchArea)) < 1E-12);
% More load: longer patch, more deflection, smaller loaded radius
assert(all(diff(tireGeometry.ContactPatchLength) > 0));
assert(all(diff(tireGeometry.LoadedRadius) < 0));

%% TEST case: the radii are in order: loaded < rolling < unloaded
figNum = 20003;
titleString = sprintf('TEST case: radii in order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

tireGeometry = fcn_VD_tireGeometryFromSidewall('195/65R15', [3000; 5000], [2.4E5; 2.4E5]);
assert(all(tireGeometry.LoadedRadius < tireGeometry.EffectiveRollingRadius));
assert(all(tireGeometry.EffectiveRollingRadius < tireGeometry.UnloadedRadius));
% Chord geometry: (l/2)^2 + loaded^2 = R0^2
assert(max(abs((tireGeometry.ContactPatchLength/2).^2 + tireGeometry.LoadedRadius.^2 - tireGeometry.UnloadedRadius^2)) < 1E-12);
% No WheelMass: no inertia
assert(isnan(tireGeometry.WheelSpinInertia));

%% TEST case: a narrower tread makes a longer patch
figNum = 20004;
titleString = sprintf('TEST case: TreadWidthFraction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fullWidth = fcn_VD_tireGeometryFromSidewall('195/65R15', 4086, 35*6894.76);
narrowTread = fcn_VD_tireGeometryFromSidewall('195/65R15', 4086, 35*6894.76, TreadWidthFraction=0.8);
assert(abs(narrowTread.ContactPatchLength - fullWidth.ContactPatchLength/0.8) < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_tireGeometryFromSidewall('not a tire', 4000, 2.4E5); ...
	@() fcn_VD_tireGeometryFromSidewall(195, 4000, 2.4E5); ...
	@() fcn_VD_tireGeometryFromSidewall('195/65R15', [4000 4000], 2.4E5); ...
	@() fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, -1); ...
	@() fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 35); ...                 % psi given as Pa: patch too long
	@() fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5, TreadWidthFraction=1.5)};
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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

tireGeometry = fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5, FigNum=[]);
assert(isstruct(tireGeometry));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

tireGeometry = fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5, FigNum=-1);
assert(isstruct(tireGeometry));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	tireGeometry = fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	tireGeometry = fcn_VD_tireGeometryFromSidewall('195/65R15', 4000, 2.4E5, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% Markings that are not a tire size error
	fcn_VD_tireGeometryFromSidewall('not a tire', 4000, 2.4E5);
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
