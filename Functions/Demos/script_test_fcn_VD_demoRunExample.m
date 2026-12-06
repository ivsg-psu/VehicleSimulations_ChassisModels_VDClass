% script_test_fcn_VD_demoRunExample.m
% tests fcn_VD_demoRunExample: the list of demos the menu in
% script_demo_VD.m is built from; printing an example's commands; running
% them in the base workspace; demos not built yet run nothing (W033, D071,
% D072).
%
% Run it from the repo's root folder: the demos load files from Data.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoRunExample
%   % * First write (W033 round 1)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% DEMO case: the list of demos, as the menu shows it
figNum = 10001;
titleString = sprintf('DEMO case: the list of demos, as the menu shows it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

examples = fcn_VD_demoRunExample('examples');
for ith_example = 1:numel(examples)
	if examples(ith_example).IsBuilt
		builtText = '';
	else
		builtText = ' (coming)';
	end
	fprintf(1, '   %2d  %-12s %-20s %s%s\n', ith_example, examples(ith_example).Group, ...
		examples(ith_example).Name, examples(ith_example).Title, builtText);
end
assert(isstruct(examples) && numel(examples) >= 1);

%% Code tests start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____          _        _______        _
%  / ____|        | |      |__   __|      | |
% | |     ___   __| | ___     | | ___  ___| |_ ___
% | |    / _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | |___| (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  \_____\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% TEST case: every demo has a unique name, a group, a title and a description
figNum = 20001;
titleString = sprintf('TEST case: every demo has a unique name, a group, a title and a description');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

examples = fcn_VD_demoRunExample('examples');
names = {examples.Name};
assert(numel(unique(names)) == numel(names));
assert(~any(ismember(names, {'examples', 'last'})));   % the reserved words
for ith_example = 1:numel(examples)
	thisExample = examples(ith_example);
	assert(any(thisExample.Group == ["newUsers" "programmers"]));
	assert(~isempty(thisExample.Title) && ~isempty(thisExample.Description));
	assert(islogical(thisExample.IsBuilt) && islogical(thisExample.IsInteractive));
	% Built: has commands; not built: has none
	assert(thisExample.IsBuilt == ~isempty(thisExample.Commands));
end
% New users first (D029)
groupOrder = double([examples.Group] == "programmers");
assert(issorted(groupOrder));
% The demos that exist, and W042's entry, are on the list and built
for builtName = ["steeringControllers" "brakeAndSwerve" "lowFrictionPatch" "maneuverEnvelopes" "lastChance" "vehicleParameters"]
	assert(examples(strcmp(names, builtName)).IsBuilt);
end
% Every script a demo runs by name exists
for ith_example = 1:numel(examples)
	for ith_line = 1:numel(examples(ith_example).Commands)
		thisLine = strtrim(examples(ith_example).Commands{ith_line});
		if startsWith(thisLine, 'script_')
			assert(isfile(strrep(thisLine, ';', '.m')), 'Missing script: %s', thisLine);
		end
	end
end

%% TEST case: no demo writes to the committed vehicle file
figNum = 20002;
titleString = sprintf('TEST case: no demo writes to the committed vehicle file');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The vehicle-parameter demo opens its menu on a copy in tempdir, and the
% copy is what it hands to fcn_VD_getStudentVehicle (which saves its file)
thisExample = examples(strcmp(names, 'vehicleParameters'));
allCommands = strjoin(thisExample.Commands, newline);
assert(thisExample.IsInteractive);
assert(contains(allCommands, 'tempdir') && contains(allCommands, 'copyfile'));
assert(contains(allCommands, 'fcn_VD_getStudentVehicle(demoVehicleFile'));
% No demo saves anything into Data
for ith_example = 1:numel(examples)
	allCommands = strjoin(examples(ith_example).Commands, newline);
	assert(~contains(allCommands, 'save('), 'Demo %s saves a file', examples(ith_example).Name);
end

%% TEST case: printing only shows the commands and runs nothing
figNum = 20003;
titleString = sprintf('TEST case: printing only shows the commands and runs nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

evalin('base', 'clear gapEither');
[~, echoText] = fcn_VD_demoRunExample('lastChance', Run=false);
assert(contains(echoText, 'fcn_VD_maneuverEnvelopesPointOfNoReturn'));
assert(contains(echoText, examples(strcmp(names, 'lastChance')).Title));
assert(~evalin('base', 'exist(''gapEither'', ''var'')'));

% 'last' gives the same text again
[~, lastText] = fcn_VD_demoRunExample('last');
assert(isequal(lastText, echoText));

%% TEST case: a demo not built yet says so and runs nothing
figNum = 20004;
titleString = sprintf('TEST case: a demo not built yet says so and runs nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

notBuilt = examples(~[examples.IsBuilt]);
assert(~isempty(notBuilt));
[~, echoText] = fcn_VD_demoRunExample(notBuilt(1).Name);
assert(contains(echoText, 'coming'));

%% TEST case: the last-chance demo runs by itself and gives step 8's numbers
figNum = 20005;
titleString = sprintf('TEST case: the last-chance demo runs by itself (W042)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_VD_demoRunExample('lastChance');
gapEither = evalin('base', 'gapEither');
gapBraking = evalin('base', 'gapBraking');
gapSteering = evalin('base', 'gapSteering');
assert(isequal(size(gapEither), [2 18]));
assert(all(isfinite(gapEither), 'all'));
% The last chance is the closer of the two ways out
assert(max(abs(gapEither - min(gapBraking, gapSteering)), [], 'all') < 1E-9);
% Wet needs more room than dry at every speed
assert(all(gapEither(2,:) >= gapEither(1,:) - 1E-9));
close(8);

% (The demo scripts themselves, script_demo_VD_*.m, are not run here: all
% four together take about 5 minutes. Each is run as a whole in the full
% test run; test 20001 checks that every script a demo names exists.)

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% FAST mode: FigNum=-1 gives the same list and the same text, printed nowhere
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
assert(isequal(fcn_VD_demoRunExample('examples'), fcn_VD_demoRunExample('examples', FigNum=-1)));
[~, slowText] = fcn_VD_demoRunExample('maneuvers', Run=false);
[~, fastText] = fcn_VD_demoRunExample('maneuvers', Run=false, FigNum=-1);
assert(isequal(slowText, fastText));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)

%% Fail conditions
if 1==0
	%% An unknown demo
	fcn_VD_demoRunExample('noSuchDemo');
	%% Not text
	fcn_VD_demoRunExample(3);
end

%% Functions follow
