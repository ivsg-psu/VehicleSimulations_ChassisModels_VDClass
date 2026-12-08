% script_test_VD_deprecatedNames.m
% tests the old-name wrappers in Functions/DEPRECATED (W043, D066): each
% file marked "OLD NAME, kept so old code still runs" must call a function
% that exists, warn once with the ID VDClass:deprecatedName, and give the
% same answer as the new name.
% The list of old and new names is in
% Documents/Documentation_VDClass_Renames.md (sections 4 and 7); this test
% finds the wrappers by scanning, so it needs no copy of that list.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_VD_deprecatedNames
%   % * First write (W043, D066)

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
%% DEMO case: an old name still works, and says what it became
figNum = 10001;
titleString = sprintf('DEMO case: an old name still works, and says what it became');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear fcn_VD_dtWheel2BodyCoordinates   % resets its warn-once flag
wheelVariable = [1 2; 3 4; 5 6; 7 8];
steeringAngles = [0.1; 0.1; 0; 0];
lastwarn('');
oldAnswer = fcn_VD_dtWheel2BodyCoordinates(wheelVariable, steeringAngles);
[warningText, warningID] = lastwarn;
newAnswer = fcn_VD_dt7dofWheel2BodyCoordinates(wheelVariable, steeringAngles);
assert(isequal(oldAnswer, newAnswer));
assert(strcmp(warningID, 'VDClass:deprecatedName'));
assert(contains(warningText, 'fcn_VD_dt7dofWheel2BodyCoordinates'));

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
%% TEST case: every wrapper calls a function that exists, and nothing else
figNum = 20001;
titleString = sprintf('TEST case: every wrapper calls a function that exists');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

thisFolder = fileparts(which('script_test_VD_deprecatedNames'));
listing = dir(fullfile(thisFolder, 'fcn_VD_*.m'));
wrapperCount = 0;
for ith_file = 1:numel(listing)
	wrapperText = fileread(fullfile(listing(ith_file).folder, listing(ith_file).name));
	if ~contains(wrapperText, 'OLD NAME, kept so old code still runs'), continue, end
	wrapperCount = wrapperCount + 1;
	[~, oldName] = fileparts(listing(ith_file).name);
	newName = regexp(wrapperText, '\[varargout\{1:nargout\}\] = (fcn_VD_\w+)\(', 'tokens', 'once');
	assert(~isempty(newName), '%s: no call found', oldName);
	assert(exist(newName{1}, 'file') == 2, '%s calls %s, which is not on the path', oldName, newName{1});
	assert(~strcmp(fileparts(which(newName{1})), thisFolder), '%s calls %s, which is itself in DEPRECATED', oldName, newName{1});
	assert(contains(wrapperText, 'VDClass:deprecatedName'), '%s: wrong warning ID', oldName);
	assert(strcmp(fileparts(which(oldName)), thisFolder), '%s is shadowed by another file on the path', oldName);
end
assert(wrapperCount == 39, 'Expected 39 wrappers, found %d', wrapperCount);

%% TEST case: the warning comes once, not on every call
figNum = 20002;
titleString = sprintf('TEST case: the warning comes once, not on every call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear fcn_VD_dtWheel2BodyCoordinates
lastwarn('');
fcn_VD_dtWheel2BodyCoordinates(wheelVariable, steeringAngles);
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'VDClass:deprecatedName'));
lastwarn('');
fcn_VD_dtWheel2BodyCoordinates(wheelVariable, steeringAngles);
[~, warningID] = lastwarn;
assert(isempty(warningID));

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
% (none: wrappers have no FigNum)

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
	% (none: a wrapper passes its inputs on, so the new function's own
	% tests cover bad inputs)
end

%% Functions follow
