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
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_VD_deprecatedNames
%   % * 21 more old names: the single-track and double-track twins (W017),
%   %   and a case that each still gives the shared function's answer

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
newAnswer = fcn_VD_wheelsForcesToBody(wheelVariable, steeringAngles);
assert(isequal(oldAnswer, newAnswer));
assert(strcmp(warningID, 'VDClass:deprecatedName'));
assert(contains(warningText, 'fcn_VD_wheelsForcesToBody'));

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
assert(wrapperCount == 60, 'Expected 60 wrappers, found %d', wrapperCount);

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

%% TEST case: the twins' old names give the shared functions' answers
figNum = 20003;
titleString = sprintf('TEST case: the old names of the merged twins');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

previousWarning = warning('off', 'VDClass:deprecatedName');
road = struct('grade', 0.02, 'bank_angle', 0.03);
for modelName = {'st5dof', 'dt7dof'}
	N = 2 + 2*strcmp(modelName{1}, 'dt7dof');
	car = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, ...
		'Ca', 45000, 'Cx', 90000, 'contact_patch_length', 0.18, 'friction_ratio', 1);
	old = @(jobName) str2func(['fcn_VD_' modelName{1} jobName]);
	steering = 0.05*ones(N,1); slips = -0.02*(1:N)'; angles = 0.01*(1:N)'; loads = 3000 + 100*(1:N)'; mu = 0.7*ones(N,1); spin = 60 + (1:N)';
	assert(isequal(feval(old('SlipAngles'), 20, 0.3, 0.2, steering, car), fcn_VD_wheelsSlipAngles(20, 0.3, 0.2, steering, car)));
	assert(isequal(feval(old('WheelSlips'), 20, 0.3, 0.2, spin, steering, car), fcn_VD_wheelsSlipRatios(20, 0.3, 0.2, spin, steering, car)));
	assert(isequal(feval(old('NormalForces'), [-3; 1], car, road, 'longitudinal'), fcn_VD_wheelsNormalForces([-3; 1], car, road, 'longitudinal', NumberOfWheels=N)));
	assert(isequal(feval(old('CombinedSlips'), angles, slips), fcn_VD_tireBrushCombinedSlips(angles, slips)));
	forces = fcn_VD_tireBrushForces(angles, slips, loads, mu, car);
	assert(isequal(feval(old('TireForcesBrush'), angles, slips, loads, mu, car), forces));
	moments = fcn_VD_tireBrushAligningMoments(angles, loads, mu, car, slips);
	assert(isequal(feval(old('AligningMomentsBrush'), angles, loads, mu, car, slips), moments));
	assert(isequaln(feval(old('EstimateFrictionCoefficient'), angles, loads, moments, car, slips), fcn_VD_tireBrushFrictionFromMoment(angles, loads, moments, slips, car)));
	assert(isequaln(feval(old('EstimateFrictionCoefficient'), angles, loads, moments, car), fcn_VD_tireBrushFrictionFromMoment(angles, loads, moments, [], car)));
	assert(isequal(feval(old('Wheel2BodyCoordinates'), forces, steering), fcn_VD_wheelsForcesToBody(forces, steering)));
	accelerations = fcn_VD_wheelsBodyAcceleration(forces, zeros(N,1), steering, car, road);
	assert(isequal(feval(old('ForceEquation'), forces, zeros(N,1), steering, car, road), accelerations));
	assert(isequal(feval(old('StateEquation'), 0, [20; 0.3; 0.2; spin], accelerations), fcn_VD_wheelsStateEquation(0, [20; 0.3; 0.2; spin], accelerations)));
end
assert(isequal(fcn_VD_dt7dofWheelVelocities(20, 0.3, 0.2, car), fcn_VD_wheelsVelocities(20, 0.3, 0.2, 4, car)));
warning(previousWarning);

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
