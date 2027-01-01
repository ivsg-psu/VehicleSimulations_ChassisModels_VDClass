% script_test_fcn_VD_roadFrictionColormap.m
% tests fcn_VD_roadFrictionColormap: the colors look like the road (dry
% grey, wet blue-grey, snow white-blue, ice almost white but not white),
% they are pinned to the friction table, and they change smoothly (W048;
% Sean's ASIDE 2026-12-05 14:03).

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadFrictionColormap
%   % * First write (W048)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadFrictionColormap
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

muDry = fcn_VD_roadFrictionCoefficient('dry');
muWet = fcn_VD_roadFrictionCoefficient('wet');
muSnow = fcn_VD_roadFrictionCoefficient('snow');
muIce = fcn_VD_roadFrictionCoefficient('ice');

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
% Figures start with 1 (1XXXXXX: DEMO cases)
%% DEMO case: the colormap, with each surface marked
figNum = 10001;
titleString = sprintf('DEMO case: the colormap, with each surface marked');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

colorMap = fcn_VD_roadFrictionColormap(FigNum=figNum);
assert(isequal(size(colorMap), [256 3]));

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
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: each surface gets a color that looks like it
figNum = 20001;
titleString = sprintf('TEST case: each surface gets a color that looks like it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, colors] = fcn_VD_roadFrictionColormap(FrictionValues=[muDry muWet muSnow muIce]);
dryColor = colors(1,:); wetColor = colors(2,:); snowColor = colors(3,:); iceColor = colors(4,:);
% Dry: grey (red, green, blue within 0.05 of each other) and dark
assert(max(dryColor) - min(dryColor) < 0.05 && mean(dryColor) < 0.5);
% Wet: dark, and clearly bluer than it is red
assert(mean(wetColor) < 0.55 && wetColor(3) - wetColor(1) > 0.2);
% Snow: light, and blue shows
assert(mean(snowColor) > 0.75 && snowColor(3) - snowColor(1) > 0.2);
% Ice: almost white, barely blue, but NOT pure white
assert(mean(iceColor) > 0.9 && ~isequal(iceColor, [1 1 1]) && iceColor(3) - iceColor(1) < 0.15 && iceColor(3) > iceColor(1));

%% TEST case: lower friction is always lighter (smooth, one direction)
figNum = 20002;
titleString = sprintf('TEST case: lower friction is always lighter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

colorMap = fcn_VD_roadFrictionColormap(NumberOfColors=101);
brightness = mean(colorMap, 2);
assert(all(diff(brightness) <= 1e-12));   % never gets lighter as mu grows
assert(all(abs(diff(colorMap)) < 0.05, 'all'));   % no jumps between neighbors

%% TEST case: values outside the limits get the end colors; any shape of values
figNum = 20003;
titleString = sprintf('TEST case: values outside the limits get the end colors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[colorMap, colors] = fcn_VD_roadFrictionColormap(FrictionValues=[-0.2 0; 1 1.5]);
assert(isequal(size(colors), [4 3]));
% Rows follow FrictionValues(:), column by column: -0.2, 1, 0, 1.5
assert(isequal(colors(1,:), colorMap(1,:)) && isequal(colors(3,:), colorMap(1,:)));     % -0.2 and 0
assert(isequal(colors(2,:), colorMap(end,:)) && isequal(colors(4,:), colorMap(end,:)));  % 1 and 1.5

% Other limits: the colormap spans them
colorMap = fcn_VD_roadFrictionColormap(FrictionLimits=[0 0.5], NumberOfColors=11);
[~, wetColor] = fcn_VD_roadFrictionColormap(FrictionValues=0.5);
assert(max(abs(colorMap(end,:) - wetColor)) < 0.05);   % top row near mu 0.5 (wet is 0.45)

%% TEST case: the anchor table follows the friction table
figNum = 20004;
titleString = sprintf('TEST case: the anchor table follows the friction table');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, anchorTable] = fcn_VD_roadFrictionColormap();
assert(anchorTable.Mu(anchorTable.Surface=="dry") == muDry);
assert(anchorTable.Mu(anchorTable.Surface=="ice") == muIce);
assert(all(diff(anchorTable.Mu) > 0));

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
% Figures start with 8 (8XXXXXX: FAST cases)
%% FAST mode: FigNum=-1 gives the same colors and no plot
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
assert(isequal(fcn_VD_roadFrictionColormap(), fcn_VD_roadFrictionColormap(FigNum=-1)));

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
	%% Limits the wrong way round
	fcn_VD_roadFrictionColormap(FrictionLimits=[1 0]);
	%% No colors
	fcn_VD_roadFrictionColormap(NumberOfColors=0);
end

%% Functions follow
