function tireGeometry = fcn_VD_tireGeometryFromSidewall(sidewallMarkings, wheelLoads, inflationPressures, options)
%% fcn_VD_tireGeometryFromSidewall
% Works out a tire's size, contact patch and radii from the markings on
% its sidewall (for example 'P195/65R15 89S'), the load on the wheel, and
% the inflation pressure.
%
% The method (Sean Brennan, D049, 2026-12-04), a first approximation:
%   1. The sidewall gives the section width w (mm), the aspect ratio (the
%      sidewall height as a percent of w) and the rim diameter (inches).
%      Unloaded radius R0 = rim diameter/2 + aspect ratio x w.
%   2. The air pressure p holds the wheel up, so the contact patch area is
%      A = wheel load / p. The patch is a rectangle as wide as the tire
%      (w, or a fraction of it: TreadWidthFraction), so its length is
%      l = A / width.
%   3. The flat patch is a chord of the unloaded circle, so the loaded
%      radius (wheel center to ground) is sqrt(R0^2 - (l/2)^2), and the
%      tire is squashed by deflection = R0 - loaded radius.
%   4. The effective rolling radius (distance moved per radian of wheel
%      turn) lies between the loaded and unloaded radii; the usual rule
%      is R0 - deflection/3.
%   5. If WheelMass is given, the wheel's spin inertia is that of a solid
%      disk, 1/2 m R0^2 (D048).
% This patch is smaller than a real tire's: the carcass also carries part
% of the load, and the tread is narrower than the section width. README
% "Vehicle and road parameters" B records these choices.
%
% The markings are read by the PlotTire library's
% fcn_PlotTire_parseTireSidewallCode (D057; PlotTire is already installed
% in Utilities/ by script_demo_VD). This function adds what PlotTire does
% not have: the patch, the loaded and rolling radii, and the inertia.
%
% FORMAT:
%
%      tireGeometry = fcn_VD_tireGeometryFromSidewall(sidewallMarkings, ...
%          wheelLoads, inflationPressures, (TreadWidthFraction=...), ...
%          (WheelMass=...), (FigNum=...))
%
% INPUTS:
%
%      sidewallMarkings: text such as 'P195/65R15 89S' or 'LT265/70R17'
%      (any form fcn_PlotTire_parseTireSidewallCode reads; it does not
%      read 'ZR' or a space before the R).
%
%      wheelLoads: N x 1 column, the load on each wheel, in newtons.
%
%      inflationPressures: N x 1 column (or one value for all), the
%      inflation pressure of each tire, in pascals (1 psi = 6894.76 Pa).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      TreadWidthFraction: the contact patch's width as a fraction of the
%      section width, 0 to 1. Default 1 (Sean's method: the full width).
%
%      WheelMass: mass of one wheel plus tire, in kg. Default [] (no
%      inertia; WheelSpinInertia is NaN).
%
%      FigNum: a figure number to draw each tire with its patch. If -1,
%      skips input checks and plotting (fast mode). Default [] (no plot).
%
% OUTPUTS:
%
%      tireGeometry: a structure. Sizes are in meters, areas in m^2,
%      inertia in kg-m^2. One value for the tire, or an N x 1 column (one
%      row per wheel load):
%          SectionWidth, AspectRatio (a fraction), RimDiameter,
%          UnloadedRadius                      (one value)
%          ContactPatchWidth                   (one value)
%          ContactPatchArea, ContactPatchLength,
%          Deflection, LoadedRadius,
%          EffectiveRollingRadius               (N x 1)
%          WheelSpinInertia                     (one value, or NaN)
%
% DEPENDENCIES:
%
%      fcn_PlotTire_parseTireSidewallCode (PlotTire library)
%
% EXAMPLES:
%
%      % 2013 Prius front wheel: 4086 N at 35 psi
%      g = fcn_VD_tireGeometryFromSidewall('P195/65R15 89S', 4086, 35*6894.76);
%
%     See the script: script_test_fcn_VD_tireGeometryFromSidewall
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireGeometryFromSidewall
%   % * First write (W036; method D049, D048, D054)
%   % * Reads the markings with fcn_PlotTire_parseTireSidewallCode instead
%   %   of its own pattern (D057)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireGeometryFromSidewall
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

arguments
	sidewallMarkings
	wheelLoads
	inflationPressures
	options.TreadWidthFraction = 1
	options.WheelMass = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs
	if ~(ischar(sidewallMarkings) || isstring(sidewallMarkings))
		error('fcn_VD_tireGeometryFromSidewall:badMarkings', ...
			'sidewallMarkings must be text, such as ''P195/65R15 89S''.');
	end
	if ~isnumeric(wheelLoads) || ~iscolumn(wheelLoads) || any(wheelLoads <= 0)
		error('fcn_VD_tireGeometryFromSidewall:badLoads', ...
			'wheelLoads must be an N x 1 column of positive numbers (N).');
	end
	if ~isnumeric(inflationPressures) || ~iscolumn(inflationPressures) || any(inflationPressures <= 0) ...
			|| ~(isscalar(inflationPressures) || numel(inflationPressures)==numel(wheelLoads))
		error('fcn_VD_tireGeometryFromSidewall:badPressures', ...
			'inflationPressures must be one positive number or one per wheel load (Pa).');
	end
	if ~isscalar(options.TreadWidthFraction) || options.TreadWidthFraction <= 0 || options.TreadWidthFraction > 1
		error('fcn_VD_tireGeometryFromSidewall:badTreadFraction', ...
			'TreadWidthFraction must be a number above 0 and at most 1.');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 1. Read the sidewall with the PlotTire library's parser (D057): width
%    (mm) / aspect ratio (%) construction letter, rim (in)
try
	sidewall = fcn_PlotTire_parseTireSidewallCode(sidewallMarkings, -1);
catch parseError
	error('fcn_VD_tireGeometryFromSidewall:unreadableMarkings', ...
		'Could not read the tire size from ''%s'' (expected something like P195/65R15 89S): %s', char(sidewallMarkings), parseError.message);
end
sectionWidth = sidewall.sectionWidth_m;               % m
aspectRatio = sidewall.aspectRatio/100;               % sidewall height / width
rimDiameter = sidewall.rimDiameter_m;                 % m
unloadedRadius = sidewall.radius_m;                   % rim radius + sidewall height

% 2. Contact patch: area from load / pressure, width from the tire
patchWidth = options.TreadWidthFraction*sectionWidth;
patchArea = wheelLoads./inflationPressures;
patchLength = patchArea./patchWidth;
if flag_check_inputs && any(patchLength >= 2*unloadedRadius)
	error('fcn_VD_tireGeometryFromSidewall:patchTooLong', ...
		'The contact patch (%.3f m) would be longer than the tire''s diameter: check the load and pressure units (N, Pa).', max(patchLength));
end

% 3. Loaded radius: the patch is a chord of the unloaded circle
loadedRadius = sqrt(unloadedRadius^2 - (patchLength/2).^2);
deflection = unloadedRadius - loadedRadius;

% 4. Effective rolling radius
effectiveRollingRadius = unloadedRadius - deflection/3;

% 5. Spin inertia of a solid disk
if isempty(options.WheelMass)
	wheelSpinInertia = NaN;
else
	wheelSpinInertia = 0.5*options.WheelMass*unloadedRadius^2;
end

tireGeometry = struct( ...
	'SectionWidth', sectionWidth, ...
	'AspectRatio', aspectRatio, ...
	'RimDiameter', rimDiameter, ...
	'UnloadedRadius', unloadedRadius, ...
	'ContactPatchWidth', patchWidth, ...
	'ContactPatchArea', patchArea, ...
	'ContactPatchLength', patchLength, ...
	'Deflection', deflection, ...
	'LoadedRadius', loadedRadius, ...
	'EffectiveRollingRadius', effectiveRollingRadius, ...
	'WheelSpinInertia', wheelSpinInertia);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	angles = linspace(0, 2*pi, 361)';
	for ith_load = 1:numel(wheelLoads)
		xOffset = (ith_load-1)*2.5*unloadedRadius;
		% Unloaded circle (dashed) and the squashed tire: circle cut flat at the ground
		plot(axesHandle, xOffset + unloadedRadius*cos(angles), unloadedRadius + unloadedRadius*sin(angles) - deflection(ith_load), 'k--');
		yTire = loadedRadius(ith_load) + unloadedRadius*sin(angles);
		yTire = max(yTire, 0);
		plot(axesHandle, xOffset + unloadedRadius*cos(angles), yTire, 'b-', 'LineWidth', 2);
		plot(axesHandle, xOffset + [-1 1]*patchLength(ith_load)/2, [0 0], 'r-', 'LineWidth', 4);
		text(axesHandle, xOffset, -0.06, sprintf('%.0f N: patch %.0f mm', wheelLoads(ith_load), 1000*patchLength(ith_load)), 'HorizontalAlignment','center');
	end
	yline(axesHandle, 0, 'k-');
	xlabel(axesHandle,'Distance along the road (m)');
	ylabel(axesHandle,'Height above the road (m)');
	title(axesHandle, sprintf('Tire %s: unloaded radius %.3f m (dashed); contact patch in red', char(sidewallMarkings), unloadedRadius));
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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
