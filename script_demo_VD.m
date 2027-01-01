%% script_demo_VD
% Script to demonstrate the Vehicle Dynamics (VD) library (special release
% for 2026 VD class)
%
% This is the explanation of the code that can be found by running
%
%       script_demo_VD.m
%
% This is a script to demonstrate the functions within the "VD"
% library. This code repo is typically located at:
%
% https://github.com/ivsg-psu/VehicleSimulations_ChassisModels_VDClass
%
% This script was written by S. Brennan using code from Satya
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: main demo v1.3 (2026-12-06)

% REVISION HISTORY:
%
% Releases already made are one line each, oldest first; their full notes
% are in Documents/Documentation_VDClass_ReleaseNotes.md. The release in
% progress is written in full, below them. When it is released, its entry
% is CUT (not copied) into that file, and one line is left here (D135).
%
% - 2026_09_16: point mass, kinematic bicycle and engine models, in RK4
%   % and Simulink; coordinate transforms; reachability tree
% - 2026_10_30: 2DOF bicycle model, wheel velocities, parking tools
% - 2026_11_04: a student's own vehicle, fcn_VD_getStudentVehicle
% - 2026_11_04b: cornering coefficients and 0-60 times in the vehicles
% - 2026_11_07: 2DOF state-space form; processing of vehicle parameters
% - 2026_11_08: random parking spots, for testing
% - 2026_11_13: st2dof functions renamed and fixed; steering test cases
% - 2026_11_13, second: folders by model; lateral velocity and yaw plots
% - VDClass_2026_11_13d: plots of the steering inputs
% - VDClass_2026_12_11: IVSG template, demo menu, steering and speed
%   % controllers, assessment, work-zone demo, tire models, body motion
% - VDClass_2026_12_11b: one call for any model, states read by name,
%   % an explanation document for every demo
% - VDClass_2026_12_12: from a map to a drive: routes from OpenStreetMap
% - VDClass_2026_12_20: dt7dof wheels in README C5 order, shared Simulink
%   % parts, the tire family, demos as panels, the stale-model guard
% - VDClass_2026_12_21: the Tires demo retold in 8 panels; Dugoff, brush
%   % and Magic Formula tires corrected in the tire library
% - VDClass_2026_12_23: steering actuator, tire relaxation and anti-lock
%   % brakes; Simulink models that take any input and time step; new menu
% - VDClass_2026_12_23b: the last moment to swerve around objects, looked
%   % up instead of simulated; one solver for st5dof and dt7dof
% - VDClass_2026_12_28: the vehicle drawings side by side, now also from
%   % the side; quarter-car suspension models and their demo
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - WHAT MAY BREAK:
%   % * fcn_VD_roadSurface('list') has one more row, the ground type stGrid
%   % * The demos' numbers in the menu go up by one from "The standard
%   %   reference paths" on, and by more after the new suspension demos and
%   %   from "Driving over low-friction patches" on
% - Roads with shape (W190): fcn_VD_roadSurface reads a grid of heights
%   % along and across the road, unevenly spaced if wanted, and gives
%   % height, slopes and the surface normal; positions may be given as
%   % station and transverse (InputCoordinates="ST"). The vehicle models
%   % still use only a road's friction
% - fcn_VD_fillStandardRoadSurface: eight roads with shape, from a gentle
%   % grade and bank to potholes and rough ground
% - New fcn_VD_plotRoadSurface: a road in four views
% - New demo, script_demo_VD_roadSurfaces: these roads, and how to make
%   % your own
% - Suspension forces as shared functions, for any number of wheels
%   % (fcn_VD_fillSuspensionCorners, fcn_VD_suspensionForces, ...TireForces,
%   % ...WheelAccelerations, ...RoadMotion), and
%   % fcn_VD_suspensionQuarterCarDerivatives, which shows how a model is
%   % built from them. The quarter-cars use them, and take about 2 times
%   % longer than in the last release
% - Both quarter-cars now take steps of 1 ms inside (option InternalStep).
%   % With a rigid tire, results no longer depend on how far apart the times
%   % are, and sharp edges are no longer missed, so answers there change
% - New fcn_VD_roadSurfaceGridHeights: only the height and slopes, fast
% - script_demo_VD_quarterCar: new panel 9, a pothole at 20 m/s
% - New half-car, fcn_VD_suspensionHalfCarPitch (W187): half the body on a
%   % front and a rear wheel, moving up and down and pitching, at steady
%   % speed; its equations, fcn_VD_suspensionHalfCarDerivatives; and its demo,
%   % script_demo_VD_halfCarPitch
% - fcn_VD_demoPanels: a panel may move what it drew instead of drawing it anew
%   % (field InPlace), so its animation keeps real time; new option FigureSize
% - New half-car seen from the rear, fcn_VD_suspensionHalfCarRoll (W191): it
%   % moves up and down and rolls, on a road that may differ from left to
%   % right, with or without an anti-roll bar (fcn_VD_suspensionAntiRollForces);
%   % and its demo, script_demo_VD_halfCarRoll. Both half-cars drive with
%   % fcn_VD_suspensionHalfCarSimulate
% - New model dt14dof, the four-wheel car on its suspension (W156): dt7dof with
%   % a body that heaves, rolls and pitches on four springs, and wheels that
%   % move up and down; 14 degrees of freedom, order 21 (24 with the place on the
%   % map). fcn_VD_dt14dofParameters, fcn_VD_dt14dofDerivatives and
%   % fcn_VD_dt14dofRK4 in Functions/dt14dof_MATLAB, for steady speed, with
%   % steering, on any road; and its demo, script_demo_VD_dt14dofSuspension. Its
%   % states are in README C4's order, the place on the map first
% - New demo, script_demo_VD_antiRollBar (W196): what anti-roll bars do to that
%   % car in turns, at one axle only, and over a bump at one side
% - New demo, script_demo_VD_swingArmPitch (W157): how the pivot of a suspension's
%   % swing arm affects pitch, in braking and in acceleration. The arms are options
%   % of fcn_VD_dt14dofParameters, ArmPivots and AxleKinds, off by default, in
%   % MATLAB and Simulink
% - New demo, script_demo_VD_rollAxis (W197): what the height of the roll axis
%   % does. Another option of that function, RollCenterHeights, 0 by default
% - The demo menu scrolls: it shows at most 20 demos at once (W195)
% - New fcn_VD_plotVehicleStickFigureRear: the vehicle from the rear or the
%   % front
% - The wheel's default mass in all suspension models is 39 kg, not 20 (W193): the
%   % whole car then weighs its 1380 kg, and the wheel hops at 12 Hz, not 17.
%   % Answers of the released quarter-cars change where a tire can leave the road
% - fcn_VD_suspensionQuarterCarFlexibleTire also drives on a road with a
%   % grid of heights, and has a new TireShape, "envelope": one contact point
%   % on a road that the tire's circle has rolled over
%   % (fcn_VD_roadSurfaceTireEnvelope)
% - IVSG template (W189): section titles, headers and test scripts as in
%   % template v1.11; bootstrap v1.8, which says which folder it runs from and
%   % warns in cloud-synced folders. The speed planner's functions now read
%   % VDClass's own debug flags (MATLABFLAG_VD_...)
% - The list of demos is in this script, as in the template (W189, D381);
%   % fcn_VD_demoRunExample reads it, and no longer prints a description
%
% TO-DO:
%
% 2026_11_12 by Sean Brennan, sbrennan@psu.edu
% - Need to rename the kinematic bicycle functions and folder 
%   % * Should be st2kinematic, not KinematicBicycle
% - Need to update the vector inputs/outputs in
%   % fcn_VD_body2GlobalCoordinatesDerivatives to match column-wise, not
%   % row-wise format used in all other functions
% - Need to move / use plotting tools for plotVehicle
%
% 2026_11_14 by Sean Brennan, sbrennan@psu.edu
% - Need to update definitions of state ordering
%   % * Goal is to be consistent across simulation toolsets
%   % * States were [X Y yaw] in kinematic, [V U X Y yaw] in 2dof, etc
%   % * This made mistakes common, where plotting of X for example becomes
%   %   % plotting of V
%   % * States are now ordered as:
%   %   % [X Y Yaw ...  (these 3 are used for kinematics)
%   %   %  U V yaw ...  (these 3 are used for 2dof and 3dof)
%   %   %  omegaTireFL omegaTireRL omegaTireRR omegaTireFR (for 7dof - ABS)
%   %   %  zFL zdotFL zFL zdotFL zFL zdotFL zFL zdotFL (for 15dof - suspension)
%    %  %
%   %   %  NOTE: the tires are ordered to follow the quadrant directions in
%   %   %  ISO coordinates, namely quadrants [1 2 3 4] corresponds to:
%   %   %  [FrontLeft; RearLeft; RearRight; FrontRight]
%
%
% 2026_11_29 by Sean Brennan, sbrennan@psu.edu
% - Deferred (master list: Claude kit, docs/someday.md):
%   % * Old code that is still needed to compare names with student theses
%   %   % is in Archive since 2026-12-23, off the MATLAB path; the old names
%   %   % in Functions/DEPRECATED still work
%   % * 22 fcn_VD_ functions have no test script, mostly in dt7dof_MATLAB
%   %   % and st5dof_MATLAB
%   % * Files in Functions that do not follow the fcn_/script_test_
%   %   % naming (sfcn_, script_compare_, scriptTestParking, ...), and
%   %   % optional inputs still positional (not Name=Value)
%   % * Simulink: the per-release model copies (R2018b to R2025b) are
%   %   % intentional, since students run releases back to 2018; the
%   %   % template needs rules that allow this
%   % * Functions/Parking/script_solve_HW4_AutomatedParking is a solution
%   %   % shared with students on purpose. Rename it as a demo script, or
%   %   % move its content into this demo script (SD016)


%% Make sure we are running out of root directory
st = dbstack;
thisFile = which(st(1).file);
[filepath,~,~] = fileparts(thisFile);
repoSettings.StartFolder = pwd; % where MATLAB was, before the cd: the bootstrap says so if it differs
cd(filepath);

%% Settings for this repo (EDIT HERE)
% Everything a repo changes is in this section. The bootstrap block at the
% end of this file reads these settings; it must not be edited.

% Short name of this repo, as used in function names (fcn_VD_...)
% and in its environment flags (MATLABFLAG_VD_...). The bootstrap sets the
% two flags every function reads, MATLABFLAG_VD_FLAG_CHECK_INPUTS and
% MATLABFLAG_VD_FLAG_DO_DEBUG, from this name. (They are spelled out here
% because fcn_DebugTools_testRepoForRelease looks for them as text.)
repoSettings.RepoShortName = 'VD';

% The MATLAB release this code is tested on. Users on another release are
% warned at install.
repoSettings.ExpectedRelease = '2025b';

% Folders of this repo to add to the MATLAB path. DemoScripts holds every
% demo except this one (the menu runs them by name)
repoSettings.ProjectFolders = {'Functions','Data','DemoScripts'};

% Class repos only: set to true to create the Submissions and StudentWork
% folders. Folders go on the path only if listed in ProjectFolders above
% (for example 'Assignments' or 'Submissions')
repoSettings.FlagClassRepo = true;

% Dependencies: the GitHub repos this repo needs are listed in the file
% dependencies.json at the repo root, not here (see README.md,
% "Dependencies").


%% Settings for installed libraries (EDIT HERE)
% PlotRoad settings, switched on because this repo plots with PlotRoad.

% PlotRoad: the "center" of the ENU coordinate system for all plotting
% functions (here, the Test Track base station)
setenv('MATLABFLAG_PLOTROAD_REFERENCE_LATITUDE','40.86368573');
setenv('MATLABFLAG_PLOTROAD_REFERENCE_LONGITUDE','-77.83592832');
setenv('MATLABFLAG_PLOTROAD_REFERENCE_ALTITUDE','344.189');

% PlotRoad: shifts in latitude and longitude that align MATLAB's geoplot
% images with true positions (the images are very slightly off at the
% Test Track)
setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LAT','-0.0000008');
setenv('MATLABFLAG_PLOTROAD_ALIGNMATLABLLAPLOTTINGIMAGES_LON','0.0000054');


%% Remember the MATLAB path as it was
% The setup below takes every other repository, and any folder that could
% hide this repo's functions, off the path, for this session only
% (fcn_DebugTools_cleanPath). It prints nothing about it, so the menu shows
% what came off, above its table (see "The demo menu"), until the setup
% itself asks for that report (W100).
pathBeforeSetup = strsplit(path, pathsep);


%% START OF STANDARD INSTALLER CODE %%%%%%%%%
% Only the two flag names below carry the repo's short name.

%%% Clear paths and folders, if needed
if 1==1
	clear flag_VD_Folders_Initialized
end

if 1==0
	fcn_INTERNAL_clearUtilitiesFromPathAndFolders;
end

if 1==0
	% Resets all paths to factory default
	restoredefaultpath;
end


% Do we need to set up the work space?
if ~exist('flag_VD_Folders_Initialized','var') || 0==flag_VD_Folders_Initialized
	fcn_INTERNAL_setupWorkspace(repoSettings);
	flag_VD_Folders_Initialized = 1;
else
	fprintf(1,'Skipping installs as it appears this was completed previously in this session.\n');
end

%%%% END OF STANDARD INSTALLER CODE %%%%%%%%%

%% Where Simulink writes its working files (EDIT HERE)
% Running a Simulink model makes cache files (<model>.slxc) and build
% folders (slprj). By default Simulink writes them in the current folder,
% which here is the repository. This sends them to a scratch folder
% instead, VDClass_SimulinkCache in the computer's temporary folder, for
% the rest of this MATLAB session. To use another folder, add
% Folder='<full path>' to the call. Simulink.fileGenControl('reset') puts
% back the user's own Simulink settings.
fcn_VD_setSimulinkFileFolders(FigNum=1);


%% Check if repo is ready for release
% Slow: runs every test script in the repo. Use before a release only.
if 1==0
	figNum = 999999;
	repoShortName = ['_' repoSettings.RepoShortName '_'];
	fcn_DebugTools_testRepoForRelease(repoShortName, (figNum));
end

%% Start of Demo Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____ _             _            __   _____                          _____          _
%  / ____| |           | |          / _| |  __ \                        / ____|        | |
% | (___ | |_ __ _ _ __| |_    ___ | |_  | |  | | ___ _ __ ___   ___   | |     ___   __| | ___
%  \___ \| __/ _` | '__| __|  / _ \|  _| | |  | |/ _ \ '_ ` _ \ / _ \  | |    / _ \ / _` |/ _ \
%  ____) | || (_| | |  | |_  | (_) | |   | |__| |  __/ | | | | | (_) | | |___| (_) | (_| |  __/
% |_____/ \__\__,_|_|   \__|  \___/|_|   |_____/ \___|_| |_| |_|\___/   \_____\___/ \__,_|\___|
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Start%20of%20Demo%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('Welcome to the demo code for the Vehicle Dynamics (VD) class library!')
disp('NEW USERS: start with the first options. The PROGRAMMERS options show each group of tools in depth.')

%% The vehicle every demo uses
% The professor's vehicle, loaded without its menu (-1: just load). The
% demos load it again themselves; this copy is here to look at.
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle(vehicleParametersFile, -1);
% See also: https://github.com/ivsg-psu/VehicleSimulations_ParameterSets_AveragePassengerVehicleChassisParameters

%% The demo menu
% A menu, in its own figure, of the demos in the DemoScripts folder
% (fcn_VD_demoMenu, in Functions/Demos; Templates' v1.6 menu, W109): click
% a demo, or type its number. Each says about how long it takes. Each demo
% is one script that plays its work as panels in one figure (play, pause,
% step back and forward, jump to a panel; fcn_VD_demoPanels). The menu
% runs it in the base workspace, so its results are there afterward, then
% prints the one line that runs it outside the menu, so it can be copied.
% Enter runs the next demo not yet shown; "Play all" runs every demo not
% yet shown; "Start over" clears the "shown" marks; "Close" (or q) closes
% the menu. The menu remembers which demos were shown in
% Data/answersSoFar_VD_demo.mat (git-ignored). It needs a person, so it is
% skipped when MATLAB was started with -batch, unless a test gives it
% answers in advance (see below).
% EDIT HERE: false skips the menu (for example, to only install)
flagShowDemoMenu = true;

% EDIT HERE: the demos, one row each: the script's name (in DemoScripts),
% its title, and about how long it takes (time a demo again after changing
% it). This is the only list of demos; fcn_VD_demoRunExample reads it here.
% A title starts with its group, and the groups go by topic, so that each
% demo uses only what an earlier one showed (Sean, 2026-12-22, D273). Refer
% to a demo by its name, never by its number: numbers change when a demo is
% added.
demoList = {
	% Models
	'script_demo_VD_vehicleDrawings', 'Models: The vehicle drawings side by side, and the functions that draw them', 'about 25 s';
	'script_demo_VD_modelLadder', 'Models: Models from simple to detailed: the same steering into point mass, kinematic bicycle, st2dof', 'about 25 s';
	'script_demo_VD_modelLadderAnimated', 'Models: The model ladder animated: all five models on one winding road, side by side', 'about 1 min 10 s';
	'script_demo_VD_rk4VsSimulink', 'Models: Every model run by RK4 in MATLAB and by Simulink, and their difference', 'about 1 min';
	% Vehicle and its parts
	'script_demo_VD_vehicleParameters', 'Vehicle and its parts: Vehicle parameters: view and edit them in a stepped window (fcn_VD_vehicleParameterWindow), on a COPY', 'waits for your answers';
	'script_demo_VD_tires', 'Vehicle and its parts: The tire models side by side on the same slips and loads', 'about 45 s';
	'script_demo_VD_steeringActuatorDynamics', 'Vehicle and its parts: Steering actuator dynamics, and what they do to a car and its driver', 'about 35 s';
	'script_demo_VD_tireRelaxation', 'Vehicle and its parts: Tire relaxation length, what it is and what it does to the car', 'about 20 s';
	'script_demo_VD_ABS', 'Vehicle and its parts: Anti-lock brakes (ABS), what they do to a wheel and to the car', 'about 35 s';
	'script_demo_VD_quarterCar', 'Vehicle and its parts: A quarter-car on its spring and damper, moved up and down by the road', 'about 1 min 12 s';
	'script_demo_VD_halfCarPitch', 'Vehicle and its parts: A half-car with 4 degrees of freedom: heave, pitch, two wheels', 'about 1 min';
	'script_demo_VD_halfCarRoll', 'Vehicle and its parts: A half-car with 4 degrees of freedom: heave, roll, two wheels', 'about 25 s';
	'script_demo_VD_dt14dofSuspension', 'Vehicle and its parts: A four-wheel car on its suspension, with 14 degrees of freedom', 'about 1 min 35 s';
	'script_demo_VD_antiRollBar', 'Vehicle and its parts: What anti-roll bars do, in turns and over a bump', 'about 40 s';
	'script_demo_VD_swingArmPitch', 'Vehicle and its parts: How the pivot of a suspension''s swing arm affects pitch', 'about 1 min 40 s';
	'script_demo_VD_rollAxis', 'Vehicle and its parts: What the height of the roll axis does, in turns and over a bump', 'about 30 s';
	% Maneuvers, scoring, plotting
	'script_demo_VD_maneuvers', 'Maneuvers, scoring, plotting: The standard reference paths and steering test cases', 'about 30 s';
	'script_demo_VD_assessment', 'Maneuvers, scoring, plotting: Assessment: lateral error, arrival-time error, steering limits, pass/fail windows', 'about 30 s';
	'script_demo_VD_plotting', 'Maneuvers, scoring, plotting: Every plotting function on one run, each in a tile of one figure', 'about 30 s';
	% Drivers
	'script_demo_VD_workflowOpenLoop', 'Drivers: Steering controller example 1: drive st2dof open loop (steering given in advance)', 'about 15 s';
	'script_demo_VD_workflowClosedLoop', 'Drivers: Steering controller example 2: drive st2dof closed loop (a driver follows a path)', 'about 20 s';
	'script_demo_VD_trackOneSetting', 'Drivers: Steering controller example 3: one controller setting drives a sharp lane change, animated and scored', 'about 45 s';
	'script_demo_VD_tuneLookAhead', 'Drivers: Steering controller example 4: tune the look-ahead controller: the trade-off plane and its Pareto front', 'about 35 s';
	'script_demo_VD_steeringControllerWithDynamics', 'Drivers: Steering controller example 5: tune the driver with actuator dynamics and tire relaxation in the loop', 'about 1 min 15 s';
	'script_demo_VD_brakeAndSwerve', 'Drivers: Braking and swerving with st5dof and dt7dof', 'about 35 s';
	'script_demo_VD_osmRouteDrive', 'Drivers: From a map to a drive: across the Penn State campus as fast as the tires allow', 'about 1 min 25 s';
	% Road shape and friction
	'script_demo_VD_roadSurfaces', 'Road shape and friction: Roads with shape: grades, bumps, potholes and rough ground, as a grid of heights', 'about 1 min 20 s';
	'script_demo_VD_lowFrictionPatch', 'Road shape and friction: Driving over low-friction patches', 'about 25 s';
	'script_demo_VD_workZoneGravel', 'Road shape and friction: A work zone shifts traffic onto a gravel shoulder: do pavement-tuned drivers cope?', 'about 1 min 45 s';
	'script_demo_VD_frictionFromMoment', 'Road shape and friction: Reading the road''s friction from a tire''s aligning moment', 'about 55 s';
	% Working backward
	'script_demo_VD_maneuverEnvelopes', 'Working backward: Maneuver envelopes and the point of no return', 'about 45 s';
	'script_demo_VD_lastChance', 'Working backward: The last chance to avoid an obstacle in the lane, at every speed', 'about 20 s';
	'script_demo_VD_lastMomentSwerve', 'Working backward: The last moment to swerve around an object, looked up instead of simulated', 'about 2 min 30 s';
	'script_demo_VD_severalObjects', 'Working backward: The last moment to swerve around several objects at once', 'about 1 min 30 s';
	};

if flagShowDemoMenu
	% Before the menu: what the path clean-up did. Another repo's folders
	% are shown as one line, by the last three parts of the repo's name. At
	% most 8 lines are shown; every folder is in foldersTakenOff
	pathNow = strsplit(path, pathsep);
	foldersTakenOff = setdiff(pathBeforeSetup, [pathNow, {''}]);
	foldersKept = pathNow(~startsWith(pathNow, {matlabroot, pwd}));
	pathCleanUpLines = {sprintf('Path clean-up: %d folder(s) of other projects taken off the MATLAB path for this session.', numel(foldersTakenOff))};
	if ~isempty(foldersTakenOff)
		projectNames = foldersTakenOff;
		for ith_folder = 1:numel(foldersTakenOff)
			repoRoot = fcn_INTERNAL_findRepoRoot(foldersTakenOff{ith_folder});
			if ~isempty(repoRoot) && ~strcmpi(repoRoot, pwd)
				projectNames{ith_folder} = repoRoot;
			end
		end
		[projectNames, ~, projectIndex] = unique(projectNames);
		numFolders = accumarray(projectIndex(:), 1);
		for ith_project = 1:min(numel(projectNames), 8)
			shortName = regexprep(projectNames{ith_project}, '^.*[\\/]([^\\/]+[\\/][^\\/]+[\\/][^\\/]+)$', '...\\$1');
			pathCleanUpLines{end+1} = sprintf('  - %s: %d', shortName, numFolders(ith_project)); %#ok<SAGROW>
		end
		if numel(projectNames) > 8
			pathCleanUpLines{end+1} = sprintf('  - and %d more projects (see foldersTakenOff)', numel(projectNames)-8);
		end
	end
	pathCleanUpLines{end+1} = sprintf('%d folder(s) outside this repo stay: in no other repo, no function names in common (see foldersKept).', numel(foldersKept));
	fprintf(1, '%s\n', pathCleanUpLines{:});

	% Under matlab -batch no one can click, so the menu is skipped, unless
	% a test has given the answers in MATLABFLAG_VD_DEMO_MENU_RESPONSES
	% (for example '3|q': run demo 3, then close; '' between two bars is
	% Enter). Answers given that way never read or write the memory file,
	% so a test leaves a person's marks as they were.
	menuResponses = getenv('MATLABFLAG_VD_DEMO_MENU_RESPONSES');
	if batchStartupOptionUsed && isempty(menuResponses)
		fprintf(1,'The demo menu is skipped: MATLAB was started with -batch, so no one can answer it.\n');
	else
		if isempty(menuResponses)
			menuMemoryFile = fullfile(filepath, 'Data', 'answersSoFar_VD_demo.mat');
		else
			menuMemoryFile = '';
		end
		fcn_VD_demoMenu(demoList, MenuTitle=sprintf('%s demos', repoSettings.RepoShortName), ...
			MemoryFile=menuMemoryFile, Responses=menuResponses);
	end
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% fcn_INTERNAL_findRepoRoot
function repoRoot = fcn_INTERNAL_findRepoRoot(folderName)
% The root of the git repository a folder belongs to: the folder itself,
% or the nearest one above it, that holds .git. '' if there is none.
repoRoot = '';
thisFolder = folderName;
while isempty(repoRoot)
	% (.git is a folder in a clone, and a file in a git worktree)
	if exist(fullfile(thisFolder, '.git'), 'dir') || exist(fullfile(thisFolder, '.git'), 'file')
		repoRoot = thisFolder;
	end
	parentFolder = fileparts(thisFolder);
	if isempty(parentFolder) || strcmp(parentFolder, thisFolder)
		return
	end
	thisFolder = parentFolder;
end
end % Ends fcn_INTERNAL_findRepoRoot

%% IVSG BOOTSTRAP v1.8 (2026-12-23) BEGIN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copy this block verbatim from Errata_MATLAB_Templates. Do not edit it:
% everything a repo changes is in "Settings for this repo (EDIT HERE)" at
% the top of this file. A newer version of this block is copied over the
% whole block, from BEGIN to END.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
% Clear out the variables
clear global flag* FLAG*
clear flag*
clear path

% Clear out any path directories under Utilities. pathsep is ';' on
% Windows and ':' on Mac and Linux
path_dirs = regexp(path,pathsep,'split');
utilities_dir = fullfile(pwd,filesep,'Utilities');
for ith_dir = 1:length(path_dirs)
    utility_flag = strfind(path_dirs{ith_dir},utilities_dir);
    if ~isempty(utility_flag)
        rmpath(path_dirs{ith_dir});
    end
end

% Delete the Utilities folder, to be extra clean!
if  exist(utilities_dir,'dir')
    [status,message,message_ID] = rmdir(utilities_dir,'s');
    if 0==status
        error('Unable remove directory: %s \nReason message: %s \nand message_ID: %s\n',utilities_dir, message,message_ID);
    end
end

end % Ends fcn_INTERNAL_clearUtilitiesFromPathAndFolders

%% function fcn_INTERNAL_checkForPriorDebugInstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForPriorDebugInstall

% Initialize default outputs
flag_previousInstallFound = false;
func_handle_autoInstallRepos  = [];

% Look in the Utilities folder for installed DebugTools releases: folders
% only, named DebugTools_<date>, such as DebugTools_2026_12_05
utilitiesFolderSearch = fullfile(pwd,'Utilities');
if exist(utilitiesFolderSearch,'dir')
	listing = dir(fullfile(utilitiesFolderSearch,'DebugTools_*'));
	listing = listing([listing.isdir]);

	% Were any DebugTools installs found?
	if ~isempty(listing)
		% Pick the newest by the date in the folder name, not by
		% alphabetical order: an old DebugTools_v2023_01_18 sorts after
		% DebugTools_2026_12_05. A letter after the date (2026_12_04b)
		% counts as newer than the date alone.
		folderNames = {listing.name};
		sortKeys = cell(size(folderNames));
		for ith_name = 1:length(folderNames)
			dateParts = regexp(folderNames{ith_name}, '(\d{4})[_.](\d{2})[_.](\d{2})([a-z]?)', 'tokens', 'once');
			if isempty(dateParts)
				sortKeys{ith_name} = '';
			else
				sortKeys{ith_name} = cat(2, dateParts{:});
			end
		end
		[~, sortOrder] = sort(sortKeys);

		% Use the newest release that holds the installer. An old one (such
		% as a DebugTools_v2023_... folder left by the 2023 zip installer)
		% may not have it; if none has it, Installer/ is used instead.
		for ith_folder = flip(sortOrder)
			mostRecentDebugInstall = fullfile(utilitiesFolderSearch, folderNames{ith_folder}, 'Functions');
			if exist(fullfile(mostRecentDebugInstall,'fcn_DebugTools_autoInstallRepos.m'),'file')
				flag_previousInstallFound = true; % Mark flag that it was found

				currentFolder = pwd; % Save the current folder

				cd(mostRecentDebugInstall); % Move into the utilities folder

				% Create the function handle
				func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos;

				% Return to the root directory
				cd(currentFolder);
				break;
			end
		end
	end
end
end % Ends fcn_INTERNAL_checkForPriorDebugInstall


%% function fcn_INTERNAL_checkForAutoinstall
function [flag_previousInstallFound, func_handle_autoInstallRepos] = fcn_INTERNAL_checkForAutoinstall

flag_previousInstallFound = false;

% Navigate to the Utilities directory
autoinstallFolderSearch = fullfile(pwd,'Installer');
if exist(autoinstallFolderSearch,'dir')
	flag_previousInstallFound = true;% Set flag to indicate it was found
	currentFolder = pwd; % Save the current folder
	cd(autoinstallFolderSearch); % Move into the Installer folder
	func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos; % Create function handle
	cd(currentFolder); % Return to the root directory
end
end % fcn_INTERNAL_checkForAutoinstall

%% fcn_INTERNAL_setupWorkspace
function fcn_INTERNAL_setupWorkspace(repoSettings)

%% Check the repo's folder first
% Before the install, so that a folder the installer cannot work in gets a
% clear message, not an error from inside the installer. First, which folder
% this is, and whether a cloud service is syncing it (warnings only: they
% never stop or wait)
if isfield(repoSettings,'StartFolder')
	startFolder = repoSettings.StartFolder;
else
	startFolder = pwd; % a demo script older than main demo v1.8 does not record it
end
fcn_INTERNAL_checkRepoLocation(pwd, startFolder);
fcn_INTERNAL_checkWorkingPath(pwd);

%% Install dependencies
% The repos this repo needs are listed in dependencies.json at its root.
% Only direct dependencies are listed there: each library lists its own,
% and the installer installs those too. When the list is not empty, the
% installer installs DebugTools first, then the list. When the list is
% empty ([]), nothing is installed at all, and the repo runs on its own
% folders and MATLAB (bootstrap v1.6). So a repo whose own code calls
% DebugTools functions lists DebugTools like any other library, or better,
% replaces those calls with MATLAB's own functions (bootstrap v1.8).
[dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(fullfile(pwd,'dependencies.json'));
if isempty(dependencyNames)
	fprintf(1,'This %s repo needs no libraries (dependencies.json is empty): nothing to install.\n', repoSettings.RepoShortName);
else
	% DebugTools is named first, and only once if it is listed too. It is
	% known by its URL, as in the installer
	flagIsDebugTools = contains(dependencyURLs, 'DebugTools', 'IgnoreCase', true);
	fprintf(1,'This %s repo needs (dependencies.json): %s\n', repoSettings.RepoShortName, ...
		strjoin([{'DebugTools'}, dependencyNames(~flagIsDebugTools)], ', '));
	fcn_INTERNAL_installLibraries(dependencyURLs, dependencySubfolders);
end

%% Class repos only: create the Submissions and StudentWork folders
% Done before the path is set, so that Submissions exists when it is added
if repoSettings.FlagClassRepo
	if ~exist(fullfile(pwd,'Submissions'),'dir')
		mkdir('Submissions');
	end
	if ~exist(fullfile(pwd,'StudentWork'),'dir')
		mkdir('StudentWork');
	end
end

% Add this repo's folders to the path. ProjectFolders is the only list of
% folders put on the path, including class folders such as Assignments
this_project_folders = repoSettings.ProjectFolders;
fprintf(1,'\tAdding this project folders to the path: \n');
for ith_folder = 1:length(this_project_folders)
	thisFolder = this_project_folders{ith_folder};
	fprintf(1,'\t\tAdding subfolder: %s\n',thisFolder);
end
if exist('fcn_DebugTools_addSubdirectoriesToPath','file')
	fcn_DebugTools_addSubdirectoriesToPath(pwd,this_project_folders)
else
	% No DebugTools (an empty dependency list): MATLAB's own addpath, each
	% folder with its subfolders
	for ith_folder = 1:length(this_project_folders)
		thisFolder = fullfile(pwd, this_project_folders{ith_folder});
		if exist(thisFolder,'dir')
			addpath(genpath(thisFolder));
		end
	end
end

% Take off the path any folders that could hide this repo's functions
% (other repos' library copies, older releases, same-named functions).
% This session only: restarting MATLAB gives back the usual path. The
% check keeps this working with a DebugTools older than the function.
% Report="oneLine" has DebugTools say in one line what it took off. An
% offline computer may still have a DebugTools older than 2026_12_12,
% which stops with an error on Report before doing anything: then the call
% is made without it. Any other error simply happens again in that call.
% With no DebugTools (an empty dependency list) this step is skipped.
if exist('fcn_DebugTools_cleanPath','file')
	try
		fcn_DebugTools_cleanPath(RepoRoot=pwd, Report="oneLine");
	catch
		fcn_DebugTools_cleanPath(RepoRoot=pwd);
	end
end


%% Set environment flags for input checking in this library
% These are values to set if we want to check inputs or do debugging
upperName = upper(repoSettings.RepoShortName);
setenv(sprintf('MATLABFLAG_%s_FLAG_CHECK_INPUTS',upperName),'1');
setenv(sprintf('MATLABFLAG_%s_FLAG_DO_DEBUG',upperName),'0');


%% Set up warnings
thisVersion = version('-release');
thisVersionYear = str2double(thisVersion(1:4));
expectedRelease = repoSettings.ExpectedRelease;
expectedYear = str2double(expectedRelease(1:4));

% Confirm that this is the expected release
if ~strcmpi(thisVersion,expectedRelease)

	% Save current backtrace state, turn it off, issue the warning, then restore
	saved = warning("query","backtrace");
	warning("off","backtrace");
	if thisVersionYear<expectedYear
		warning('Expected MATLAB release %s, but found older release %s instead.',expectedRelease,thisVersion);
		fcn_INTERNAL_printRed('Many errors may be introduced by using an older MATLAB version.\n Users of out-of-date versions are far more likely to face additional challenges in running this code.\n');
	else
		warning('Expected MATLAB release %s, but found release %s instead.',expectedRelease,thisVersion);
		fcn_INTERNAL_printRed('Other versions have not been tested yet but should work.\nPlease report any code discrepancies so that the code can remain up-to-date!\n');
	end
	warning(saved);
	fcn_INTERNAL_waitForKey;
end

end % Ends fcn_INTERNAL_setupWorkspace

%% fcn_INTERNAL_installLibraries
function fcn_INTERNAL_installLibraries(dependencyURLs, dependencySubfolders)
% Installs DebugTools, then the listed libraries, with the newest installer
% to hand: the one in the newest Utilities/DebugTools_* release that has
% it, else the copy in Installer/. With empty lists it installs DebugTools
% alone (the release check uses this, as it needs DebugTools).
[flag_previousDebugFound, func_handle_autoInstallReposDebug] = fcn_INTERNAL_checkForPriorDebugInstall;
[flag_previousAutoinstallFound, func_handle_autoInstallReposAutoinstall] = fcn_INTERNAL_checkForAutoinstall;

if ~flag_previousDebugFound && ~flag_previousAutoinstallFound
	error('Installers are missing. Irrecoverable error!');
else
	% Decide which autoInstaller to use, defaulting to the most recent
	% one
	if flag_previousDebugFound
		func_handle_autoInstallRepos = func_handle_autoInstallReposDebug;
	else
		func_handle_autoInstallRepos = func_handle_autoInstallReposAutoinstall;
	end
end

% Clear prior global variable flags
clear global FLAG_*

% Call the function to do the install. Offline (or near GitHub's hourly
% limit), the installer itself uses the newest installed release of each
% library, and stops with one error listing any that are missing.
func_handle_autoInstallRepos(dependencyURLs, dependencySubfolders, (0), (-1));
end % Ends fcn_INTERNAL_installLibraries

%% fcn_INTERNAL_printRed
function fcn_INTERNAL_printRed(messageText)
% Prints a warning's explanation in red with DebugTools' cprintf when it
% is installed; else in plain text (an empty dependency list installs no
% DebugTools)
if exist('fcn_DebugTools_cprintf','file')
	fcn_DebugTools_cprintf('*red', messageText);
else
	fprintf(1, messageText);
end
end % Ends fcn_INTERNAL_printRed

%% fcn_INTERNAL_checkRepoLocation
function fcn_INTERNAL_checkRepoLocation(repoFolder, startFolder)
% Says which folder the demo runs from, so that a second or older copy run
% by mistake is noticed, and warns when that folder is inside a
% cloud-synced one. It only prints: it never stops the demo or waits for a
% key, so it cannot get in the way when time is short (bootstrap v1.7).
fprintf(1,'Running from this folder: %s\n', repoFolder);
if ~strcmpi(startFolder, repoFolder)
	fprintf(1,'\tMATLAB''s current folder was different: %s\n', startFolder);
	fprintf(1,'\tIt has been changed to the folder above. If that is not the copy you meant to run, open the demo script in the copy you want and run it there.\n');
end

syncService = fcn_INTERNAL_findSyncService(repoFolder);
if ~isempty(syncService)
	saved = warning("query","backtrace");
	warning("off","backtrace");
	warning(['This repo is inside a folder that %s keeps in sync: %s\n' ...
		'%s changes files while you work, so git can show nearly every file ' ...
		'as changed, and pulls can fail. The demo goes on, but please clone ' ...
		'the repo again into a folder outside %s, for example C:\\GitHub, and ' ...
		'work in that copy.'], syncService, repoFolder, syncService, syncService);
	warning(saved);
end
end % Ends fcn_INTERNAL_checkRepoLocation

%% fcn_INTERNAL_findSyncService
function syncService = fcn_INTERNAL_findSyncService(thisFolder)
% The name of the cloud service that syncs this folder, or '' for none. A
% folder counts as synced when a folder in its path is named as the
% service names its own, or when it is inside a folder that Windows lists
% in the OneDrive environment variables. Uses only MATLAB's own functions.
syncService = '';

% Each service, and the names it gives its folders (whole folder names, so
% a repo called "DropboxTools" or "ToolBox" is not taken for one)
serviceNames = {
	'OneDrive',     '^OneDrive([ -].*)?$';                 % "OneDrive - Penn State"; "OneDrive-PennState" on a Mac
	'Dropbox',      '^Dropbox([ -]*\(.*\))?$';             % "Dropbox (Personal)"
	'Google Drive', '^(Google ?Drive([ -].*)?|My Drive)$'; % "GoogleDrive-name@..." on a Mac
	'iCloud Drive', '^(iCloud ?Drive|Mobile Documents|com~apple~CloudDocs)$';
	'Box',          '^Box( Sync|-.*)?$'};                  % "Box-Box" on a Mac
folderNames = regexp(thisFolder, '[\\/]+', 'split');
for ith_service = 1:size(serviceNames,1)
	if any(~cellfun(@isempty, regexpi(folderNames, serviceNames{ith_service,2}, 'once')))
		syncService = serviceNames{ith_service,1};
		return;
	end
end

% OneDrive can sync a folder of any name; Windows lists its folders here
for variableName = {'OneDrive','OneDriveCommercial','OneDriveConsumer'}
	syncedFolder = regexprep(getenv(variableName{1}), '[\\/]+$', '');
	if ~isempty(syncedFolder) && (strcmpi(thisFolder, syncedFolder) || ...
			startsWith(thisFolder, [syncedFolder filesep], 'IgnoreCase', true))
		syncService = 'OneDrive';
		return;
	end
end
end % Ends fcn_INTERNAL_findSyncService

%% fcn_INTERNAL_checkWorkingPath
function fcn_INTERNAL_checkWorkingPath(thisPath)
% Checks the folder the repo is in, before anything is installed, so the
% warning comes first even if something later fails. Uses only MATLAB's
% own functions, because DebugTools may not be installed yet.
% - A minus sign in the path (a plain "git clone" of a repo named
%   ivsg-psu-... gives one in the repo's own folder name) or a space may
%   cause errors in some functions: a warning, then a wait for a key.
%   (Installers older than DebugTools_2026_12_14 stop with "Invalid use of
%   operator." in a folder whose name has a minus sign.)
saved = warning("query","backtrace");
warning("off","backtrace");
if contains(thisPath,'-')
	warning(['A minus sign was found in the path: %s\n' ...
		'Minus signs in folder names can cause errors in some functions, and ' ...
		'installers older than DebugTools_2026_12_14 stop on them. Please ' ...
		'consider renaming the folder (for example, replace each - with _).'], thisPath);
	fcn_INTERNAL_waitForKey;
end
if contains(thisPath,' ')
	warning(['A space was found in the path: %s\n' ...
		'Spaces in folder names can cause errors in some functions. Please ' ...
		'consider moving the repo into a folder that has no spaces in its path.'], thisPath);
	fcn_INTERNAL_waitForKey;
end
warning(saved);
end % Ends fcn_INTERNAL_checkWorkingPath

%% fcn_INTERNAL_waitForKey
function fcn_INTERNAL_waitForKey
% Waits for a key after a warning, so it can be read. Started with -batch,
% MATLAB has no one to press a key (and pause with no arguments stops with
% an error there), so it goes on at once.
if batchStartupOptionUsed
	return;
end
fprintf(1,'Press any key to continue.\n');
pause;
end % Ends fcn_INTERNAL_waitForKey

%% fcn_INTERNAL_readDependencyList
function [dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(listFile)
% Reads dependencies.json, the list of the repos this repo needs. Uses
% only MATLAB's own jsondecode, because DebugTools may not be installed
% yet. The file holds a list, [] when there are none, such as:
%   [ {"Name": "PathClass",
%      "URL": "https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary",
%      "Subfolders": ["Functions", "Data"]} ]
% A missing file counts as an empty list.
dependencyURLs = {};
dependencySubfolders = {};
dependencyNames = {};
if ~exist(listFile,'file')
	return;
end

dependencyList = jsondecode(fileread(listFile));

% jsondecode gives a struct array when every entry has the same fields,
% and a cell array of structs when they differ: make both a cell array
if isstruct(dependencyList)
	dependencyList = num2cell(dependencyList);
elseif ~iscell(dependencyList) && ~isempty(dependencyList)
	error('%s must hold a list of entries, [] when there are none.', listFile);
end

for ith_repo = 1:length(dependencyList)
	thisEntry = dependencyList{ith_repo};
	if ~isstruct(thisEntry) || ~all(isfield(thisEntry,{'Name','URL','Subfolders'}))
		error('Entry %d of %s needs the fields Name, URL and Subfolders.', ith_repo, listFile);
	end
	dependencyNames{ith_repo} = thisEntry.Name; %#ok<AGROW>
	dependencyURLs{ith_repo} = thisEntry.URL; %#ok<AGROW>
	% One subfolder decodes as text, several as a cell array: make both a
	% row cell array
	dependencySubfolders{ith_repo} = reshape(cellstr(thisEntry.Subfolders),1,[]); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_readDependencyList

%% IVSG BOOTSTRAP v1.8 (2026-12-23) END %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
