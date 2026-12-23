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
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Release in progress (after VDClass_2026_12_21)
%   % * Steering actuator dynamics (W010, D175): the closed-loop solvers
%   %   fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4
%   %   take a new option, SteeringSubsystem=, that puts a steering
%   %   actuator (fcn_VD_controllerSubsystemSteeringFirstOrder, a
%   %   first-order lag with optional rate and angle limits) between the
%   %   driver and the tires. Off by default: calls without it give the
%   %   same results, bit for bit. fcn_VD_st2dofClosedLoopRK4 has a new,
%   %   optional fifth output, the driver's command.
%   % * New: fcn_VD_controllerSubsystemSteeringSecondOrder, a steering
%   %   actuator with the natural frequency (3.5 Hz by default), damping
%   %   ratio and slew rate set by the user, for the same option
%   % * New menu demo: script_demo_VD_steeringActuatorDynamics, what
%   %   they are and what they do to a car and its driver, and its explanation,
%   %   Documentation_VDClass_DemoExplanation_SteeringActuatorDynamics.md
%   % * WHAT MAY BREAK: two models of the tire library, fcn_VD_tireModel and
%   %   fcn_VD_tireFromAnchors, give different forces than before:
%   %   brush: its friction falls with sliding speed (Svendenius 2003, eq.
%   %   4.14) in place of a constant static friction, so the force no longer
%   %   drops abruptly past its peak; its moment uses both slips.
%   %   magicFormula, with both slips at once: Bakker's 1989 method, so a
%   %   sliding tire's force points against the sliding; at a locked wheel
%   %   its lateral force was about 25 percent too small. Its aligning
%   %   moment returns to zero at 0.298 rad, where the brush tire's whole
%   %   patch slides, no longer at 0.16 (MomentZeroCrossing, also in the
%   %   Prius data file)
%   % * Fixed: with one tire in the air, the library's brush gave zero force
%   %   for another tire on the ground (B015)
%   % * Fixed: the aligning moment of st5dof and dt7dof ignored wheel slip,
%   %   so it was wrong for a braking or driving tire. In MATLAB, the two
%   %   functions fcn_VD_st5dofAligningMomentsBrush and
%   %   fcn_VD_dt7dofAligningMomentsBrush take it as a new, optional last
%   %   input; the Simulink models use it always. The vehicle's motion does
%   %   not change (W141)
%   % * The vehicle models give the same forces as before. Their brush code
%   %   now names the thesis equation and page of each line. Correction: the
%   %   thesis cited as "Svendenius 2007" in the VDClass_2026_12_21 notes is
%   %   his 2003 licentiate thesis
%   % * README: a References section (with a misprint in the thesis), and where the LargeData folder is kept
%   % * Faster: fcn_VD_tireBrush keeps the static friction it solves and
%   %   reuses it, so a call at the same road friction takes about a
%   %   quarter of the time; the forces are the same (W143)
%   % * Work Zone demo: its summary names the exception to "never toward
%   %   the cones" (a gravel patch), the gentle driver's note has its
%   %   line's color, and the gray lines are in every legend
%   % * Tires demo: a new panel 8, how long each tire model takes, timed
%   %   on the reader's computer. New function for it:
%   %   fcn_VD_tireEquationsAlone, the Magic Formula's and the brush
%   %   tire's equations with nothing around them, for many slips at once
%   % * Tire relaxation length (W131): the closed-loop solvers
%   %   fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4
%   %   take a new option, TireRelaxationLength=, that makes the tires'
%   %   lateral forces lag over a rolling distance: "rollingRadius" (the
%   %   tire's rolling radius) or a number in m. Off by default: calls without
%   %   it give the same results, bit for bit. New function:
%   %   fcn_VD_tireRelaxationLength
%   % * New menu demo: script_demo_VD_tireRelaxation, what a
%   %   relaxation length is and what it does to st2dof, and its
%   %   explanation, Documentation_VDClass_DemoExplanation_TireRelaxation.md
%   % * Anti-lock brakes (W138, D242): fcn_VD_st5dofRK4 and
%   %   fcn_VD_dt7dofRK4 take a new option, BrakeSubsystem=, for a brake
%   %   controller between the torques asked for and the wheels. New
%   %   function: fcn_VD_controllerSubsystemABSSlipThreshold, the
%   %   slip-threshold rule of early ABS systems
%   % * A tire with a friction peak in the same two solvers: the option
%   %   TirePeakOverSliding= (1.15 is the tire library's anchor, an
%   %   estimate). Both options are off by default: calls without them give
%   %   the same results, bit for bit. New function:
%   %   fcn_VD_tireBrushStaticRatio, now shared with fcn_VD_tireBrush
%   % * New menu demo: script_demo_VD_ABS, what ABS does to a
%   %   wheel and to the car, and its explanation,
%   %   Documentation_VDClass_DemoExplanation_ABS.md
%   % * The steering actuator (option SteeringSubsystem=) now also in the
%   %   driver solver fcn_VD_st2dofClosedLoopControllerRK4, in
%   %   fcn_VD_controllerDriverPathEvaluate and ...Tune (tune a driver with
%   %   the lag in the loop), and in Simulink: fcn_VD_st2dofClosedLoopSimulink,
%   %   fcn_VD_st5dofSimulink and fcn_VD_dt7dofSimulink, through one shared
%   %   part, sub_VD_steeringActuator. Off by default: runs without it give
%   %   the same results, bit for bit (W145)
%   % * The friction estimators take the wheel slip, so they are right while
%   %   braking or driving too: a fifth, optional input of
%   %   fcn_VD_st5dofEstimateFrictionCoefficient and
%   %   fcn_VD_dt7dofEstimateFrictionCoefficient, and always in the five
%   %   Simulink models that estimate friction, whose estimates change while
%   %   braking (they read as low as 0.67 for a true 0.9). New function:
%   %   fcn_VD_tireBrushFrictionFromMoment (W142)
%   % * New menu demo: script_demo_VD_frictionFromMoment, and
%   %   its explanation, Documentation_VDClass_DemoExplanation_FrictionFromMoment.md
%   % * Steering-actuator demo rebuilt: a step of the steering, the same into
%   %   dt7dof open loop, and a driver tuned without the actuator who then
%   %   drives with it (3 Hz bandwidth throughout)
%   % * The demo menu in six groups by topic (models; the vehicle and its
%   %   parts; maneuvers, scoring, plotting; drivers; road friction; working
%   %   backward) instead of "new users" and "programmers": the demos'
%   %   numbers change (W152)
%   % * New menu demo: script_demo_VD_steeringControllerWithDynamics, a driver
%   %   tuned with actuator dynamics and tire relaxation in the loop (W149);
%   %   for it, the option TireRelaxationLength= also in
%   %   fcn_VD_st2dofClosedLoopControllerRK4, fcn_VD_controllerDriverPathEvaluate
%   %   and ...Tune
%   % * Three demos start at once: their results are stored in Data (new
%   %   function fcn_VD_demoStoredResults; set demoRecompute = true first to
%   %   compute them again)
%   % * New panel in script_demo_VD_rk4VsSimulink: three models with a
%   %   steering actuator in both tools; its lines are solid now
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
%   % * Old code under Functions (DEPRECATED, VD_plot/OLD_finished,
%   %   % VD_plot/OLD_willNotBeImplemented, ComparisonScripts/ToAddFromOld,
%   %   % DEPRECATED_ and _OLD files) stays for now: it is needed to compare
%   %   % names with student theses. It is on the MATLAB path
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
% The list of demos lives in one place: the EDIT HERE block of
% Functions/Demos/fcn_VD_demoRunExample.m.
% EDIT HERE: false skips the menu (for example, to only install)
flagShowDemoMenu = true;

if flagShowDemoMenu
	demoExamples = fcn_VD_demoRunExample('examples');
	% Only demos that are built go on the menu, grouped by topic (D273)
	demoExamples = demoExamples([demoExamples.IsBuilt]);
	demoList = cell(numel(demoExamples), 3);
	for ith_example = 1:numel(demoExamples)
		demoList(ith_example,:) = {demoExamples(ith_example).Script, ...
			sprintf('%s: %s', demoExamples(ith_example).GroupTitle, demoExamples(ith_example).Title), demoExamples(ith_example).RunTime};
	end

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

%% IVSG BOOTSTRAP v1.3 (2026-12-06) BEGIN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

		flag_previousInstallFound = true; % Mark flag that it was found
		mostRecentDebugInstall = fullfile(utilitiesFolderSearch, folderNames{sortOrder(end)}, 'Functions');

		currentFolder = pwd; % Save the current folder

		cd(mostRecentDebugInstall); % Move into the utilities folder

		% Create the function handle
		func_handle_autoInstallRepos = @fcn_DebugTools_autoInstallRepos;

		% Return to the root directory
		cd(currentFolder);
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

%% Install dependencies
% The repos this repo needs are listed in dependencies.json at its root.
% Only direct dependencies are listed there: each library lists its own,
% and the installer installs those too. DebugTools is always installed
% first and is never listed.
[dependencyURLs, dependencySubfolders, dependencyNames] = fcn_INTERNAL_readDependencyList(fullfile(pwd,'dependencies.json'));
fprintf(1,'This %s repo needs (dependencies.json): %s\n', repoSettings.RepoShortName, ...
	strjoin([{'DebugTools'}, dependencyNames], ', '));

% Check if prior installs exist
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
fcn_DebugTools_addSubdirectoriesToPath(pwd,this_project_folders)

% Take off the path any folders that could hide this repo's functions
% (other repos' library copies, older releases, same-named functions).
% This session only: restarting MATLAB gives back the usual path. The
% check keeps this working with a DebugTools older than the function.
if exist('fcn_DebugTools_cleanPath','file')
	fcn_DebugTools_cleanPath(RepoRoot=pwd);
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
		fcn_DebugTools_cprintf('*red','Many errors may be introduced by using an older MATLAB version.\n Users of out-of-date versions are far more likely to face additional challenges in running this code.\n');
	else
		warning('Expected MATLAB release %s, but found release %s instead.',expectedRelease,thisVersion);
		fcn_DebugTools_cprintf('*red','Other versions have not been tested yet but should work.\nPlease report any code discrepancies so that the code can remain up-to-date!\n');
	end
	warning(saved);
	fprintf(1,'Press any key to continue.\n');
	pause;
end

thisPath = pwd;

% Confirm that path contains no spaces
if contains(thisPath,' ')
	warning('A space character was found in the working path: %s. Spaces in file names and paths can cause evaluation errors in some of the functions within this code set.',thisPath);
	fcn_DebugTools_cprintf('*red','Please consider installing the code into a folder that has no spaces.');
	fprintf(1,'Press any key to continue.\n');
	pause;
end

% Confirm that path contains no minus signs
if contains(thisPath,'-')
	warning('A minus character was found in the working path: %s. Minus signs in file names and paths will cause evaluation errors in some of the functions within this code set.',thisPath);
	fcn_DebugTools_cprintf('*red','Please re-install the code into a folder that has no minus signs in the path name.');
	fprintf(1,'Press any key to continue.\n');
	pause;
end


end % Ends fcn_INTERNAL_setupWorkspace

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

%% IVSG BOOTSTRAP v1.3 (2026-12-06) END %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
