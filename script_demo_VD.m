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
% (As script_demo_2026VDLibrary.m)
%
% 2024_03_21 by Sean Brennan, sbrennan@psu.edu
% - Created master demo script by copy/pasting from ParseXODR
%
% 2024_09_26 by Sean Brennan, sbrennan@psu.edu
% - Updated function fcn_INTERNAL_clearUtilitiesFromPathAndFolders
%
% 2025_12_30 by Sean Brennan, sbrennan@psu.edu
% - Updated formatting of Bicycle_MATLAB subdirectory functions
%   % * Edited these to standard form 
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicPointMassModelRK4
%   % * Renamed function to indicate that it is for derivatives only
%   % * Improved header comments
%   % * Fixed input checking to use DebugTools
%   % * Set plot handle DisplayName for RK4 MATLAB plot.
% - In fcn_VD_kinematicPointMassModelSimulink
%   % * Renamed function to indicate that it is for derivatives only
%   % * Improved header comments
%   % * Fixed input checking to use DebugTools
% - In script_test_fcn_VD_kinematicPointMassModelSimulink
%   % * Wrote the code originally, using breakDataIntoLaps as starter
% - In script_test_fcn_VD_kinematicPointMassModelRK4
%   % * Wrote the code originally, using breakDataIntoLaps as starter
%
% 2026_02_01 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicPointMassModelSimulink
%   % * Added a Simulink-based interface and multiple release-specific
%   %   % model files, plus a test script, and a small MATLAB plot fix.
%   % * Added fcn_VD_kinematicPointMassModelSimulink.m: Simulink-based
%   %   % simulation wrapper that runs the appropriate release SLX, extracts
%   %   % outputs, and plots results.
%   % * Added many versioned SLX files (R2018b through R2025b) under
%   %   % KinematicPointMass_Simulink and a top-level
%   %   % mdl_VD_KinematicPointMassModel_2024b.slx.
% - Moved comparison scripts out of main codes and into subfolder
%   % * Added this to path
%
% 2026_02_10 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_VD
%   % * Added check if repo is ready for release
%
% (As script_demo_2026VDLibrary)
%
% 2026_02_20 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_2026VDLibrary
%   % * Ported code over from VDClass library
%
%
% As script_demo_VDClass.m
%
% 2026_09_02 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_VDClass
%   % * Renamed main function to match the class name
% - In fcn_VD_kinematicPointMassModelSimulink
%   % * Added explicit variable inport into model to prevent scope errors
% - In fcn_VD_kinematicBicycleModelSimulink
%   % * Added explicit variable inport into model to prevent scope errors
% - In fcn_VD_FirstOrderEngineModelSimulink
%   % First write of function, 
%   % Using fcn_VD_FirstOrderEngineModelSimulink as starter
% - In script_test_fcn_VD_FirstOrderEngineModelSimulink
%   % * Wrote the code originally, 
%   % * Using breakDataIntoLaps as starter
% - In fcn_VD_derivativesFirstOrderEngineModel
%   % * First write of function,
%   % * Using fcn_VD_derivativesKinematicBicycleModel as starter
% - In script_test_fcn_VD_derivativesFirstOrderEngineModel
%   % * Wrote the code originally, 
%   % * Using breakDataIntoLaps as starter
% - In fcn_VD_FirstOrderEngineModelRK4
%   % * First write of fcn_VD_FirstOrderEngineModelRK4 function
%   % * Used fcn_VD_kinematicBicycleModelRK4 as a starter
% - In script_test_fcn_VD_FirstOrderEngineModelRK4
%   % * Wrote the code originally, 
%   % * Using breakDataIntoLaps as starter
%
% 2026_09_03 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_kinematicPointMassModelSimulink
%   % * Updated the function inputs for consistency between functions
%   % * Change input naming to match general form (parameters, inputs)
%   %   % given by fcn_VD_FirstOrderEngineModelRK4
% - In fcn_VD_kinematicPointMassModelSimulink
%   % * Changed input arguments for consistency
%   % * Change input naming to match general form (parameters, inputs)
%   %   % given by fcn_VD_FirstOrderEngineModelRK4
% - In fcn_VD_kinematicPointMassModelRK4
%   % * Changed input arguments for consistency
%   % * Change input naming to match general form (parameters, inputs)
%   %   % given by fcn_VD_FirstOrderEngineModelRK4
% - In script_test_fcn_VD_kinematicPointMassModelRK4
%   % * Updated the function inputs for consistency between functions
% - In script_compare_kinematicPointMass_MATvsSIM
%   % * Changed input naming to match general form (parameters, inputs)
% - In fcn_VD_kinematicBicycleModelSimulink
%   % * Added explicit variable inport into model to prevent scope errors
% - In script_test_fcn_VD_kinematicBicycleModelSimulink
%   % * Updated the function inputs for consistency between functions
% - In fcn_VD_kinematicBicycleModelRK4
%   % * Changed input arguments for consistency
% - In script_test_fcn_VD_kinematicBicycleModelRK4
%   % * Updated the function inputs for consistency between functions
% - In script_test_fcn_VD_kinematicBicycleModel_manyVehiclesRK4
%   % * Updated the function inputs for consistency between functions
%   % * Changed input naming to match general form (parameters, inputs)
%
% 2026_09_10 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_body2GlobalCoordinatesDerivatives
%   % * Renamed function to more "standard" form
%   % * Created function from fcn_VD_Body2GlobalCoordinates in "old" folder
%   % * Changed number of input arguments
% - In script_test_fcn_VD_body2GlobalCoordinatesDerivatives
%   % * Wrote the code originally, 
% - In fcn_VD_body2GlobalCoordinateRK4
%   % * First write of fcn_VD_body2GlobalCoordinateRK4 function, using
%   %   % fcn_VD_kinematicPointMassModel as starter
% - In script_test_fcn_VD_body2GlobalCoordinateRK4
%   % * Wrote the code originally, using breakDataIntoLaps as starter
%
% 2026_09_14 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_createTransformMatrix
%   % * Wrote the code originally, 
%   % * Using breakDataIntoLaps as starter
% - In fcn_VD_createTransformMatrix
%   % * First write of function, 
%   % * using fcn_VD_derivativesKinematicPointMassModel as starter
%
% 2026_09_15 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_fitTransformationSVD
%   % * Wrote the code originally, 
%   % * Using fcn_VD_createTransformMatrix as starter
% - In fcn_VD_fitTransformationSVD
%   % * First write of function, 
%   % * using fcn_LiDARPoseEstimation_FitTransformationSVD as starter
%   % * See https://github.com/ivsg-psu/Publications_Journals_2025_JAVS_Cao_ExtrinsicCalibration
%
% 2026_09_16 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicPointMassModelRK4
%   % * Typo fixes in header
% - In script_test_fcn_VD_forwardReachabilityTreeRK4
%   % * Wrote the code originally, 
%   % * Using script_test_fcn_VD_kinematicPointMassModelRK4 as starter
% - In fcn_VD_forwardReachabilityTreeRK4
%   % * First write of function
%   % * Used fcn_VD_kinematicPointMassModelRK4 as starter
% - In fcn_VD_derivativesKinematicBicycleModel
%   % * Typo fix where variable X used twice in different contexts
% - In script_test_fcn_VD_convertTrajectoryToRelativeTransform
%   % * Wrote the code originally, 
%   % * Using script_test_fcn_VD_kinematicBicycleModelRK4 as starter
% - In fcn_VD_convertTrajectoryToRelativeTransform
%   % * First write of function
%   % * Used fcn_VD_forwardReachabilityTreeRK4 as starter
%
% (new release)
%
% 2026_10_21 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_derivatives2DOFBicycleModel
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
% - In fcn_VD_derivatives2DOFBicycleModel
%   % * First write of function, 
%   % * Using fcn_VD_kinematicBicycleModel as starter
% - In script_test_fcn_VD_2DOFBicycleModelRK4
%   % * Used script_test_fcn_VD_kinematicBicycleModelRK4 as starter
%   % * Copied material over from script_test_fcn_VD_bicycle2dofModel
% - In fcn_VD_2DOFBicycleModelRK4
%   % * Used fcn_VD_kinematicBicycleModelRK4 as starter
%   % * Copied material over from fcn_VD_bicycle2dofModel
%
% 2026_10_22 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_wheelVelocitiesBicycleModel
%   % * First write of script
%   % * Used script_test_fcn_VD_2DOFBicycleModelRK4 as starter
% - In fcn_VD_2DOFBicycleModelRK4
%   % * Used script_test_fcn_VD_2DOFBicycleModelRK4 as starter
%   % * Copied material over from fcn_VD_stWheelVelocity
%
% 2026_10_28 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingPlotSolution
%   % * First write of script
%   % * Used script_test_fcn_VD_plotStickFigure2DOFBicycleModel as starter
% - In fcn_VD_parkingPlotSolution
%   % * Used fcn_VD_plotStickFigure2DOFBicycleModel as starter
%
% 2026_10_29 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingCalcEntryArcExitPaths
%   % * First write of script
%   % * Used script_test_fcn_VD_parking+XYPhiToTU as starter
% - In fcn_VD_parkingCalcEntryArcExitPaths
%   % * Used fcn_VD_parking+XYPhiToTU as starter
%
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingFillStandardParkingTurnPath
%   % * First write of script
%   % * Used script_test_fcn_VD_parkingCalcEntryArcExitPaths as starter
% - In fcn_VD_parkingFillStandardParkingTurnPath
%   % * Used fcn_VD_parkingCalcEntry+ArcExitPaths as starter
% - In script_test_fcn_VD_parkingPlotParkingSpot
%   % * First write of script
%   % * Used script_test_fcn_VD_plotStick+Figure2DOFBicycleModel as starter
% - In fcn_VD_parkingPlotParkingSpot
%   % * Used fcn_VD_plotSt+ickFigure2DOFBicycleModel as starter
% - In script_test_fcn_VD_parkingPlotSolution
%   % * Created test cases for negative parking angles, entry, and exits
% - In fcn_VD_parkingPlotSolution
%   % * Modified to allow negative input angles
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Added xyPlottingPoints as an output
%
% (new release)
%
% 2026_11_04 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_getStudentVehicle
%   % * First write of the script
%   % * Used script_test_fcn_fcn_VDCore_get+StudentID as starter
% - In fcn_VD_getStudentVehicle
%   % * First write of the function
%   % * Used fcn_VDCore_getStudent+ID as starter
%
% (new release)
%
% 2026_11_04b by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_getStudentVehicle
%   % * Added cornering coefficient values
%   % * Added 0-60 times
%
% (new release)
%
% 2026_11_07 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_fill2DOFBicycleModelStateSpace
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
% - In fcn_VD_fill2DOFBicycleModelStateSpace
%   % * First write of function, 
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
% - In script_test_fcn_VD_derivatives2DOFBicycleModelStateSpace
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_derivativesKinematicBicycleModel as starter
% - In fcn_VD_derivatives2DOFBicycleModelStateSpace
%   % * First write of function, 
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
%   % * NOT complete yet
% - In script_test_fcn_VD_processParameters
%   % * First write of the script
%   % * Used script_test_fcn_VD_getStudentVehicle as starter
%   % * NOT complete yet
% - In fcn_VD_processParameters
%   % * First write of the function
%   % * Used fcn_VD_getStudentVehicle as starter
%
% (new release)
%
% 2026_11_08 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingGenerateRandomParkingSpot
%   % * First write of script
%   % * Used script_test_fcn_VD_parking+CalcEntryArcExitPaths as starter
% - In fcn_VD_parkingGenerateRandomParkingSpot
%   % * First write of function
%   % * Used fcn_VD_parkingCalcEntryArcExitPaths as starter
%
% (new release)
%
% 2026_11_10 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_st2dofStateSpace
%   % * Renamed the function
%   % * Used to be script_test_fcn_VD_fill2DOFBicycleModelStateSpace
% - In fcn_VD_st2dofStateSpace
%   % * Renamed function
%   % * Used to be fcn_VD_fill2DOFBicycleModelStateSpace
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Renamed function
%   % * Used to be called script_test_fcn_VD_derivatives2DOFBicycleModel
% - In fcn_VD_st2dofDerivatives
%   % * Renamed function
%   % * Used to be called fcn_VD_derivatives2DOFBicycleModel
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Renamed function
%   % * Used to be called script_test_fcn_VD_slipAnglesBicycleModel
% - In fcn_VD_st2dofSlipAngles
%   % * Renamed function
%   % * Used to be called fcn_VD_slipAnglesBicycleModel
% - In script_test_fcn_VD_st2dofTireForcesLinear
%   % * First write of script
%   % * Used script_test_fcn_VD_slipAnglesBicycleModel as starter
% - In fcn_VD_st2dofTireForcesLinear
%   % * Renamed function
%   % * Used to be called fcn_VD_stTireForceLinear
%   % * Changed inputs and outputs to be column vectors, not row vectors
% - In script_test_fcn_VD_st2dofTireForcesLinear
%   % * First write of script
%   % * Used script_test_fcn_VD_slipAnglesBicycleModel as starter
% - In fcn_VD_st2dofLateralDynamics
%   % * Renamed function
%   % * Used to be called fcn_VD_stLateralDynamics
%   % * Changed inputs and outputs to be column vectors, not row vectors
% - In fcn_VD_st2dofWheelVelocities
%   % * Renamed script for consistency
%   % * Copied material over from script_test_fcn_VD_wheelVelocitiesBicycleModel
% - In fcn_VD_st2dofWheelVelocities
%   % * Renamed function for consistency
%   % * Copied material over from fcn_VD_wheelVelocitiesBicycleModel
%
% 2026_11_11 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_st2dofSlipAngles
%   % * Updated header to match correct vehicleParameters structure
%   % * Changed inputs and outputs to 1x2 format, not 2x1
%   % * Added intermediate variable for debugging, velocityAnglesInRadians
%   % * Added flagUseLinear optional input to allow linear or nonlinear calculations
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Updated test cases to match change in formatting for inputs/outputs
%   % * Updated test cases to check new flag input
% - In fcn_VD_plotTimeSlipAngle
%   % * Added plot handles as output
%   % * Removed plot clearing
%   % * Updated figure naming
% - In script_test_fcn_VD_plotTimeSlipAngle
%   % * Added test cases to check plot handles
% - In script_compare_dtSlipAngles_MATvsSIM
%   % * Renamed script to be consistent with 2DOF testing
%   % * Updated fcn_VD_dtSlipAngle to new name, fcn_VD_st2dofSlipAngles
%   % * Updated vehicle variable name to vehicleParameters, for consistency
% - In script_test_fcn_VD_st2dofTireForcesLinear
%   % * Added test case to sweep through tire slips
% - In fcn_VD_st2dofStateSpace
%   % * Updated header to reflect parameter dependency
%   % * Fixed -1 error on cornering stiffnesses in matrix
% - In script_test_fcn_VD_plotTimeLateralTireForce
%   % * Renamed script
%   % * Previously named script_test_fcn_VD_plotLateralTireForce
% - In fcn_VD_plotTimeLateralTireForce
%   % * Added plot handles as output
%   % * Removed plot clearing
%   % * Updated figure naming
% - In script_test_fcn_VD_plotTimeLateralTireForce
%   % * Renamed script
%   % * Previously named script_test_fcn_VD_plotLateralTireForce
%   % * Added tests for handle outputs
% - In fcn_VD_st2dofTireForcesLinear
%   % * Fixed -1 sign error in cornering stiffness 
%   % * Negative because direction of rotation is negative from tire
%   %   to slip velocity vector)
% - In script_compare_dtTireForcesLinear_MATvsSIM
%   % * First write of script
%   % * Used script_compare_st2dofSlipAngles_MATvsSIM as starter
%
% 2026_11_12 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_body2GlobalCoordinatesDerivatives
%   % * Fixed bugs in header comment
% - In script_test_fcn_VD_st2dofDerivatives
%   % * Updated test cases to finish testing
% - In fcn_VD_st2dofDerivatives
%   % * Updated plotting outputs
% - In script_test_fcn_VD_steeringFillTestCase
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_st2dofDerivatives as starter
% - In fcn_VD_steeringFillTestCase
%   % * First write of function,
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
% - In script_test_fcn_VD_steeringApplyRateLimit
%   % * Wrote the code originally,
%   % * Used script_test_fcn_VD_st2dofDerivatives as starter
% - In fcn_VD_steeringApplyRateLimit
%   % * First write of function,
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
% - In script_test_fcn_VD_st2dofSimulink
%   % * First write of function
%   % * Used script_test_fcn_VD_kinematicBicycleModelSimulink as starter
% - In fcn_VD_st2dofSimulink
%   % * First write of function
%   % * Used fcn_VD_kinematicBicycleModelSimulink as starter
% - In script_compare_dt2dof_MATvsSIM
%   % * First write of function
%   % * Used script_compare_st2dofSlipAngles_MATvsSIM.m as template
% - In script_test_fcn_VD_steeringFillTestCase
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_st2dofDerivatives as starter
% - In fcn_VD_steeringFillTestCase
%   % * First write of function,
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_signalAddNoise
%   % * First write of function,
%   % * Using fcn_VD_derivatives2DOFBicycleModel as starter
% - In script_test_fcn_VD_signalAddNoise
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_st2dofDerivatives as starter
%
% (new release)
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_VDClass
%   % * Did major directory reorganization and renaming
%   % * Goal is to clearly separate and isolate the different dof models
% - In fcn_VD_plotTimeLateralVelocity
%   % * Updated the format to repo standards
% - In script_test_fcn_VD_plotTimeLateralVelocity
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_plotTimeLateralTireForce as starter
% - In fcn_VD_plotTimeYawRate
%   % * Updated the format to repo standards
%   % * Used fcn_VD_plotTimeLateralVelocity as a template
% - In script_test_fcn_VD_plotTimeYawRate
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_plotTimeLateralVelocity as starter
% - In fcn_VD_plotTimeYaw
%   % * Updated the format to repo standards
%   % * Used fcn_VD_plotTimeLateralVelocity as a template
% - In script_test_fcn_VD_plotTimeYaw
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_plotTimeLateralTireForce as starter
%
% (new release)
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_plotTimeSteeringInputs
%   % * Wrote the code originally, 
%   % * Used script_test_fcn_VD_plotTimeLateralTireForce as starter
% - In fcn_VD_plotTimeSteeringInputs
%   % * Wrote the code originally
%   % * Used fcn_VD_plotTimeLateralVelocity as template
%
% (new release)
%
% 2026_11_14 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_VDClass
%   % * Fixed flag_VDCLass_Folders_Initialized bug
%   % * Major changes to installer code so that it will work offline
%   %   % - Copied from script_demo_2026Spring
%
% 2026_11_29 by Sean Brennan, sbrennan@psu.edu
% - In script_demo_VDClass
%   % * Moved to IVSG template v1.1: settings this repo changes are in
%   %   % the "EDIT HERE" sections near the top; the install code is the
%   %   % verbatim "IVSG BOOTSTRAP" block at the end of this file, which
%   %   % also lists the dependencies before installing
%   % * Removed VDClass from its own dependency list. The demo installed
%   %   % a released copy of this repo into Utilities, so every fcn_VD_
%   %   % function was on the path twice
%   % * One short name, VD, for the function prefix, the environment
%   %   % flags and the folders flag. The demo used to set
%   %   % MATLABFLAG_VD2026_..., which no function reads (they read
%   %   % MATLABFLAG_VD_...), and its folders flag was
%   %   % flag_VDCLass_Folders_Initialized
%   % * Class repo: Submissions, StudentWork and Assignments are handled
%   %   % by the FlagClassRepo setting
%   % * Bootstrap v1.2: in a class repo, Submissions and StudentWork are
%   %   % created before the path is set, and only the folders listed in
%   %   % ProjectFolders go on the path (v1.1 also added Assignments and
%   %   % Submissions, and stopped with an error since this repo has no
%   %   % Assignments folder)
% - .gitignore: added Submissions/ and StudentWork/ (student work is
%   % never committed), LargeData/, and Office lock files
% - Removed leftover copies: the Laps images in Images, speedTest.m in
%   % the root folder, the older copy of
%   % script_VD_reproduceGaoChapter5Figs in PennDOTNIRA, and two of the
%   % three copies of the trajectory-replanning paper (one is kept in
%   % Documents)
%
% As script_demo_VD.m
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed script_demo_VDClass.m -> script_demo_VD.m with git mv, so the
%   % name matches the short name VD, which fcn_DebugTools_testRepoForRelease
%   % uses to find the demo (W064, D103). The old
%   % ToAddFromOld/script_demo_VD.m became ToAddFromOld/script_demo_VD_OLD.m
%   % so the two do not share a name.
% - The RepoShortName comment names the two debug flags in full, which the
%   % release check looks for as text (the bootstrap builds them with
%   % sprintf).
% - Data/reference_traversal.mat is now the only copy (the identical one
%   % in ToAddFromOld/Datafiles was removed with git rm)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Steering controllers and their assessment, for the driver-controller
%   % homework (HW1), all in Functions/Controllers:
%   % * fcn_VD_steeringController: one function, controller chosen by
%   %   % name (lookAheadP, lookAheadPD, lookAheadPID, stateFeedback);
%   %   % controller states passed in and out step to step
%   % * fcn_VD_st2dofClosedLoopControllerRK4: st2dof closed loop with any
%   %   % of those controllers, sampled once per step
%   % * fcn_VD_pathTrackingError: lateral error and station of every
%   %   % driven point; worst-case and RMS summaries
%   % * fcn_VD_assessSignal, fcn_VD_errorAssessment (lateral error, or
%   %   % arrival-time error against a reference trajectory),
%   %   % fcn_VD_inputAssessment (steering angle and rate),
%   %   % fcn_VD_driverAssessment (a struct array of tests: pass/fail and
%   %   % time of first failure)
%   % * fcn_VD_evaluateSteeringController (grades a setting over several
%   %   % maneuvers, warns above 0.7 g) and fcn_VD_tuneSteeringController
%   %   % (grid search of any controller parameters)
% - Functions/VD_Utilities/fcn_VD_fillStandardReferencePath: the standard
%   % lane change and intersection corner paths
% - script_demo_VD_steeringControllers.m (root): controllers by name, then
%   % grading and tuning
% - Real tests for 21 placeholder test scripts (st5dof, dt7dof, one plot
%   % function); two bugs found and kept as BUG cases (B001 aligning
%   % moment at negative slip, B002 fast mode still plots)
% - README: purpose (research first, first use for classwork in 2026),
%   % guideline C8 (paths vs trajectories), and a section on assessing
%   % path and trajectory tracking
% - Claude starter kit added (CLAUDE.md, .claude/, Documents/Claude/)
%
% (new release)
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Simulink's working files (.slxc cache files, slprj build folders) now
%   % go to a scratch folder outside the repository (W035, D034):
%   % * fcn_VD_setSimulinkFileFolders (Functions/VD_Utilities), with its
%   %   test script, points Simulink's cache and code generation folders
%   %   to VDClass_SimulinkCache in the computer's temporary folder.
%   % * Called right after the installer below, and before every run in
%   %   the Simulink wrappers (st2dof, kinematic point mass, kinematic
%   %   bicycle, first-order engine, st2dof closed loop), the Simulink
%   %   test scripts that call sim directly, and the two MATLAB vs
%   %   Simulink comparison scripts.
% - README: "How a simulation works", with the two signal-flow diagrams
%   % (Images/), and a design note for the demo menu
%   % (Documents/Documentation_VDClass_DemoFlow.md).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD
%   % * Calls functions by their new names (W043, D066)
%   % * Opens with a menu of demos (W033 round 1, D029, D071, D072; the
%   %   % CarMesh3D pattern): new-user demos first, then one per group for
%   %   % programmers. The list lives in Functions/Demos/
%   %   % fcn_VD_demoRunExample (EDIT HERE block), which prints each demo's
%   %   % commands and then runs them. Demos not built yet say "coming".
%   % * The vehicle-parameter demo (fcn_VD_getStudentVehicle) now works on a
%   %   % temporary copy: before, it saved over
%   %   % Data/vehicleParameters_2013ToyotaPriusFour.mat
%   % * New menu entry: the last chance to avoid an obstacle (W042, D059)
%   % * Menu, after Sean's try (2026-12-05 23:45): every option calls one
%   %   % script and prints only the line or two that run it (again after
%   %   % the demo, so it is not scrolled away); each option says about
%   %   % how long it takes; options that run come before "coming" ones;
%   %   % new: the closed-loop workflow, and the controller search as its
%   %   % own (slow) option
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD
%   % * Menu items 4 and 5 are now Workflow 3a (script_demo_VD_trackOneSetting:
%   %   % one setting on a sharp lane change, dt7dof at a held 25 m/s,
%   %   % animated and scored) and 3b (script_demo_VD_tuneLookAhead: the
%   %   % trade-off plane and its Pareto front, the search run live), told
%   %   % in assertion-evidence style (D073 to D081). The old controller
%   %   % demo, script_demo_VD_steeringControllers, is off the menu
%   % * Images/tuneLookAheadController.gif, for the README
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD (the menu, Functions/Demos/fcn_VD_demoRunExample)
%   % * New menu demo workZoneGravel (script_demo_VD_workZoneGravel, about
%   %   % 5 min, W061, D089 to D101): a 45 mph work zone shifts traffic
%   %   % onto a gravel shoulder; a tightly tuned and a gentle look-ahead
%   %   % driver are simulated live over shorter tapers, a moving gravel
%   %   % patch and softer tires; the error is signed, so each claim says
%   %   % which side a car leaves on (cones or shoulder)
%   % * New menu demo plotting (script_demo_VD_plotting, W051); every
%   %   % menu item is now built
% - New functions
%   % * fcn_VD_controllerDriverSpeedProportionalIntegral: PI speed keeping
%   %   % with anti-windup (W063)
%   % * fcn_VD_maneuverEnvelopesNoManeuverZone: start positions from which
%   %   % no maneuver misses an obstacle (W049)
% - Changed functions (calls without the new options are unchanged)
%   % * fcn_VD_fillStandardReferencePath: new path 'workZoneShift' (MUTCD
%   %   % shifting taper, cone positions in pathInfo)
%   % * fcn_VD_dt7dofRK4: option StiffnessReferenceFriction, cornering
%   %   % stiffness that follows the road friction under each wheel
%   % * fcn_VD_maneuverEnvelopesCapability: option Model="st2dof" (W041)
%   % * The plot functions take an axes handle (AxesHandle, W051)
%   % * fcn_VD_plotStickFigure2DOFBicycleModel: isfield bug fixed (W057)
%   % * Brush tire aligning moment uses each wheel's patch length (B006)
% - Images/tuneLookAheadController.gif redrawn from the demo's own run
%   % (W062); Documents/Documentation_VDClass_dt7dofControllerMap.md (W008)
%
% 2026_12_08b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Path-following controllers renamed and moved from Functions/Controllers
%   % to Functions/ControllersDriver, beside the speed controllers (W064,
%   % D083, D087, D102). The old names no longer run (no wrappers); the
%   % README lists old and new names:
%   % * fcn_VD_steeringController -> fcn_VD_controllerDriverPath
%   % * fcn_VD_steeringLookAheadController -> fcn_VD_controllerDriverPathLookAhead
%   % * fcn_VD_evaluateSteeringController -> fcn_VD_controllerDriverPathEvaluate
%   % * fcn_VD_tuneSteeringController -> fcn_VD_controllerDriverPathTune
%   % * fcn_VD_pathLateralOffset moved, name unchanged
% - The old dt7dof and st5dof test scripts step with
%   % fcn_VD_simulateRungeKutta, one step per call inside their for loop
%   % (W005, D103); same results
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Every demo but this one moved from the root to DemoScripts/, which is
%   % now on the path (ProjectFolders); the menu still runs them by name
% - New tire model fcn_VD_tireSaturatedLinear (Functions/TireModels): the
%   % linear tire, capped at full skid; its moment is force times trail
% - Brush tire aligning moment halved (B008): contact_patch_length is the
%   % patch's full length, and the brush code now uses half of it, as
%   % brush theory's formula expects (MATLAB and Simulink)
% - Tire models: fcn_VD_plotTireCurves (lateral, longitudinal and aligning
%   % moment, divided by the normal force, for any tire model);
%   % fcn_VD_tireMagicFormula in its stages, with load-dependent
%   % coefficients (fcn_VD_tireMagicFormulaCoefficients1989, ...MF52);
%   % Documents/Documentation_VDClass_TireCurves.md
% - MATLAB and Simulink: fcn_VD_st5dofSimulink and fcn_VD_dt7dofSimulink
%   % run the models inside a function; open-loop comparison scripts
%   % agree to about 1E-10 (W066). Aligning-moment sign fixed in 8
%   % Simulink brush models (B007, W067)
% - st5dof and dt7dof functions check inputs with DebugTools; NaN inputs
%   % are now refused (W007)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New folder Functions/BodyMotion with fcn_VD_calcBodyPitchRollFromAccel:
%   % body pitch and roll from the forward and sideways accelerations, in
%   % degrees per g (quasi-static), taken from AnimateCar3D so other repos
%   % use VDClass for it
%
% 2026_12_11c by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Routes from OpenStreetMap (W096, D129, D130), new folder Functions/Maps:
%   % * fcn_VD_osmRead, fcn_VD_osmFindPlace, fcn_VD_osmRoadGraph,
%   %   % fcn_VD_osmRoute, fcn_VD_osmRouteToPath: from a map file and two
%   %   % place names to a reference path [X Y] with speed limits
%   % * fcn_VD_plotDriveOnMap: a drive on a map, colored by speed, or with
%   %   % a camera that follows the car
% - In Functions/ControllersDriver:
%   % * fcn_VD_planSpeedFrictionLimited: the fastest speed along a path that
%   %   % the tires and the engine allow
%   % * fcn_VD_controllerDriverSpeedPlan: follows that plan (TorqueController)
% - New demo script_demo_VD_osmRouteDrive, menu option 7, and data,
%   % Data/OSM_PennStateUniversityPark (ODbL)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In this script: IVSG BOOTSTRAP v1.2 replaced by v1.3 (W098), copied
%   % from Errata_MATLAB_Templates:
%   % * Each run now takes off the MATLAB path, for this session only, the
%   %   % folders of other projects that could hide this repo's functions
%   %   % (fcn_DebugTools_cleanPath), and prints each one
%   % * Every folder of another git repository is taken off too, even with no
%   %   % function name in common (B013, D133), until DebugTools does it
%   % * The menu shows the result above its table, since it clears the
%   %   % Command Window as it opens (B013)
%   % * The list of libraries moved from this script to dependencies.json
%   % * GetUserInputPath and PrepareSubmission: only their Functions folders
%   %   % are put on the path, not the whole library
% - Demo script_demo_VD_osmRouteDrive: the drive is played live in one
%   % window, three ways at once (W105). fcn_VD_plotDriveOnMap has the new
%   % view "all" and Animate, and an open figure keeps its place (B014)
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
% The setup below takes off the path the folders of other projects that
% could hide this repo's functions, and prints them. The menu then clears
% the Command Window, so the menu shows the result again, above its table
% (see "The demo menu").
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

%% Take every other repository off the MATLAB path
% The setup's clean-up (fcn_DebugTools_cleanPath) keeps a folder of another
% project when none of its function names match this repo's, so VDCore's
% folders, for example, stayed. This takes off every folder that belongs
% to another git repository, for this session only; personal folders and
% MATLAB add-ons stay (D133). Temporary: DebugTools was asked to do this
% (W099); then this section and fcn_INTERNAL_findRepoRoot can go.
for thisFolder = setdiff(strsplit(path, pathsep), {''})
	if ~startsWith(thisFolder{1}, matlabroot)
		repoRoot = fcn_INTERNAL_findRepoRoot(thisFolder{1});
		if ~isempty(repoRoot) && ~strcmpi(repoRoot, pwd)
			rmpath(thisFolder{1});
		end
	end
end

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
% A menu, in the Command Window, of what can be demonstrated (W033, D029):
% type an option's number and press Enter. Each option says about how
% long it takes. Each demo is a script: the menu prints the line or two
% that run it, so they can be copied and pasted, then runs them here, so
% their results are in this workspace afterward. Options marked
% "(coming)" are planned and run nothing yet; they are listed after the
% ones that run. q leaves the menu; s clears
% the "shown" marks. The menu remembers which demos were shown in
% Data/answersSoFar_VD_demo.mat (git-ignored).
% The list of demos lives in one place: the EDIT HERE block of
% Functions/Demos/fcn_VD_demoRunExample.m.
% EDIT HERE: false skips the menu (for example, to only install)
flagShowDemoMenu = true;

if flagShowDemoMenu
	demoExamples = fcn_VD_demoRunExample('examples');
	% Demos that run come first, in list order; the "coming" ones after them
	demoExamples = [demoExamples([demoExamples.IsBuilt]) demoExamples(~[demoExamples.IsBuilt])];
	clear demoMenu
	for ith_example = 1:numel(demoExamples)
		if demoExamples(ith_example).Group == "newUsers"
			groupText = 'NEW USERS';
		else
			groupText = 'PROGRAMMERS';
		end
		demoMenu(ith_example).MenuChar = sprintf('%.0f', ith_example); %#ok<SAGROW>
		demoMenu(ith_example).Text = sprintf('%s: %s (%s)', groupText, demoExamples(ith_example).Title, ...
			demoExamples(ith_example).RunTime);
		% (runs the demo, prints its few lines again, since the demo's own
		% output scrolls them away, marks it shown, and waits before the
		% menu returns; the menu passes this text through sprintf, so it
		% holds no % or \)
		demoMenu(ith_example).FunctionSubmission = sprintf(['fcn_VD_demoRunExample(''%s''); fcn_VD_demoRunExample(''last''); ' ...
			'answers{%.0f} = ''shown''; disp(''The lines that ran this demo are printed just above. Press any key to return to the menu.''); pause;'], ...
			demoExamples(ith_example).Name, ith_example);
	end
	demoMenu(end+1).MenuChar = 's';
	demoMenu(end).Text = 'Start over: clear the "shown" marks';
	demoMenu(end).FunctionSubmission = 'answers = cell(size(answers));';
	demoMenu(end+1).MenuChar = 'q';
	demoMenu(end).Text = 'Quit the menu (the lines that ran the last demo are printed again)';
	demoMenu(end).FunctionSubmission = 'flag_exitMain = 1;';
	[demoMenu.AnswerDefault] = deal(' ');
	[demoMenu.FunctionMore] = deal('');
	[demoMenu.isAllowableMenuOption] = deal(true);
	[demoMenu.AssignmentString] = deal('VD_demo');

	% Above the table: what the path clean-up did. Another repo's folders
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
	demoMenu(1).MenuHeader = [pathCleanUpLines, {''}];

	fcn_DebugTools_menuManageSelections(demoMenu);

	% Leaving the menu: the last demo's commands again, to copy
	fcn_VD_demoRunExample('last');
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
