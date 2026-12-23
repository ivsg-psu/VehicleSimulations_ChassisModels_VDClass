# The retired files: what would move, and what would stay

*List for Q361 (card #2, W012). Made 2026-12-23 00:17 by Claude, by script (`Project_VDClass/scratch/Q361_list.pl`). **Moved so far (Sean, 2026-12-23 12:28 AM): 11 files of A1. A1.6 and A1.11 stay (demo and discussion, W159). A2 to A4 are checked (next section) and have not moved.** File names are links.*

| Group | Files | On the MATLAB path today | Proposal |
|---|---|---|---|
| **A** Old code inside `Functions/` | 75 | yes | move to `Archive/` |
| **B** Old names that still work, with their test | 40 | yes | **stay** |
| **C** `ToAddFromOld/` | 124 | no | **stay**: already out of the way |

**What moving means:** the file stays in the repo, under `Archive/`, with its history. MATLAB no longer finds it by name. Moving it back is one step.

**Checked:** no live `.m` file calls a file of group A or B, outside comments (searched by name in `Functions`, `DemoScripts`, `Data` and the root), and none of the 83 live Simulink models names one in a block. **Not checked:** other repos, and students' own code.

**To keep a file where it is,** name its number (for example "keep A3.4").

## What the checks of 2026-12-23 found
- **A2 and A3 (52 files, 34 function names):** 440 active `.m` files searched for the original names, without `DEPRECATED_` or `_OLD`. 15 names are still called (6 to 15 files each), and each has an active function that receives the call. The other 19 are called by nothing: the 16 `plotCompare` names, `plotTimeSteeringAngle` (its callers use `fcn_VD_plotTimeSteeringInputs` since 2026-12-02), `plotStationFrictionUtilization` and `plotTimeLateralOffsetError`.
- **A4 (10 scripts):** 8 are covered today and 2 are not. All ten only draw plots; today's comparisons also fail when the two differ.

| No. | Old comparison | Today |
|---|---|---|
| A4.1 | slip angles, old bicycle | `script_compare_dt2dofSlipAngles_MATvsSIM` |
| A4.2 | dt7dof with steering and speed control | **missing** (W158) |
| A4.3 | dt7dof with steering control (it runs the path-following model) | `script_compare_dt7dofPathFollowing_MATvsSIM` |
| A4.4 | dt7dof | `script_compare_dt7dofOpenLoop_MATvsSIM` |
| A4.5 | dt7dof aligning moments | `script_test_mdl_VD_dt7dofAligningMomentsBrush` |
| A4.6 | dt7dof normal forces | `script_test_mdl_VD_dt7dofNormalForces` |
| A4.7 | dt7dof tire forces | Fx, Fy inside `script_compare_dt7dofOpenLoop_MATvsSIM` |
| A4.8 | dt7dof wheel slips | Kappa inside the same script |
| A4.9 | st5dof with the friction estimator | **missing** (W158) |
| A4.10 | st5dof | `script_compare_st5dofOpenLoop_MATvsSIM` |

## A1. Old bicycle model and reachability code (`Functions/DEPRECATED/`): 13 files
Holds the five tests that fail in every run (A1.8 to A1.12). The names in the last column for A1.3 and A1.5 are guesses by Claude; the others come from the histories and headers of the new files.

| No. | File | Used today instead |
|---|---|---|
| A1.1 | [fcn_VD_2DOFBicycleModelRK4.m](../../Archive/fcn_VD_2DOFBicycleModelRK4.m), moved | `fcn_VD_st2dofRK4` |
| A1.2 | [fcn_VD_Body2GlobalCoordinates.m](../../Archive/fcn_VD_Body2GlobalCoordinates.m), moved | `fcn_VD_body2GlobalCoordinatesDerivatives` |
| A1.3 | [fcn_VD_bicycle2dofModel.m](../../Archive/fcn_VD_bicycle2dofModel.m), moved | `fcn_VD_st2dofDerivatives` |
| A1.4 | [fcn_VD_checkInputsToFunctions.m](../../Archive/fcn_VD_checkInputsToFunctions.m), moved | checks inside each function |
| A1.5 | [fcn_VD_derivatives2DOFBicycleModelStateSpace.m](../../Archive/fcn_VD_derivatives2DOFBicycleModelStateSpace.m), moved | `fcn_VD_st2dofStateSpace` |
| A1.6 | [fcn_VD_rotateReachabilityTree.m](../../Functions/DEPRECATED/fcn_VD_rotateReachabilityTree.m) | nothing by that name |
| A1.7 | [mdl_VD_BicycleModel.slx](../../Archive/mdl_VD_BicycleModel.slx), moved | nothing by that name |
| A1.8 | [script_test_fcn_VD_2DOFBicycleModelRK4.m](../../Archive/script_test_fcn_VD_2DOFBicycleModelRK4.m), moved | a test of the old code |
| A1.9 | [script_test_fcn_VD_bicycle2dofModel.m](../../Archive/script_test_fcn_VD_bicycle2dofModel.m), moved | a test of the old code |
| A1.10 | [script_test_fcn_VD_derivatives2DOFBicycleModelStateSpace.m](../../Archive/script_test_fcn_VD_derivatives2DOFBicycleModelStateSpace.m), moved | a test of the old code |
| A1.11 | [script_test_fcn_VD_rotateReachabilityTree.m](../../Functions/DEPRECATED/script_test_fcn_VD_rotateReachabilityTree.m) | a test of the old code |
| A1.12 | [script_test_fcn_VD_wheelVelocitiesBicycleModel.m](../../Archive/script_test_fcn_VD_wheelVelocitiesBicycleModel.m), moved | a test of the old code |
| A1.13 | [script_test_mdl_VD_BicycleModel.m](../../Archive/script_test_mdl_VD_BicycleModel.m), moved | a test of the old code |

## A2. Old plotting functions (`Functions/VD_Utilities_Bicycle/`): 19 files
The file names start with `DEPRECATED_`, so calling the old function name does not reach them today either.

| No. | File | Used today instead |
|---|---|---|
| A2.1 | [DEPRECATED_fcn_VD_plotCompareAligningMoment.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareAligningMoment.m) | nothing: plots two runs together |
| A2.2 | [DEPRECATED_fcn_VD_plotCompareLateralTireForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareLateralTireForce.m) | nothing: plots two runs together |
| A2.3 | [DEPRECATED_fcn_VD_plotCompareLongitudinalTireForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareLongitudinalTireForce.m) | nothing: plots two runs together |
| A2.4 | [DEPRECATED_fcn_VD_plotCompareNormalForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareNormalForce.m) | nothing: plots two runs together |
| A2.5 | [DEPRECATED_fcn_VD_plotCompareSlipAngle.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareSlipAngle.m) | nothing: plots two runs together |
| A2.6 | [DEPRECATED_fcn_VD_plotCompareSteeringAngle.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareSteeringAngle.m) | nothing: plots two runs together |
| A2.7 | [DEPRECATED_fcn_VD_plotCompareWheelSlip.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareWheelSlip.m) | nothing: plots two runs together |
| A2.8 | [DEPRECATED_fcn_VD_plotCompareWheelSpeed.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareWheelSpeed.m) | nothing: plots two runs together |
| A2.9 | [DEPRECATED_fcn_VD_plotCompareWheelTorque.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotCompareWheelTorque.m) | nothing: plots two runs together |
| A2.10 | [DEPRECATED_fcn_VD_plotTimeAligningMoment.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeAligningMoment.m) | `fcn_VD_plotTimeAligningMoment` |
| A2.11 | [DEPRECATED_fcn_VD_plotTimeFriction.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeFriction.m) | `fcn_VD_plotTimeFriction` |
| A2.12 | [DEPRECATED_fcn_VD_plotTimeLateralTireForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeLateralTireForce.m) | `fcn_VD_plotTimeLateralTireForce` |
| A2.13 | [DEPRECATED_fcn_VD_plotTimeLongitudinalTireForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeLongitudinalTireForce.m) | `fcn_VD_plotTimeLongitudinalTireForce` |
| A2.14 | [DEPRECATED_fcn_VD_plotTimeNormalForce.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeNormalForce.m) | `fcn_VD_plotTimeNormalForce` |
| A2.15 | [DEPRECATED_fcn_VD_plotTimeSlipAngle.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeSlipAngle.m) | `fcn_VD_plotTimeSlipAngle` |
| A2.16 | [DEPRECATED_fcn_VD_plotTimeSteeringAngle.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeSteeringAngle.m) | `fcn_VD_plotTimeSteeringInputs` |
| A2.17 | [DEPRECATED_fcn_VD_plotTimeWheelSlip.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeWheelSlip.m) | `fcn_VD_plotTimeWheelSlip` |
| A2.18 | [DEPRECATED_fcn_VD_plotTimeWheelSpeed.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeWheelSpeed.m) | `fcn_VD_plotTimeWheelSpeed` |
| A2.19 | [DEPRECATED_fcn_VD_plotTimeWheelTorque.m](../../Functions/VD_Utilities_Bicycle/DEPRECATED_fcn_VD_plotTimeWheelTorque.m) | `fcn_VD_plotTimeWheelTorque` |

## A3. Old plotting functions (`Functions/VD_plot/`): 33 files
The file names end in `_OLD`. The folder `OLD_willNotBeImplemented` holds the "compare" plots, which have no newer version.

| No. | File | Used today instead |
|---|---|---|
| A3.1 | [fcn_VD_plotStationFrictionUtilization_OLD.m](../../Functions/VD_plot/fcn_VD_plotStationFrictionUtilization_OLD.m) | nothing by that name |
| A3.2 | [fcn_VD_plotTimeAligningMoment_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeAligningMoment_OLD.m) | `fcn_VD_plotTimeAligningMoment` |
| A3.3 | [fcn_VD_plotTimeFriction_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeFriction_OLD.m) | `fcn_VD_plotTimeFriction` |
| A3.4 | [fcn_VD_plotTimeLateralAcceleration_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeLateralAcceleration_OLD.m) | `fcn_VD_plotTimeLateralAcceleration` |
| A3.5 | [fcn_VD_plotTimeLateralOffsetError_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeLateralOffsetError_OLD.m) | nothing by that name |
| A3.6 | [fcn_VD_plotTimeLongitudinalAcceleration_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeLongitudinalAcceleration_OLD.m) | `fcn_VD_plotTimeLongitudinalAcceleration` |
| A3.7 | [fcn_VD_plotTimeLongitudinalVelocity_OLD.m](../../Functions/VD_plot/fcn_VD_plotTimeLongitudinalVelocity_OLD.m) | `fcn_VD_plotTimeLongitudinalVelocity` |
| A3.8 | [fcn_VD_plotTimeLateralTireForce_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeLateralTireForce_OLD.m) | `fcn_VD_plotTimeLateralTireForce` |
| A3.9 | [fcn_VD_plotTimeLateralVelocity_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeLateralVelocity_OLD.m) | `fcn_VD_plotTimeLateralVelocity` |
| A3.10 | [fcn_VD_plotTimeLongitudinalTireForce_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeLongitudinalTireForce_OLD.m) | `fcn_VD_plotTimeLongitudinalTireForce` |
| A3.11 | [fcn_VD_plotTimeNormalForce_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeNormalForce_OLD.m) | `fcn_VD_plotTimeNormalForce` |
| A3.12 | [fcn_VD_plotTimeSteeringAngle_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeSteeringAngle_OLD.m) | `fcn_VD_plotTimeSteeringInputs` |
| A3.13 | [fcn_VD_plotTimeWheelSlip_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeWheelSlip_OLD.m) | `fcn_VD_plotTimeWheelSlip` |
| A3.14 | [fcn_VD_plotTimeWheelSpeed_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeWheelSpeed_OLD.m) | `fcn_VD_plotTimeWheelSpeed` |
| A3.15 | [fcn_VD_plotTimeWheelTorque_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeWheelTorque_OLD.m) | `fcn_VD_plotTimeWheelTorque` |
| A3.16 | [fcn_VD_plotTimeYawRate_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeYawRate_OLD.m) | `fcn_VD_plotTimeYawRate` |
| A3.17 | [fcn_VD_plotTimeYaw_OLD.m](../../Functions/VD_plot/OLD_finished/fcn_VD_plotTimeYaw_OLD.m) | `fcn_VD_plotTimeYaw` |
| A3.18 | [fcn_VD_plotCompareAligningMoment_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareAligningMoment_OLD.m) | nothing: plots two runs together |
| A3.19 | [fcn_VD_plotCompareLateralAcceleration_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLateralAcceleration_OLD.m) | nothing: plots two runs together |
| A3.20 | [fcn_VD_plotCompareLateralTireForce_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLateralTireForce_OLD.m) | nothing: plots two runs together |
| A3.21 | [fcn_VD_plotCompareLateralVelocity_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLateralVelocity_OLD.m) | nothing: plots two runs together |
| A3.22 | [fcn_VD_plotCompareLongitudinalAcceleration_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLongitudinalAcceleration_OLD.m) | nothing: plots two runs together |
| A3.23 | [fcn_VD_plotCompareLongitudinalTireForce_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLongitudinalTireForce_OLD.m) | nothing: plots two runs together |
| A3.24 | [fcn_VD_plotCompareLongitudinalVelocity_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareLongitudinalVelocity_OLD.m) | nothing: plots two runs together |
| A3.25 | [fcn_VD_plotCompareNormalForce_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareNormalForce_OLD.m) | nothing: plots two runs together |
| A3.26 | [fcn_VD_plotCompareSlipAngle_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareSlipAngle_OLD.m) | nothing: plots two runs together |
| A3.27 | [fcn_VD_plotCompareSteeringAngle_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareSteeringAngle_OLD.m) | nothing: plots two runs together |
| A3.28 | [fcn_VD_plotCompareTrajectory_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareTrajectory_OLD.m) | nothing: plots two runs together |
| A3.29 | [fcn_VD_plotCompareWheelSlip_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareWheelSlip_OLD.m) | nothing: plots two runs together |
| A3.30 | [fcn_VD_plotCompareWheelSpeed_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareWheelSpeed_OLD.m) | nothing: plots two runs together |
| A3.31 | [fcn_VD_plotCompareWheelTorque_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareWheelTorque_OLD.m) | nothing: plots two runs together |
| A3.32 | [fcn_VD_plotCompareYawRate_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareYawRate_OLD.m) | nothing: plots two runs together |
| A3.33 | [fcn_VD_plotCompareYaw_OLD.m](../../Functions/VD_plot/OLD_willNotBeImplemented/fcn_VD_plotCompareYaw_OLD.m) | nothing: plots two runs together |

## A4. Old comparison scripts (`Functions/ComparisonScripts/`): 10 files

| No. | File | Used today instead |
|---|---|---|
| A4.1 | [OLD_script_compare_dt2dofSlipAngle_MATvsSIM.m](../../Functions/ComparisonScripts/OLD_script_compare_dt2dofSlipAngle_MATvsSIM.m) | nothing by that name |
| A4.2 | [script_compare_dt7dofModelWithFullControl_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dt7dofModelWithFullControl_MATvsSIM.m) | nothing by that name |
| A4.3 | [script_compare_dt7dofModelWithSteeringControl_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dt7dofModelWithSteeringControl_MATvsSIM.m) | nothing by that name |
| A4.4 | [script_compare_dt7dofModel_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dt7dofModel_MATvsSIM.m) | nothing by that name |
| A4.5 | [script_compare_dtAligningMomentBrush_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dtAligningMomentBrush_MATvsSIM.m) | nothing by that name |
| A4.6 | [script_compare_dtNormalForce_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dtNormalForce_MATvsSIM.m) | nothing by that name |
| A4.7 | [script_compare_dtTireForceBrush_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dtTireForceBrush_MATvsSIM.m) | nothing by that name |
| A4.8 | [script_compare_dtWheelSlip_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_dtWheelSlip_MATvsSIM.m) | nothing by that name |
| A4.9 | [script_compare_st5dofModelFriction_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_st5dofModelFriction_MATvsSIM.m) | nothing by that name |
| A4.10 | [script_compare_st5dofModel_MATvsSIM.m](../../Functions/ComparisonScripts/ToAddFromOld/script_compare_st5dofModel_MATvsSIM.m) | nothing by that name |

## B. Old names that still work: 40 files, staying
Each is a few lines that warn once and call the new name, so older code keeps running.

| No. | Old name | Calls |
|---|---|---|
| B.1 | [fcn_VD_5dofStateEquation.m](../../Functions/DEPRECATED/fcn_VD_5dofStateEquation.m) | `fcn_VD_st5dofStateEquation` |
| B.2 | [fcn_VD_7dofStateEquation.m](../../Functions/DEPRECATED/fcn_VD_7dofStateEquation.m) | `fcn_VD_dt7dofStateEquation` |
| B.3 | [fcn_VD_body2GlobalCoordinateRK4.m](../../Functions/DEPRECATED/fcn_VD_body2GlobalCoordinateRK4.m) | `fcn_VD_body2GlobalCoordinatesRK4` |
| B.4 | [fcn_VD_derivativesFirstOrderEngineModel.m](../../Functions/DEPRECATED/fcn_VD_derivativesFirstOrderEngineModel.m) | `fcn_VD_FirstOrderEngineModelDerivatives` |
| B.5 | [fcn_VD_derivativesKinematicBicycleModel.m](../../Functions/DEPRECATED/fcn_VD_derivativesKinematicBicycleModel.m) | `fcn_VD_kinematicBicycleDerivatives` |
| B.6 | [fcn_VD_derivativesKinematicPointMassModel.m](../../Functions/DEPRECATED/fcn_VD_derivativesKinematicPointMassModel.m) | `fcn_VD_kinematicPointMassDerivatives` |
| B.7 | [fcn_VD_dtAligningMomentBrush.m](../../Functions/DEPRECATED/fcn_VD_dtAligningMomentBrush.m) | `fcn_VD_dt7dofAligningMomentsBrush` |
| B.8 | [fcn_VD_dtCombinedSlip.m](../../Functions/DEPRECATED/fcn_VD_dtCombinedSlip.m) | `fcn_VD_dt7dofCombinedSlips` |
| B.9 | [fcn_VD_dtNormalForce.m](../../Functions/DEPRECATED/fcn_VD_dtNormalForce.m) | `fcn_VD_dt7dofNormalForces` |
| B.10 | [fcn_VD_dtSlipAngle.m](../../Functions/DEPRECATED/fcn_VD_dtSlipAngle.m) | `fcn_VD_dt7dofSlipAngles` |
| B.11 | [fcn_VD_dtTireForceBrush.m](../../Functions/DEPRECATED/fcn_VD_dtTireForceBrush.m) | `fcn_VD_dt7dofTireForcesBrush` |
| B.12 | [fcn_VD_dtWheel2BodyCoordinates.m](../../Functions/DEPRECATED/fcn_VD_dtWheel2BodyCoordinates.m) | `fcn_VD_dt7dofWheel2BodyCoordinates` |
| B.13 | [fcn_VD_dtWheelSlip.m](../../Functions/DEPRECATED/fcn_VD_dtWheelSlip.m) | `fcn_VD_dt7dofWheelSlips` |
| B.14 | [fcn_VD_dtWheelVelocity.m](../../Functions/DEPRECATED/fcn_VD_dtWheelVelocity.m) | `fcn_VD_dt7dofWheelVelocities` |
| B.15 | [fcn_VD_estimateFrictionCoefficient.m](../../Functions/DEPRECATED/fcn_VD_estimateFrictionCoefficient.m) | `fcn_VD_dt7dofEstimateFrictionCoefficient` |
| B.16 | [fcn_VD_kinematicBicycleModelRK4.m](../../Functions/DEPRECATED/fcn_VD_kinematicBicycleModelRK4.m) | `fcn_VD_kinematicBicycleRK4` |
| B.17 | [fcn_VD_kinematicBicycleModelSimulink.m](../../Functions/DEPRECATED/fcn_VD_kinematicBicycleModelSimulink.m) | `fcn_VD_kinematicBicycleSimulink` |
| B.18 | [fcn_VD_kinematicPointMassModelRK4.m](../../Functions/DEPRECATED/fcn_VD_kinematicPointMassModelRK4.m) | `fcn_VD_kinematicPointMassRK4` |
| B.19 | [fcn_VD_kinematicPointMassModelSimulink.m](../../Functions/DEPRECATED/fcn_VD_kinematicPointMassModelSimulink.m) | `fcn_VD_kinematicPointMassSimulink` |
| B.20 | [fcn_VD_lookAheadLatController.m](../../Functions/DEPRECATED/fcn_VD_lookAheadLatController.m) | `fcn_VD_dt7dofLookAheadLatController` |
| B.21 | [fcn_VD_maneuverBlocked.m](../../Functions/DEPRECATED/fcn_VD_maneuverBlocked.m) | `fcn_VD_maneuverEnvelopesBlocked` |
| B.22 | [fcn_VD_maneuverCapability.m](../../Functions/DEPRECATED/fcn_VD_maneuverCapability.m) | `fcn_VD_maneuverEnvelopesCapability` |
| B.23 | [fcn_VD_maneuverEnvelope.m](../../Functions/DEPRECATED/fcn_VD_maneuverEnvelope.m) | `fcn_VD_maneuverEnvelopesSimulate` |
| B.24 | [fcn_VD_maneuverEnvelopePlace.m](../../Functions/DEPRECATED/fcn_VD_maneuverEnvelopePlace.m) | `fcn_VD_maneuverEnvelopesPlace` |
| B.25 | [fcn_VD_maneuverGrowObstacle.m](../../Functions/DEPRECATED/fcn_VD_maneuverGrowObstacle.m) | `fcn_VD_maneuverEnvelopesGrowObstacle` |
| B.26 | [fcn_VD_maneuverPointOfNoReturn.m](../../Functions/DEPRECATED/fcn_VD_maneuverPointOfNoReturn.m) | `fcn_VD_maneuverEnvelopesPointOfNoReturn` |
| B.27 | [fcn_VD_maneuverPrimitives.m](../../Functions/DEPRECATED/fcn_VD_maneuverPrimitives.m) | `fcn_VD_maneuverEnvelopesPrimitives` |
| B.28 | [fcn_VD_maneuverTransform.m](../../Functions/DEPRECATED/fcn_VD_maneuverTransform.m) | `fcn_VD_maneuverEnvelopesTransform` |
| B.29 | [fcn_VD_snapLookAheadPoseOnToTraversal.m](../../Functions/DEPRECATED/fcn_VD_snapLookAheadPoseOnToTraversal.m) | `fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal` |
| B.30 | [fcn_VD_stAligningMomentBrush.m](../../Functions/DEPRECATED/fcn_VD_stAligningMomentBrush.m) | `fcn_VD_st5dofAligningMomentsBrush` |
| B.31 | [fcn_VD_stCombinedSlip.m](../../Functions/DEPRECATED/fcn_VD_stCombinedSlip.m) | `fcn_VD_st5dofCombinedSlips` |
| B.32 | [fcn_VD_stEstimateFrictionCoefficient.m](../../Functions/DEPRECATED/fcn_VD_stEstimateFrictionCoefficient.m) | `fcn_VD_st5dofEstimateFrictionCoefficient` |
| B.33 | [fcn_VD_stLateralDynamics.m](../../Functions/DEPRECATED/fcn_VD_stLateralDynamics.m) | `fcn_VD_st5dofLateralDynamics` |
| B.34 | [fcn_VD_stNormalForce.m](../../Functions/DEPRECATED/fcn_VD_stNormalForce.m) | `fcn_VD_st5dofNormalForces` |
| B.35 | [fcn_VD_stSlipAngle.m](../../Functions/DEPRECATED/fcn_VD_stSlipAngle.m) | `fcn_VD_st5dofSlipAngles` |
| B.36 | [fcn_VD_stTireForceBrush.m](../../Functions/DEPRECATED/fcn_VD_stTireForceBrush.m) | `fcn_VD_st5dofTireForcesBrush` |
| B.37 | [fcn_VD_stWheel2BodyCoordinates.m](../../Functions/DEPRECATED/fcn_VD_stWheel2BodyCoordinates.m) | `fcn_VD_st5dofWheel2BodyCoordinates` |
| B.38 | [fcn_VD_stWheelSlip.m](../../Functions/DEPRECATED/fcn_VD_stWheelSlip.m) | `fcn_VD_st5dofWheelSlips` |
| B.39 | [fcn_VD_velocityController.m](../../Functions/DEPRECATED/fcn_VD_velocityController.m) | `fcn_VD_dt7dofVelocityController` |
| B.40 | [script_test_VD_deprecatedNames.m](../../Functions/DEPRECATED/script_test_VD_deprecatedNames.m) | the test of all of these |

## C. `ToAddFromOld/`: 124 files, staying
The older library as it was brought in. MATLAB does not see this folder.

| No. | File | Newer version in the library |
|---|---|---|
| C.1 | [README.md](../../ToAddFromOld/README.md) | `README` |
| C.2 | [script_compare_dt7dofModelWithFullControl_MATvsSIM.m](../../ToAddFromOld/script_compare_dt7dofModelWithFullControl_MATvsSIM.m) | none of that name |
| C.3 | [script_compare_dt7dofModelWithSteeringControl_MATvsSIM.m](../../ToAddFromOld/script_compare_dt7dofModelWithSteeringControl_MATvsSIM.m) | none of that name |
| C.4 | [script_compare_dt7dofModel_MATvsSIM.m](../../ToAddFromOld/script_compare_dt7dofModel_MATvsSIM.m) | none of that name |
| C.5 | [script_compare_dtAligningMomentBrush_MATvsSIM.m](../../ToAddFromOld/script_compare_dtAligningMomentBrush_MATvsSIM.m) | none of that name |
| C.6 | [script_compare_dtNormalForce_MATvsSIM.m](../../ToAddFromOld/script_compare_dtNormalForce_MATvsSIM.m) | none of that name |
| C.7 | [script_compare_dtSlipAngle_MATvsSIM.m](../../ToAddFromOld/script_compare_dtSlipAngle_MATvsSIM.m) | none of that name |
| C.8 | [script_compare_dtTireForceBrush_MATvsSIM.m](../../ToAddFromOld/script_compare_dtTireForceBrush_MATvsSIM.m) | none of that name |
| C.9 | [script_compare_dtWheelSlip_MATvsSIM.m](../../ToAddFromOld/script_compare_dtWheelSlip_MATvsSIM.m) | none of that name |
| C.10 | [script_compare_st5dofModelFriction_MATvsSIM.m](../../ToAddFromOld/script_compare_st5dofModelFriction_MATvsSIM.m) | none of that name |
| C.11 | [script_compare_st5dofModel_MATvsSIM.m](../../ToAddFromOld/script_compare_st5dofModel_MATvsSIM.m) | none of that name |
| C.12 | [script_demo_VD_OLD.m](../../ToAddFromOld/script_demo_VD_OLD.m) | `script_demo_VD` |
| C.13 | [script_test_fcn_VD_all_stdout.txt](../../ToAddFromOld/script_test_fcn_VD_all_stdout.txt) | none of that name |
| C.14 | [Documents/Vehicle_Dynamics_Library.pptx](../../ToAddFromOld/Documents/Vehicle_Dynamics_Library.pptx) | none of that name |
| C.15 | [DualTrack_MATLAB/fcn_VD_7dofStateEquation.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_7dofStateEquation.m) | none of that name |
| C.16 | [DualTrack_MATLAB/fcn_VD_dt7dofForceEquation.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dt7dofForceEquation.m) | `fcn_VD_dt7dofForceEquation` |
| C.17 | [DualTrack_MATLAB/fcn_VD_dt7dofModel.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dt7dofModel.m) | `fcn_VD_dt7dofModel` |
| C.18 | [DualTrack_MATLAB/fcn_VD_dt7dofModelForController.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dt7dofModelForController.m) | `fcn_VD_dt7dofModelForController` |
| C.19 | [DualTrack_MATLAB/fcn_VD_dtAligningMomentBrush.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtAligningMomentBrush.m) | none of that name |
| C.20 | [DualTrack_MATLAB/fcn_VD_dtCombinedSlip.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtCombinedSlip.m) | none of that name |
| C.21 | [DualTrack_MATLAB/fcn_VD_dtNormalForce.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtNormalForce.m) | none of that name |
| C.22 | [DualTrack_MATLAB/fcn_VD_dtSlipAngle.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtSlipAngle.m) | none of that name |
| C.23 | [DualTrack_MATLAB/fcn_VD_dtTireForceBrush.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtTireForceBrush.m) | none of that name |
| C.24 | [DualTrack_MATLAB/fcn_VD_dtWheel2BodyCoordinates.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtWheel2BodyCoordinates.m) | none of that name |
| C.25 | [DualTrack_MATLAB/fcn_VD_dtWheelSlip.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtWheelSlip.m) | none of that name |
| C.26 | [DualTrack_MATLAB/fcn_VD_dtWheelVelocity.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_dtWheelVelocity.m) | none of that name |
| C.27 | [DualTrack_MATLAB/fcn_VD_estimateFrictionCoefficient.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_estimateFrictionCoefficient.m) | none of that name |
| C.28 | [DualTrack_MATLAB/fcn_VD_lookAheadLatController.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_lookAheadLatController.m) | none of that name |
| C.29 | [DualTrack_MATLAB/fcn_VD_snapLookAheadPoseOnToTraversal.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_snapLookAheadPoseOnToTraversal.m) | none of that name |
| C.30 | [DualTrack_MATLAB/fcn_VD_velocityController.m](../../ToAddFromOld/DualTrack_MATLAB/fcn_VD_velocityController.m) | none of that name |
| C.31 | [DualTrack_MATLAB/script_test_dt7dofModelPathFollowing.m](../../ToAddFromOld/DualTrack_MATLAB/script_test_dt7dofModelPathFollowing.m) | `script_test_dt7dofModelPathFollowing` |
| C.32 | [DualTrack_MATLAB/script_test_dt7dofModelWithSteeringControl.m](../../ToAddFromOld/DualTrack_MATLAB/script_test_dt7dofModelWithSteeringControl.m) | `script_test_dt7dofModelWithSteeringControl` |
| C.33 | [DualTrack_MATLAB/script_test_dt7dofModelWithVelocityControl.m](../../ToAddFromOld/DualTrack_MATLAB/script_test_dt7dofModelWithVelocityControl.m) | `script_test_dt7dofModelWithVelocityControl` |
| C.34 | [DualTrack_Simulink/aligning_moment.png](../../ToAddFromOld/DualTrack_Simulink/aligning_moment.png) | none of that name |
| C.35 | [DualTrack_Simulink/body2world.png](../../ToAddFromOld/DualTrack_Simulink/body2world.png) | none of that name |
| C.36 | [DualTrack_Simulink/brush_model.jpg](../../ToAddFromOld/DualTrack_Simulink/brush_model.jpg) | none of that name |
| C.37 | [DualTrack_Simulink/fcn_udpDB2V_receiveFriction.m](../../ToAddFromOld/DualTrack_Simulink/fcn_udpDB2V_receiveFriction.m) | `fcn_udpDB2V_receiveFriction` |
| C.38 | [DualTrack_Simulink/lat_transfer.jpg](../../ToAddFromOld/DualTrack_Simulink/lat_transfer.jpg) | none of that name |
| C.39 | [DualTrack_Simulink/long_transfer.jpg](../../ToAddFromOld/DualTrack_Simulink/long_transfer.jpg) | none of that name |
| C.40 | [DualTrack_Simulink/look_ahead_controller.png](../../ToAddFromOld/DualTrack_Simulink/look_ahead_controller.png) | none of that name |
| C.41 | [DualTrack_Simulink/mdl_VD_dt7dofModel.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModel.slx) | `mdl_VD_dt7dofModel` |
| C.42 | [DualTrack_Simulink/mdl_VD_dt7dofModelFriction.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModelFriction.slx) | `mdl_VD_dt7dofModelFriction` |
| C.43 | [DualTrack_Simulink/mdl_VD_dt7dofModelFriction.slx.r2020b](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModelFriction.slx.r2020b) | none of that name |
| C.44 | [DualTrack_Simulink/mdl_VD_dt7dofModelPathFollowing.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModelPathFollowing.slx) | `mdl_VD_dt7dofModelPathFollowing` |
| C.45 | [DualTrack_Simulink/mdl_VD_dt7dofModelWithFullControl.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModelWithFullControl.slx) | `mdl_VD_dt7dofModelWithFullControl` |
| C.46 | [DualTrack_Simulink/mdl_VD_dt7dofModelWithSteeringControl.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dt7dofModelWithSteeringControl.slx) | `mdl_VD_dt7dofModelWithSteeringControl` |
| C.47 | [DualTrack_Simulink/mdl_VD_dtAligningMomentBrush.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dtAligningMomentBrush.slx) | none of that name |
| C.48 | [DualTrack_Simulink/mdl_VD_dtNormalForce.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dtNormalForce.slx) | none of that name |
| C.49 | [DualTrack_Simulink/mdl_VD_dtSlipAngle.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dtSlipAngle.slx) | none of that name |
| C.50 | [DualTrack_Simulink/mdl_VD_dtTireForceBrush.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dtTireForceBrush.slx) | none of that name |
| C.51 | [DualTrack_Simulink/mdl_VD_dtWheelSlip.slx](../../ToAddFromOld/DualTrack_Simulink/mdl_VD_dtWheelSlip.slx) | none of that name |
| C.52 | [DualTrack_Simulink/script_simulateFrictionUtilization.m](../../ToAddFromOld/DualTrack_Simulink/script_simulateFrictionUtilization.m) | none of that name |
| C.53 | [DualTrack_Simulink/script_test_mdl_VD_dt7dofModel.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dt7dofModel.m) | `script_test_mdl_VD_dt7dofModel` |
| C.54 | [DualTrack_Simulink/script_test_mdl_VD_dt7dofModelFriction.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dt7dofModelFriction.m) | `script_test_mdl_VD_dt7dofModelFriction` |
| C.55 | [DualTrack_Simulink/script_test_mdl_VD_dtAligningMomentBrush.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dtAligningMomentBrush.m) | none of that name |
| C.56 | [DualTrack_Simulink/script_test_mdl_VD_dtNormalForce.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dtNormalForce.m) | none of that name |
| C.57 | [DualTrack_Simulink/script_test_mdl_VD_dtSlipAngle.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dtSlipAngle.m) | none of that name |
| C.58 | [DualTrack_Simulink/script_test_mdl_VD_dtTireForceBrush.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dtTireForceBrush.m) | none of that name |
| C.59 | [DualTrack_Simulink/script_test_mdl_VD_dtWheelSlip.m](../../ToAddFromOld/DualTrack_Simulink/script_test_mdl_VD_dtWheelSlip.m) | none of that name |
| C.60 | [DualTrack_Simulink/sfcn_VD_snapPointOntoNearestTrajectory.m](../../ToAddFromOld/DualTrack_Simulink/sfcn_VD_snapPointOntoNearestTrajectory.m) | `sfcn_VD_snapPointOntoNearestTrajectory` |
| C.61 | [DualTrack_Simulink/sfcn_udpDB2V_receiveWrapper.m](../../ToAddFromOld/DualTrack_Simulink/sfcn_udpDB2V_receiveWrapper.m) | `sfcn_udpDB2V_receiveWrapper` |
| C.62 | [DualTrack_Simulink/sfcn_udpV2DB_queryFriction.m](../../ToAddFromOld/DualTrack_Simulink/sfcn_udpV2DB_queryFriction.m) | `sfcn_udpV2DB_queryFriction` |
| C.63 | [DualTrack_Simulink/slip_angle.png](../../ToAddFromOld/DualTrack_Simulink/slip_angle.png) | none of that name |
| C.64 | [DualTrack_Simulink/vehicle_model.png](../../ToAddFromOld/DualTrack_Simulink/vehicle_model.png) | none of that name |
| C.65 | [DualTrack_Simulink/vehicle_slips.jpg](../../ToAddFromOld/DualTrack_Simulink/vehicle_slips.jpg) | none of that name |
| C.66 | [DualTrack_Simulink/vehicle_tire.png](../../ToAddFromOld/DualTrack_Simulink/vehicle_tire.png) | none of that name |
| C.67 | [DualTrack_Simulink/weight_transfer.jpg](../../ToAddFromOld/DualTrack_Simulink/weight_transfer.jpg) | none of that name |
| C.68 | [DualTrack_Simulink/wheel_slip.gif](../../ToAddFromOld/DualTrack_Simulink/wheel_slip.gif) | none of that name |
| C.69 | [VD_Utilities/fcn_VD_Body2GlobalCoordinates.m](../../ToAddFromOld/VD_Utilities/fcn_VD_Body2GlobalCoordinates.m) | none of that name |
| C.70 | [VD_Utilities/fcn_VD_RungeKutta.m](../../ToAddFromOld/VD_Utilities/fcn_VD_RungeKutta.m) | `fcn_VD_RungeKutta` |
| C.71 | [VD_Utilities/fcn_VD_plotCompareLateralAcceleration.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareLateralAcceleration.m) | none of that name |
| C.72 | [VD_Utilities/fcn_VD_plotCompareLateralVelocity.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareLateralVelocity.m) | none of that name |
| C.73 | [VD_Utilities/fcn_VD_plotCompareLongitudinalAcceleration.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareLongitudinalAcceleration.m) | none of that name |
| C.74 | [VD_Utilities/fcn_VD_plotCompareLongitudinalVelocity.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareLongitudinalVelocity.m) | none of that name |
| C.75 | [VD_Utilities/fcn_VD_plotCompareTrajectory.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareTrajectory.m) | none of that name |
| C.76 | [VD_Utilities/fcn_VD_plotCompareYaw.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareYaw.m) | none of that name |
| C.77 | [VD_Utilities/fcn_VD_plotCompareYawRate.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotCompareYawRate.m) | none of that name |
| C.78 | [VD_Utilities/fcn_VD_plotTimeLateralAcceleration.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeLateralAcceleration.m) | `fcn_VD_plotTimeLateralAcceleration` |
| C.79 | [VD_Utilities/fcn_VD_plotTimeLateralVelocity.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeLateralVelocity.m) | `fcn_VD_plotTimeLateralVelocity` |
| C.80 | [VD_Utilities/fcn_VD_plotTimeLongitudinalAcceleration.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeLongitudinalAcceleration.m) | `fcn_VD_plotTimeLongitudinalAcceleration` |
| C.81 | [VD_Utilities/fcn_VD_plotTimeLongitudinalVelocity.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeLongitudinalVelocity.m) | `fcn_VD_plotTimeLongitudinalVelocity` |
| C.82 | [VD_Utilities/fcn_VD_plotTimeYaw.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeYaw.m) | `fcn_VD_plotTimeYaw` |
| C.83 | [VD_Utilities/fcn_VD_plotTimeYawRate.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTimeYawRate.m) | `fcn_VD_plotTimeYawRate` |
| C.84 | [VD_Utilities/fcn_VD_plotTrajectory.m](../../ToAddFromOld/VD_Utilities/fcn_VD_plotTrajectory.m) | `fcn_VD_plotTrajectory` |
| C.85 | [VD_Utilities_Bicycle/fcn_VD_plotCompareAligningMoment.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareAligningMoment.m) | none of that name |
| C.86 | [VD_Utilities_Bicycle/fcn_VD_plotCompareLateralTireForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareLateralTireForce.m) | none of that name |
| C.87 | [VD_Utilities_Bicycle/fcn_VD_plotCompareLongitudinalTireForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareLongitudinalTireForce.m) | none of that name |
| C.88 | [VD_Utilities_Bicycle/fcn_VD_plotCompareNormalForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareNormalForce.m) | none of that name |
| C.89 | [VD_Utilities_Bicycle/fcn_VD_plotCompareSlipAngle.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareSlipAngle.m) | none of that name |
| C.90 | [VD_Utilities_Bicycle/fcn_VD_plotCompareSteeringAngle.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareSteeringAngle.m) | none of that name |
| C.91 | [VD_Utilities_Bicycle/fcn_VD_plotCompareWheelSlip.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareWheelSlip.m) | none of that name |
| C.92 | [VD_Utilities_Bicycle/fcn_VD_plotCompareWheelSpeed.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareWheelSpeed.m) | none of that name |
| C.93 | [VD_Utilities_Bicycle/fcn_VD_plotCompareWheelTorque.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotCompareWheelTorque.m) | none of that name |
| C.94 | [VD_Utilities_Bicycle/fcn_VD_plotTimeAligningMoment.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeAligningMoment.m) | `fcn_VD_plotTimeAligningMoment` |
| C.95 | [VD_Utilities_Bicycle/fcn_VD_plotTimeFriction.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeFriction.m) | `fcn_VD_plotTimeFriction` |
| C.96 | [VD_Utilities_Bicycle/fcn_VD_plotTimeLateralTireForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeLateralTireForce.m) | `fcn_VD_plotTimeLateralTireForce` |
| C.97 | [VD_Utilities_Bicycle/fcn_VD_plotTimeLongitudinalTireForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeLongitudinalTireForce.m) | `fcn_VD_plotTimeLongitudinalTireForce` |
| C.98 | [VD_Utilities_Bicycle/fcn_VD_plotTimeNormalForce.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeNormalForce.m) | `fcn_VD_plotTimeNormalForce` |
| C.99 | [VD_Utilities_Bicycle/fcn_VD_plotTimeSlipAngle.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeSlipAngle.m) | `fcn_VD_plotTimeSlipAngle` |
| C.100 | [VD_Utilities_Bicycle/fcn_VD_plotTimeSteeringAngle.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeSteeringAngle.m) | `fcn_VD_plotTimeSteeringInputs` |
| C.101 | [VD_Utilities_Bicycle/fcn_VD_plotTimeWheelSlip.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeWheelSlip.m) | `fcn_VD_plotTimeWheelSlip` |
| C.102 | [VD_Utilities_Bicycle/fcn_VD_plotTimeWheelSpeed.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeWheelSpeed.m) | `fcn_VD_plotTimeWheelSpeed` |
| C.103 | [VD_Utilities_Bicycle/fcn_VD_plotTimeWheelTorque.m](../../ToAddFromOld/VD_Utilities_Bicycle/fcn_VD_plotTimeWheelTorque.m) | `fcn_VD_plotTimeWheelTorque` |
| C.104 | [VD_Utilities_DualTrack/fcn_VD_plotCompareAligningMoment.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareAligningMoment.m) | none of that name |
| C.105 | [VD_Utilities_DualTrack/fcn_VD_plotCompareLateralTireForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareLateralTireForce.m) | none of that name |
| C.106 | [VD_Utilities_DualTrack/fcn_VD_plotCompareLongitudinalTireForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareLongitudinalTireForce.m) | none of that name |
| C.107 | [VD_Utilities_DualTrack/fcn_VD_plotCompareNormalForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareNormalForce.m) | none of that name |
| C.108 | [VD_Utilities_DualTrack/fcn_VD_plotCompareSlipAngle.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareSlipAngle.m) | none of that name |
| C.109 | [VD_Utilities_DualTrack/fcn_VD_plotCompareSteeringAngle.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareSteeringAngle.m) | none of that name |
| C.110 | [VD_Utilities_DualTrack/fcn_VD_plotCompareWheelSlip.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareWheelSlip.m) | none of that name |
| C.111 | [VD_Utilities_DualTrack/fcn_VD_plotCompareWheelSpeed.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareWheelSpeed.m) | none of that name |
| C.112 | [VD_Utilities_DualTrack/fcn_VD_plotCompareWheelTorque.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotCompareWheelTorque.m) | none of that name |
| C.113 | [VD_Utilities_DualTrack/fcn_VD_plotStationFrictionUtilization.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotStationFrictionUtilization.m) | none of that name |
| C.114 | [VD_Utilities_DualTrack/fcn_VD_plotTimeAligningMoment.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeAligningMoment.m) | `fcn_VD_plotTimeAligningMoment` |
| C.115 | [VD_Utilities_DualTrack/fcn_VD_plotTimeFriction.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeFriction.m) | `fcn_VD_plotTimeFriction` |
| C.116 | [VD_Utilities_DualTrack/fcn_VD_plotTimeLateralOffsetError.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeLateralOffsetError.m) | none of that name |
| C.117 | [VD_Utilities_DualTrack/fcn_VD_plotTimeLateralTireForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeLateralTireForce.m) | `fcn_VD_plotTimeLateralTireForce` |
| C.118 | [VD_Utilities_DualTrack/fcn_VD_plotTimeLongitudinalTireForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeLongitudinalTireForce.m) | `fcn_VD_plotTimeLongitudinalTireForce` |
| C.119 | [VD_Utilities_DualTrack/fcn_VD_plotTimeNormalForce.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeNormalForce.m) | `fcn_VD_plotTimeNormalForce` |
| C.120 | [VD_Utilities_DualTrack/fcn_VD_plotTimeSlipAngle.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeSlipAngle.m) | `fcn_VD_plotTimeSlipAngle` |
| C.121 | [VD_Utilities_DualTrack/fcn_VD_plotTimeSteeringAngle.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeSteeringAngle.m) | `fcn_VD_plotTimeSteeringInputs` |
| C.122 | [VD_Utilities_DualTrack/fcn_VD_plotTimeWheelSlip.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeWheelSlip.m) | `fcn_VD_plotTimeWheelSlip` |
| C.123 | [VD_Utilities_DualTrack/fcn_VD_plotTimeWheelSpeed.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeWheelSpeed.m) | `fcn_VD_plotTimeWheelSpeed` |
| C.124 | [VD_Utilities_DualTrack/fcn_VD_plotTimeWheelTorque.m](../../ToAddFromOld/VD_Utilities_DualTrack/fcn_VD_plotTimeWheelTorque.m) | `fcn_VD_plotTimeWheelTorque` |
