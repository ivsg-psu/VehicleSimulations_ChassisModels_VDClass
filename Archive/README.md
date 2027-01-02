# Archive

Code and data kept for reference that no current demo, function or test uses. This folder is **not on the MATLAB path** (`script_demo_VD.m` adds only the folders in `ProjectFolders`), so nothing here runs by accident. Files arrived here by `git mv`, so their history is kept.

| File | Was | Why archived |
|---|---|---|
| `script_demo_VD_steeringControllers.m` | `DemoScripts/` | The old steering-controllers demo, replaced on the menu by "Steering controller example 1" to "4" (D177, Q089 A) |
| `steeringControllerTuning_st2dof.mat` | `Data/` | Its stored tuning data (D177, Q089 A) |
| `fcn_VD_demoFigure.m` | `Functions/Demos/` | The demo window maker; the panel navigator owns each demo's figure since 2026-12-17 (D177, Q202 A) |
| `script_test_fcn_VD_demoFigure.m` | `Functions/Demos/` | Its test (D177, Q202 A) |
| `script_simulateFrictionUtilization.m` | `Functions/dt7dof_Simulink/` | Ran a model and data not in the repo, queried a road database and added another person's folders to the path (D189, Q224 A) |
| 11 files of the old bicycle model: `fcn_VD_2DOFBicycleModelRK4`, `fcn_VD_bicycle2dofModel`, `fcn_VD_derivatives2DOFBicycleModelStateSpace`, `fcn_VD_Body2GlobalCoordinates`, `fcn_VD_checkInputsToFunctions`, `mdl_VD_BicycleModel.slx`, and five test scripts | `Functions/DEPRECATED/` | Nothing calls them; four of the tests failed in every run. What replaced each: `Documents/Claude/retired_files_list.md`, A1 (D280) |
| 52 old plotting functions: `DEPRECATED_fcn_VD_plot...` and `fcn_VD_plot..._OLD` | `Functions/VD_Utilities_Bicycle/`, `Functions/VD_plot/` | Newer versions in `Functions/VD_plot/`; the 16 `plotCompare` functions have none and are called by nothing (Q362 A) |
| `ComparisonScripts/` (9 scripts) and `OLD_script_compare_dt2dofSlipAngle_MATvsSIM.m` | `Functions/ComparisonScripts/` | Old MATLAB vs Simulink comparisons, plots only; today's are in `Functions/ComparisonScripts/` |
| `fcn_VD_rotateReachabilityTree.m` and `script_test_fcn_VD_rotateReachabilityTree.m` | `Functions/DEPRECATED/` | An unfinished copy of `fcn_VD_convertTrajectoryToRelativeTransform`, still with bug B017; its test was the last one failing in the suite (Q379 A) |
| `fcn_VD_tireMagicFormulaCoefficients1989.m`, `fcn_VD_tireMagicFormulaCoefficientsMF52.m`, their two tests, and `TireCurves_magicFormulaLoad1989.png`, `TireCurves_magicFormulaLoadMF52.png` | `Functions/TireModels/`, `Images/` | Magic Formula coefficients from the wheel load. Each figure mixed two different tires (B010, B011), and nothing else used the functions. Today: `fcn_VD_tireModel("magicFormula", ...)`. If a full published set is found, start from these (W086, Q390 A) |
| 11 tests of merged twins: ten `script_test_fcn_VD_st5dof...` and `script_test_fcn_VD_dt7dofEstimateFrictionCoefficient` | `Functions/st5dof_MATLAB/`, `Functions/dt7dof_MATLAB/` | Their cases are now in the tests of the shared functions, `script_test_fcn_VD_wheels...` and `script_test_fcn_VD_tireBrush...` (W017, Q391 B). The functions' old names still work: `Functions/DEPRECATED/` |
| `script_VD_reproduceGaoChapter5Figs.m` | `Functions/` | Figures 5-4 to 5-6 of Gao's dissertation (B022, Q392 A). Today they are TEST case 20004 of `script_test_fcn_VD_computeSpeedProfile` (W204) |
| `fcn_VD_udpReceiveFriction.m`, its stand-in test, `sfcn_udpDB2V_receiveWrapper.m`, `sfcn_udpV2DB_queryFriction.m`, and `fcn_udpDB2V_receiveFriction.m`, the wrapper for its old name | `Functions/dt7dof_Simulink/`, `Functions/DEPRECATED/` | Asked a road database for friction over the network, at one fixed address of an older project. No model used them, and they had no real test (Q482, D398) |
| `script_test_rotations.m` | `Functions/` | A sketch behind `fcn_VD_createTransformMatrix`, without checks (Q392 A) |
| `sfcn_estimateFrictionForce.m`, `sfcn_estimateFrictionForce_Bicycle.m` | `Functions/dt7dof_Simulink/`, `Functions/st5dof_Simulink/` | No Simulink model uses them since W142; today `sfcn_VD_frictionFromMoment` (Q392 A) |
| `script_test_fcn_VD_plotLateralTireForce.m`, `script_test_fcn_VD_plotLongitudinalTireForce.m` | `Functions/VD_plot/` | Tested `fcn_VD_plotTimeLateralTireForce` and `fcn_VD_plotTimeLongitudinalTireForce`, which have their own, fuller tests (Q392 A) |
