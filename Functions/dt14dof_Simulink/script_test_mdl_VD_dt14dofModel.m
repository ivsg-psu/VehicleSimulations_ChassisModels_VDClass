%% script_test_mdl_VD_dt14dofModel
% Tests how the Simulink model mdl_VD_dt14dofModel is put together: its solver,
% its shared parts, and that it holds no car of its own. What it calculates is
% tested through fcn_VD_dt14dofSimulink, by script_test_fcn_VD_dt14dofSimulink and
% script_compare_dt14dof_MATvsSIM.

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt14dofModel
%   % * First write (W156)

% TO-DO:
%
% (none)

%% Set up the workspace
close all

%% TEST case: solver, shared parts, and no values of its own
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: solver, shared parts, and no values of its own\n', figNum);

modelName = 'mdl_VD_dt14dofModel';
fcn_VD_reloadIfStale(modelName);
load_system(modelName);

% The solver of the comparisons, at a step the caller sets
assert(strcmp(get_param(modelName, 'Solver'), fcn_VD_getTestTolerances('SimulinkSolver')));
assert(strcmp(get_param(modelName, 'FixedStep'), 'innerStep'));

% Slips and tire forces are dt7dof's shared files, not copies (D231)
sharedParts = find_system(modelName, 'LookUnderMasks', 'all', 'RegExp', 'on', 'ReferencedSubsystem', '.');
sharedNames = sort(get_param(sharedParts, 'ReferencedSubsystem'));
assert(isequal(sharedNames(:), {'sub_VD_dt7dofSlipAngles'; 'sub_VD_dt7dofTireForcesBrush'; 'sub_VD_dt7dofWheelSlips'}));

% 14 degrees of freedom: 24 states in 11 integrators
integrators = find_system(modelName, 'LookUnderMasks', 'all', 'BlockType', 'Integrator');
assert(numel(integrators) == 11 && all(startsWith(get_param(integrators, 'InitialCondition'), 'initialStates(')));

% Its own workspace holds only the level road its road block needs (README B4)
ownVariables = whos(get_param(modelName, 'ModelWorkspace'));
assert(isequal({ownVariables.name}, {'roadForSimulink'}));

close_system(modelName, 0);
