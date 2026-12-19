% script_demo_VD_vehicleParameters.m
% View and edit a vehicle's parameters in a stepped window
% (fcn_VD_vehicleParameterWindow, W127): one group of fields per step, a
% drawing per step, and a check-and-save step at the end.
% This demo opens the window on a temporary COPY of the Prius file, in the
% computer's temporary folder, so the file in Data is never changed. To
% edit your own vehicle, give fcn_VD_vehicleParameterWindow your own file
% instead of the copy.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * First write: moved out of the demo list in fcn_VD_demoRunExample,
%   %   so every menu option calls a script (Sean, 2026-12-05 23:45)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * Opens the stepped window, fcn_VD_vehicleParameterWindow (W127,
%   %   D185), instead of the command-window menu

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% A temporary copy: changes saved in the window go to the copy only
demoVehicleFile = fullfile(tempdir, 'vehicleParameters_VDClassDemoCopy.mat');
copyfile(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), demoVehicleFile, 'f');

%% The window: the copy, opened on step 1; Save writes back to the copy.
% (The older command-window menu does the same job:
%  vehicleParameters = fcn_VD_getStudentVehicle(demoVehicleFile, 1);)
vehicleParameters = fcn_VD_vehicleParameterWindow(demoVehicleFile);
disp(vehicleParameters);
fprintf(1, 'The edited copy is in %s\n', demoVehicleFile);
