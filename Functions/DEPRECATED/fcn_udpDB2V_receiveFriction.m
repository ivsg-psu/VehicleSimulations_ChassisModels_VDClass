function varargout = fcn_udpDB2V_receiveFriction(varargin)
% fcn_udpDB2V_receiveFriction: OLD NAME, kept so old code still runs.
% Renamed to fcn_VD_udpReceiveFriction on 2027-01-01 (W189, D374); see
% Documents/Documentation_VDClass_Renames.md. Change your code to the new
% name: this wrapper will be removed in a later release.
% To silence: warning('off', 'VDClass:deprecatedName')
persistent flagWarned
if isempty(flagWarned)
	warning('VDClass:deprecatedName', ...
		'fcn_udpDB2V_receiveFriction was renamed fcn_VD_udpReceiveFriction (Documents/Documentation_VDClass_Renames.md). Please change your code.');
	flagWarned = true;
end
[varargout{1:nargout}] = fcn_VD_udpReceiveFriction(varargin{:});
end
