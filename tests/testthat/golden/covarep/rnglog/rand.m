function r = rand(varargin)
% Shadows rand to log every draw (column-major) in global CVP_LOG_U. Put tools/matlab/rnglog on the path only
% around the call under test (toolbox functions that call rand are logged too); reset with cvp_log_reset.
global CVP_LOG_U
r = builtin('rand', varargin{:});
if isnumeric(r), CVP_LOG_U = [CVP_LOG_U; double(r(:))]; end
end
