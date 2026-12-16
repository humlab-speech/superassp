function r = randn(varargin)
% See rand.m; logs to CVP_LOG_N.
global CVP_LOG_N
r = builtin('randn', varargin{:});
if isnumeric(r), CVP_LOG_N = [CVP_LOG_N; double(r(:))]; end
end
