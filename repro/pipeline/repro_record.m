function out = repro_record(key, value)
% REPRO_RECORD  Record a key number printed by the original analysis code so that
% figure wrappers can write it to figures/<fig>.json for repro('check').
%   repro_record('fig2.F_int_RS_vs_SR', F)   % store
%   S = repro_record()                         % get all (struct with fields = sanitized keys)
%   repro_record('__reset__')                  % clear
global UEP_REPRO_NUMBERS
if isempty(UEP_REPRO_NUMBERS) || (nargin == 1 && strcmp(key, '__reset__'))
    UEP_REPRO_NUMBERS = containers.Map('KeyType', 'char', 'ValueType', 'any');
    if nargin == 1; return; end
end
if nargin >= 2
    UEP_REPRO_NUMBERS(key) = double(value);
end
if nargout > 0
    out = UEP_REPRO_NUMBERS;
end
end
