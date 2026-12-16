function T = uep_check()
% UEP_CHECK  Compare the numbers written by the figure scripts (FIG_DIR/<fig>.json) with the
% paper's reported values (expected/expected.tsv). Writes FIG_DIR/check_report.tsv and prints a table.
%
% status per row:  PASS     |reproduced - expected| <= tol
%                  DIFF     outside tolerance
%                  KNOWN    outside tolerance, but a documented discrepancy (note starts with KNOWN)
%                  MISSING  figure not (yet) produced, or number not recorded
% Tolerances: behavioral numbers ~ the paper's rounding; neural numbers are wider because the
% fMRI data were re-preprocessed from BIDS (see README "Known discrepancies").

cfg = repro_config();
E = readtable(fullfile(cfg.expected_dir, 'expected.tsv'), 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'char', 'ReadVariableNames', true);
n = height(E);
got = nan(n, 1); status = repmat({'MISSING'}, n, 1);
cache = containers.Map();
for i = 1:n
    f = fullfile(cfg.fig_dir, [E.figure{i}, '.json']);
    if ~cache.isKey(f)
        if exist(f, 'file'); cache(f) = jsondecode(fileread(f)); else; cache(f) = []; end
    end
    J = cache(f);
    key = matlab.lang.makeValidName(E.key{i});
    if ~isempty(J) && isfield(J, 'numbers') && isfield(J.numbers, key)
        got(i) = J.numbers.(key);
        if abs(got(i) - E.expected(i)) <= E.tol(i) + 1e-12
            status{i} = 'PASS';
        elseif startsWith(E.note{i}, 'KNOWN')
            status{i} = 'KNOWN';   % documented discrepancy (README "Known discrepancies")
        else
            status{i} = 'DIFF';
        end
    end
end
T = table(E.figure, E.key, E.expected, got, E.tol, status, E.note, ...
    'VariableNames', {'figure', 'key', 'expected', 'reproduced', 'tol', 'status', 'note'});
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
writetable(T, fullfile(cfg.fig_dir, 'check_report.tsv'), 'FileType', 'text', 'Delimiter', '\t');
fprintf('\n%-6s %-22s %12s %12s %8s  %s\n', 'figure', 'key', 'expected', 'reproduced', 'tol', 'status');
for i = 1:n
    fprintf('%-6s %-22s %12.6g %12.6g %8.3g  %s\n', T.figure{i}, T.key{i}, T.expected(i), T.reproduced(i), T.tol(i), T.status{i});
end
figs = unique(T.figure, 'stable');
fprintf('\nPer figure:\n');
for i = 1:numel(figs)
    ix = strcmp(T.figure, figs{i});
    fprintf('  %-8s PASS %d / KNOWN %d / DIFF %d / MISSING %d\n', figs{i}, sum(strcmp(T.status(ix), 'PASS')), ...
        sum(strcmp(T.status(ix), 'KNOWN')), sum(strcmp(T.status(ix), 'DIFF')), sum(strcmp(T.status(ix), 'MISSING')));
end
fprintf('Report: %s\n', fullfile(cfg.fig_dir, 'check_report.tsv'));
end
