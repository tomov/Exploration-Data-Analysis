function report = uep_verify_bids(subjects, glms)
% UEP_VERIFY_BIDS  Check that the BIDS route reproduces the authors' behavioral inputs.
%
%  (1) data.csv rows rebuilt from BIDS events.tsv vs the authors' code/data.csv (all BIDS subjects):
%      discrete columns must match exactly, onsets/RT within 1e-4 s (BIDS rounds to 0.1 ms).
%  (2) For each subject in `subjects` (default 1) and each GLM in `glms`, the SPM `multi`
%      structures made by the ORIGINAL exploration_create_multi from (a) the authors' data.csv and
%      (b) the BIDS-derived data.csv, for every analysed run, are compared field by field.
% Writes <DERIV_DIR>/verify/verify_bids_report.txt and returns a struct.

if nargin < 1 || isempty(subjects); subjects = 1; end
if nargin < 2 || isempty(glms); glms = [29 36 45 67 68 69 70 71 72]; end
cfg = repro_config();
outdir = fullfile(cfg.deriv_dir, 'verify'); if ~exist(outdir, 'dir'); mkdir(outdir); end
logf = fullfile(outdir, 'verify_bids_report.txt');
fid = fopen(logf, 'w'); c = onCleanup(@() fclose(fid));
say = @(varargin) say2(fid, varargin{:});

repo = csvread(fullfile(cfg.code_dir, 'data.csv'), 1);
[Xb, info] = uep_make_datacsv([], 'auto');
say('BIDS subjects found: %s\n', mat2str(info.bids_subjects));
disc = [1:10 12];  cont = [11 13 14 15];
report.rows_ok = true;
for s = info.bids_subjects
    A = repo(repo(:,1) == s, :); B = Xb(Xb(:,1) == s, :);
    ok = isequal(size(A), size(B));
    if ok
        ok = isequaln(A(:, disc), B(:, disc));
        d = abs(A(:, cont) - B(:, cont)); d(isnan(A(:, cont)) & isnan(B(:, cont))) = 0;
        maxd = max(d(:));
        dd = d; dd(:, 1) = dd(:, 1) / 1000;   % RT is in ms
        ok = ok && max(dd(:)) < 1e-4 && isequal(isnan(A(:, cont)), isnan(B(:, cont)));
        say('sub-%02d: %d trials, discrete cols identical=%d, max |diff| onsets/RT(ms) = %.3g -> %s\n', ...
            s, size(A,1), isequaln(A(:, disc), B(:, disc)), maxd, okstr(ok));
    else
        say('sub-%02d: SIZE MISMATCH repo %s vs BIDS %s -> FAIL\n', s, mat2str(size(A)), mat2str(size(B)));
    end
    report.rows_ok = report.rows_ok && ok;
end

% (2) multi structs
dA = fullfile(outdir, 'route_repo'); dB = fullfile(outdir, 'route_bids');
for d = {dA, dB}; if ~exist(d{1}, 'dir'); mkdir(d{1}); end; end
copyfile(fullfile(cfg.code_dir, 'data.csv'), fullfile(dA, 'data.csv'));
uep_make_datacsv(fullfile(dB, 'data.csv'), 'auto');
for d = {dA, dB}
    copyfile(fullfile(cfg.artifact_dir, 'behavior', 'results_glme_fig3_nozscore.mat'), d{1});
end
[~, ~, goodRuns] = exploration_getSubjectsDirsAndRuns();
cdir = pwd; c2 = onCleanup(@() cd(cdir));
report.multi_ok = true;
for s = subjects
    for g = glms
        for r = 1:sum(goodRuns{s})
            cd(dA); mA = exploration_create_multi(g, s, r);
            cd(dB); mB = exploration_create_multi(g, s, r);
            [ok, msg] = compare_multi(mA, mB);
            say('sub-%02d GLM %d SPM-run %d: %s %s\n', s, g, r, okstr(ok), msg);
            report.multi_ok = report.multi_ok && ok;
        end
    end
end
say('\nOVERALL: rows %s, multi %s\n', okstr(report.rows_ok), okstr(report.multi_ok));
report.logfile = logf;
end

function [ok, msg] = compare_multi(a, b)
ok = isequal(a.names, b.names); msg = '';
if ~ok; msg = 'names differ'; return; end
mo = 0;
for i = 1:numel(a.onsets)
    if ~isequal(size(a.onsets{i}), size(b.onsets{i})); ok = false; msg = sprintf('onset count differs (%s)', a.names{i}); return; end
    mo = max([mo; abs(a.onsets{i}(:) - b.onsets{i}(:))]);
    ok = ok && isequal(a.durations{i}, b.durations{i});
end
mp = 0; mrt = 0;
if isfield(a, 'pmod')
    for i = 1:numel(a.pmod)
        if isempty(a.pmod(i).name); continue; end
        ok = ok && isequal(a.pmod(i).name, b.pmod(i).name) && isequal(a.pmod(i).poly, b.pmod(i).poly);
        for j = 1:numel(a.pmod(i).param)
            d = max(abs(a.pmod(i).param{j}(:) - b.pmod(i).param{j}(:)));
            if strcmp(a.pmod(i).name{j}, 'RT'); mrt = max(mrt, d); else; mp = max(mp, d); end
        end
    end
end
ok = ok && mo < 1e-4 && mp < 1e-12 && mrt < 0.1;   % RT pmod is in ms
msg = sprintf('max|d onset|=%.2g s, max|d pmod|=%.2g, max|d RT pmod|=%.2g ms', mo, mp, mrt);
end

function s = okstr(ok)
if ok; s = 'OK'; else; s = 'FAIL'; end
end

function say2(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
