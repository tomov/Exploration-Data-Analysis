function [X, info] = uep_make_datacsv(outfile, source)
% UEP_MAKE_DATACSV  Build the original trial table data.csv from BIDS events.tsv files.
%
%   uep_make_datacsv(outfile)            % source from $UEP_BEHAV_SOURCE (default 'auto')
%   uep_make_datacsv(outfile, 'bids')    % all 31 subjects must have BIDS events
%   uep_make_datacsv(outfile, 'repo')    % copy the authors' code/data.csv
%   X = uep_make_datacsv([], 'bids')     % just return the matrix
%
% data.csv columns (as written by the authors' processing.py and read by load_data.m):
%   subject, run, block, trial, mu1, mu2, r1, r2, choice(1/2/NaN), reward, RT(ms),
%   cond(1=RS,2=SR,3=RR,4=SS), trial_onset, choice_onset, feedback_onset   (s from run start)
%
% BIDS mapping: trial_onset = onset of trial_type 'choice'; choice_onset = onset of
% 'response' (absent -> NaN on timeouts); feedback_onset = onset of 'feedback';
% RT = 1000*response_time; block = (run-1)*4 + BIDS block (as in processing.py). BIDS onsets are rounded to 0.1 ms, so onsets/RTs differ
% from the authors' data.csv by < 5e-5 s; all discrete columns are identical
% (verified by uep_verify_behavior).
%
% 'auto': BIDS for every subject whose events exist; subjects not (yet) in BIDS
% fall back to code/data.csv rows, with a warning, so that subject indexing in the
% original code (data(s) == subject s) stays valid.

cfg = repro_config();
if nargin < 2 || isempty(source); source = cfg.behav_source; end
header = 'subject, run, block, trial, mu1, mu2, r1, r2, choice, reward, RT, cond, trial_onset, choice_onset, feedback_onset ';
repo = csvread(fullfile(cfg.code_dir, 'data.csv'), 1);

info.source = source; info.bids_subjects = []; info.repo_subjects = [];
X = [];
for s = 1:cfg.nsubjects
    Xs = [];
    if ~strcmp(source, 'repo') && ~isempty(cfg.bids_dir)
        Xs = subject_from_bids(cfg.bids_dir, s);
    end
    if isempty(Xs)
        if strcmp(source, 'bids')
            error('repro:bids', 'No BIDS events for sub-%02d (UEP_BEHAV_SOURCE=bids)', s);
        end
        Xs = repo(repo(:,1) == s, :);
        info.repo_subjects(end+1) = s;
    else
        info.bids_subjects(end+1) = s;
    end
    X = [X; Xs]; %#ok<AGROW>
end
if strcmp(source, 'auto') && ~isempty(info.repo_subjects) && ~isempty(info.bids_subjects)
    warning('repro:behav', 'data.csv: subjects %s not found in BIDS_DIR; using code/data.csv for them.', mat2str(info.repo_subjects));
end

if nargin >= 1 && ~isempty(outfile)
    fid = fopen(outfile, 'w');
    fprintf(fid, '%s\n', header);
    fmt = [repmat('%.12g,', 1, 14), '%.12g\n'];
    fprintf(fid, fmt, X');
    fclose(fid);
    fid = fopen([outfile, '.provenance.txt'], 'w');
    fprintf(fid, 'source=%s\nbids_subjects=%s\nrepo_subjects=%s\ncreated=%s\n', source, ...
        mat2str(info.bids_subjects), mat2str(info.repo_subjects), datestr(now));
    fclose(fid);
    fprintf('Wrote %s (%d rows; BIDS subjects %d, repo-fallback subjects %d)\n', outfile, size(X,1), ...
        numel(info.bids_subjects), numel(info.repo_subjects));
end
end

function X = subject_from_bids(bids, s)
X = [];
sub = sprintf('sub-%02d', s);
ev = dir(fullfile(bids, sub, 'func', sprintf('%s_task-exploration_run-*_events.tsv', sub)));
if isempty(ev); return; end
condmap = containers.Map({'RS','SR','RR','SS'}, {1,2,3,4});
for i = 1:numel(ev)
    run = sscanf(regexp(ev(i).name, 'run-\d+', 'match', 'once'), 'run-%d');
    T = readtable(fullfile(ev(i).folder, ev(i).name), 'FileType', 'text', 'Delimiter', '\t', ...
        'TreatAsMissing', 'n/a', 'TextType', 'char');
    tt = T.trial_type; if ~iscell(tt); tt = cellstr(tt); end
    cond = T.condition; if ~iscell(cond); cond = cellstr(cond); end
    ch = find(strcmp(tt, 'choice'));
    for j = ch'
        b = T.block(j); t = T.trial(j);
        same = T.block == b & T.trial == t;
        resp = find(same & strcmp(tt, 'response'));
        fb = find(same & strcmp(tt, 'feedback'));
        assert(numel(fb) == 1 && numel(resp) <= 1, 'bad events for %s run %d block %d trial %d', sub, run, b, t);
        if isempty(resp); co = NaN; else; co = T.onset(resp); end
        rt = T.response_time(j) * 1000;
        if T.timeout(j) == 1; rt = NaN; end
        % BIDS 'block' is numbered within run (1-4); data.csv numbers blocks across the session
        % exactly as processing.py did: block = (runId - 1) * 4 + blockId
        X(end+1, :) = [s, run, (run - 1) * 4 + b, t, T.mu1(j), T.mu2(j), T.r1(j), T.r2(j), T.choice(j), T.reward(j), rt, ...
            condmap(cond{j}), T.onset(j), co, T.onset(fb)]; %#ok<AGROW>
    end
end
X = sortrows(X, [2 3 4]);
end
