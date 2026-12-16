function status = uep_figure(name, varargin)
% UEP_FIGURE  Render one paper figure/table to FIG_DIR as PNG + PDF + JSON (key numbers) + LOG.
%
%   uep_figure('fig2')     uep_figure('all')     uep_figure('list')
%
% Behavioral/simulation panels run the ORIGINAL show_figure.m case (patched only to record the
% numbers it prints, see PATCHES.md). Neural panels use the scripted replacements in
% figures_code/ (the originals were bspmview screenshots).

FIGS = figure_table();
if nargin < 1 || strcmpi(name, 'list')
    for i = 1:size(FIGS, 1); fprintf('%-8s %-22s %s\n', FIGS{i, 1}, FIGS{i, 2}, FIGS{i, 3}); end
    return
end
if strcmpi(name, 'all')
    status = struct('name', {}, 'ok', {}, 'msg', {});
    for i = 1:size(FIGS, 1)
        try
            uep_figure(FIGS{i, 1});
            status(end+1) = struct('name', FIGS{i, 1}, 'ok', true, 'msg', ''); %#ok<AGROW>
        catch err
            fprintf(2, '[uep_figure] %s FAILED: %s\n', FIGS{i, 1}, err.message);
            status(end+1) = struct('name', FIGS{i, 1}, 'ok', false, 'msg', err.message); %#ok<AGROW>
        end
    end
    cfg = repro_config();
    fid = fopen(fullfile(cfg.fig_dir, 'all_figures_status.tsv'), 'w');
    fprintf(fid, 'figure\tok\tmessage\n');
    for i = 1:numel(status); fprintf(fid, '%s\t%d\t%s\n', status(i).name, status(i).ok, strrep(status(i).msg, sprintf('\n'), ' ')); end
    fclose(fid);
    return
end

row = find(strcmpi(FIGS(:, 1), name));
assert(~isempty(row), 'repro:figure', 'unknown figure "%s" (try uep_figure(''list''))', name);
cfg = repro_config();
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
cdir = pwd; c = onCleanup(@() cd(cdir));
uep_prepare_work();
repro_record('__reset__');
close all force;
set(0, 'DefaultFigureVisible', 'off');
base = fullfile(cfg.fig_dir, FIGS{row, 1});
logf = [base, '.log'];
if exist(logf, 'file'); delete(logf); end
diary(logf); dc = onCleanup(@() diary('off'));
fprintf('[uep_figure] %s (%s) started %s\n', FIGS{row, 1}, FIGS{row, 2}, datestr(now));
t0 = tic;
impl = FIGS{row, 2};
if startsWith(impl, 'fig:') || startsWith(impl, 'tab:')
    show_figure(impl);
else
    feval(impl, varargin{:});
end
figs = findobj(0, 'Type', 'figure');
if ~isempty(figs)
    f = gcf;
    set(f, 'PaperPositionMode', 'auto');
    print(f, [base, '.png'], '-dpng', '-r150');
    try
        print(f, [base, '.pdf'], '-dpdf', '-bestfit');
    catch
        print(f, [base, '.pdf'], '-dpdf');
    end
end
nums = repro_record();
out = struct('figure', FIGS{row, 1}, 'implementation', impl, 'description', FIGS{row, 3}, ...
    'created', datestr(now, 'yyyy-mm-ddTHH:MM:SS'), 'runtime_s', toc(t0), ...
    'data_csv_provenance', read_text(fullfile(cfg.work_dir, 'data.csv.provenance.txt')), 'numbers', struct());
k = keys(nums);
for i = 1:numel(k)
    out.numbers.(matlab.lang.makeValidName(k{i})) = nums(k{i});
end
fid = fopen([base, '.json'], 'w'); fprintf(fid, '%s', jsonencode(out, 'PrettyPrint', true)); fclose(fid);
fprintf('[uep_figure] %s done in %.1f s -> %s.{png,pdf,json,log}\n', FIGS{row, 1}, toc(t0), base);
close all force;
status = true;
end

function T = figure_table()
% name, implementation (show_figure case or function), description
T = {
    'fig1',  'fig:task',          'Fig 1: task schematic + predicted choice curves (analytic)'
    'fig2',  'fig:behav',         'Fig 2: probit intercepts/slopes per condition (+ F tests, w1-w3 in text)'
    'fig2text', 'fig2_text_stats', 'Fig 2 text F tests, from the authors'' 2018 z-scored fit (see README)'
    'fig3',  'fig_neural_RU',     'Fig 3: GLM 1 |RU| map + RLPFC ROI betas'
    'fig4',  'fig_neural_TU',     'Fig 4: GLM 1 TU map + DLPFC ROI betas'
    'fig5',  'fig_neural_DV',     'Fig 5: GLM 2 |DV| map + BIC vs performance / log-lik'
    'tab1',  'tab_augmented',     'Table 1: hybrid model augmented with decoded regressors'
    'tabS1', 'tab:compare',       'Supp Table 1: softmax/UCB/Thompson/hybrid model comparison'
    'pxp',   'fig_pxp',           'Text: protected exceedance probability (random-effects BMS)'
    'S1',    'fig:learning',      'Supp Fig 1: learning curves (human, model)'
    'S2',    'fig:psycho',        'Supp Fig 2: psychometric curves + condition probit (human, model)'
    'S3',    'fig:simulate',      'Supp Fig 3: generative performance of the 4 models'
    'S4',    'fig:simulate_more', 'Supp Fig 4: performance over the w grid'
    'S5',    'fig:perf',          'Supp Fig 5: w vs performance'
    'S6',    'fig:recovery',      'Supp Fig 6: parameter recovery'
    'S7',    'fig_neural_corr',   'Supp Fig 7: GLM 1 |RU| and TU cluster-FWE maps'
    'S8',    'fig:vifs',          'Supp Fig 8 (inferred): VIFs (GLM 36 design)'
    'S9',    'fig_neural_1reg',   'Supp Fig 9: single-regressor GLMs 67/68/69'
    'tabS3', 'tab_clusters_RU',   'Supp Table 3: |RU| clusters (GLM 1)'
    'tabS4', 'tab_clusters_TU',   'Supp Table 4: TU clusters (GLM 1)'
    'tabS5', 'tab_clusters_DV',   'Supp Table 5: |DV| clusters (GLM 2)'
    'resid', 'fig_residuals',     'Text: residual variance in left M1 vs TU^2'
    'glm2a', 'fig_glm2a_bms',     'SI: GLM 2 vs 2A (RT) Bayesian model comparison in left M1'
    };
end

function s = read_text(f)
s = '';
if exist(f, 'file'); s = fileread(f); end
end
