function uep_behavior(analysis, varargin)
% UEP_BEHAVIOR  Recompute behavioral fits / simulations with the ORIGINAL scripts.
%
%   uep_behavior('refit_fig3')     model_comparison.m (4 mixed-effects probit GLMEs; ~10-60 min) and a
%                                  report of how close the refit is to the canonical cached
%                                  results_glme_fig3_nozscore.mat  -> FIG_DIR/refit_fig3.json
%   uep_behavior('fig4')           condition probit GLME used by Fig 2 / Supp Fig 2 (results_glme_fig4_nozscore.mat)
%   uep_behavior('simulate')       simulate.m        -> simulate.mat                 (Supp Fig 3; minutes)
%   uep_behavior('simulate_more')  simulate_more(16,10) -> simulate_more_nws=16_niters=10.mat (Supp Fig 4; ~6 h)
%   uep_behavior('recovery')       recovery_gen.m    -> recovery_gen_mvnrnd.mat      (Supp Fig 6; ~4 h)
%
% Recomputed files are written to <work>/recompute/ and, with a trailing 'install' argument,
% copied into <work>/ where the figure code reads them (replacing the shipped cache).
% The canonical behavioral fit feeding every fMRI GLM stays the authors' cached
% results_glme_fig3_nozscore.mat (see README); 'refit_fig3' never replaces it.

install = any(strcmpi(varargin, 'install'));
cfg = repro_config();
work = uep_prepare_work();
rdir = fullfile(work, 'recompute'); if ~exist(rdir, 'dir'); mkdir(rdir); end
copyfile(fullfile(work, 'data.csv'), fullfile(rdir, 'data.csv'));
copyfile(fullfile(work, 'results_glme_fig3_nozscore.mat'), fullfile(rdir, 'results_glme_fig3_nozscore.mat'));
cdir = pwd; c = onCleanup(@() cd(cdir));
cd(rdir);
t0 = tic;
switch analysis
    case 'refit_fig3'
        data = load_data;
        % (a) the version that produced the cached file (commit 9b783af, default EBMethod)
        model_comparison_9b783af(data);   % -> results_glme_fig3_nozscore_refit_9b783af.mat
        report_refit(cfg, work, rdir, 'results_glme_fig3_nozscore_refit_9b783af.mat', 'refit_fig3.json');
        % (b) same models, maximum-likelihood over optimizer settings (reaches the cached optimum in R2024b)
        model_comparison_bestfit(data);   % -> results_glme_fig3_nozscore_refit_bestfit.mat
        report_refit(cfg, work, rdir, 'results_glme_fig3_nozscore_refit_bestfit.mat', 'refit_fig3_bestfit.json');
        % (c) HEAD's model_comparison.m (EBMethod TrustRegion2D); reported for completeness
        if ~strcmp(getenv('UEP_REFIT_HEAD'), '0')
            model_comparison(data);       % -> results_glme_fig3_nozscore_TrustRegion2D_seq.mat
            report_refit(cfg, work, rdir, 'results_glme_fig3_nozscore_TrustRegion2D_seq.mat', 'refit_fig3_HEAD_TrustRegion2D.json');
        end
        out = '';
    case 'fig4'
        data = load_data;
        tbl = data2table(data,0,1);
        formula = 'C ~ -1 + cond + cond:V + (-1 + cond + cond:V|S)';
        results = fitglme(tbl,formula,'Distribution','Binomial','Link','Probit','DummyVarCoding','Full'); %#ok<NASGU>
        save results_glme_fig4_nozscore results
        out = 'results_glme_fig4_nozscore.mat';
    case 'simulate'
        run_script('simulate');
        out = 'simulate.mat';
    case 'simulate_more'
        simulate_more(16, 10);
        out = 'simulate_more_nws=16_niters=10.mat';
    case 'recovery'
        run_script('recovery_gen');
        out = 'recovery_gen_mvnrnd.mat';
    otherwise
        error('repro:behavior', 'unknown analysis %s', analysis);
end
fprintf('[uep_behavior] %s done in %.1f min\n', analysis, toc(t0)/60);
if install && ~isempty(out)
    copyfile(fullfile(rdir, out), fullfile(work, out));
    fprintf('installed %s into %s\n', out, work);
end
end

function run_script(name)
% the original simulate.m / recovery_gen.m are scripts beginning with "clear all"
eval(name);   % scripts (not functions); "clear all" only clears this helper's workspace
end

function report_refit(cfg, work, rdir, refit_file, json_name)
A = load(fullfile(work, 'results_glme_fig3_nozscore.mat'));
B = load(fullfile(rdir, refit_file));
fprintf('--- refit report: cached vs %s\n', refit_file);
names = {'results_V', 'results_VRU', 'results_VTU', 'results_VTURU'};
rep = struct();
for i = 1:numel(names)
    a = A.(names{i}); b = B.(names{i});
    [fa, ~, sa] = fixedEffects(a); [fb, ~, sb] = fixedEffects(b);
    rep.(names{i}).coef_names = sa.Name';
    rep.(names{i}).fixed_cached = fa'; rep.(names{i}).fixed_refit = fb';
    rep.(names{i}).se_cached = sa.SE'; rep.(names{i}).se_refit = sb.SE';
    rep.(names{i}).BIC_cached = a.ModelCriterion.BIC; rep.(names{i}).BIC_refit = b.ModelCriterion.BIC;
    rep.(names{i}).max_abs_diff_fixed = max(abs(fa - fb));
    ra = randomEffects(a); rb = randomEffects(b);
    rep.(names{i}).max_abs_diff_random = max(abs(ra - rb));
    fprintf('%-14s max|dfixed| = %.2g  max|drandom| = %.2g  BIC %.2f vs %.2f\n', names{i}, ...
        rep.(names{i}).max_abs_diff_fixed, rep.(names{i}).max_abs_diff_random, a.ModelCriterion.BIC, b.ModelCriterion.BIC);
end
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
fid = fopen(fullfile(cfg.fig_dir, json_name), 'w'); fprintf(fid, '%s', jsonencode(rep, 'PrettyPrint', true)); fclose(fid);
end
