function cross_subj_lik(roi_glmodel, roi_contrast, glmodel, standardize, clusterFWEcorrect, extent, odd_runs, contra)

    % correlate neural BIC with log likelihood of choices 

% TODO dedupe with cross_subject.m

if ~exist('standardize', 'var')
    standardize = false;
end
if ~exist('clusterFWEcorrect', 'var')
    clusterFWEcorrect = true;
end
if ~exist('extent', 'var')
    extent = [];
end
if ~exist('odd_runs', 'var')
    odd_runs = false;  % all runs
end
if ~exist('contra', 'var')
    contra = false;  % use contralateral ROIs 
end

what = 'sphere';

EXPT = exploration_expt();

data = load_data;

filename = sprintf('cross_subj_lik_bic_roiglm%d_%s_glm%d_%s_standardize=%d_corr=%d_extent=%d_contra=%d.mat', roi_glmodel, replace(roi_contrast, ' ', '_'), glmodel, what, standardize, clusterFWEcorrect, extent, contra);
disp(filename);


% get ROIs
if contra
    [masks, region] = get_masks_contra(roi_glmodel, roi_contrast, clusterFWEcorrect, extent);
else
    [masks, region] = get_masks(roi_glmodel, roi_contrast, clusterFWEcorrect, extent);
end

% get lik
%

load results_glme_fig3_nozscore.mat;

tbl = data2table(data,0,1); % don't standardize

% [uep-repro PATCH P-RMPATH] the Cannon SPM module path does not exist elsewhere; only remove it if present
if ~isdeployed && exist('/n/sw/helmod/apps/centos7/Core/spm/12.7487-fasrc01/external/fieldtrip/external/stats/', 'dir'); rmpath('/n/sw/helmod/apps/centos7/Core/spm/12.7487-fasrc01/external/fieldtrip/external/stats/'); end % for binopdf; use the MATLAB one, not SPM one

loglik = []; % P(better option)
for s = 1:length(data)
    c = tbl.C(tbl.S == s); % I(a == 1)
    y = predict(results_VTURU, tbl(tbl.S == s,:));  % P(a == 1)
    lik = binopdf(c,1,y);
    loglik = [loglik; sum(log(lik))];
end


for c = 1:length(masks)
    mask = masks{c};
    [~, masknames{c}, ~] = fileparts(mask);

    clear b;
    for s = 1:length(data)
        bic(s) = ccnl_bic(EXPT, glmodel, mask, s)
    end
    all_bic{c} = bic;

    [r, p] = corr(loglik, bic');

    disp(mask);
    r
    p

    ps(c,:) = p;
    rs(c,:) = r;
end

p_uncorr = ps;
p_corr = 1 - (1 - ps) .^ length(ps);
r = rs;

save(filename, '-v7.3');

if exist('region', 'var')
    masknames = region';
end
table(masknames', p_uncorr, p_corr, r)
