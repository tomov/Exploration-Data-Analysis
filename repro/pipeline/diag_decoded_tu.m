% Diagnostic for README Known discrepancy 13: distribution of the decoded DLPFC TU and of V./TU-hat.
% Run with cwd anywhere and env W=<DERIV>/work:  matlab -batch diag_decoded_tu
cd(getenv('W'));
f = dir('univariate_decoder_refactored_roiglm-1_dlpfc_glm45_TU_*.mat');
for i=1:numel(f), disp(f(i).name); end
S = load(f(1).name, 'data', 'exclude', 'V_all', 'masks');
disp(S.masks);
for c = 1:size(S.data(1).act,2)
  act = []; for s=1:numel(S.data), act=[act; S.data(s).act(:,c)]; end
  a = act(~S.exclude); v = S.V_all(~S.exclude);
  fprintf('mask %d: n=%d  frac<=0 %.3f  frac|a|<0.1*sd %.3f  quantiles a %s\n', c, numel(a), mean(a<=0), mean(abs(a)<0.1*std(a)), mat2str(quantile(a,[0.01 .25 .5 .75 .99]),3));
  r = v./a; fprintf('   V/a quantiles %s  max|V/a| %.3g  share of norm^2 from top 1%%: %.3f\n', mat2str(quantile(r,[0.01 .5 .99]),3), max(abs(r)), topshare(r));
  persub = arrayfun(@(s) mean(S.data(s).act(~S.data(s).exclude,c)), 1:numel(S.data));
  fprintf('   per-subject mean act: %s\n', mat2str(persub,2));
end
function x = topshare(r), q = sort(r.^2,'descend'); x = sum(q(1:ceil(numel(q)/100)))/sum(q); end
