function c = uep_contrasts(model)
% UEP_CONTRASTS  Contrast lists exactly as in the original run_ccnl_fmri_con.m.
% GLMs 67-70: the nuisance contrast 'trial_onset_timeouts' of the original (commented-out) call is
% dropped: subjects without timeouts have no such regressor and ccnl_fmri_con then fails (index
% error). It is the last contrast, so con1 (the paper's map) is unaffected.
% The group-level directory con<k> follows list order (e.g. GLM 45: con1 = RU, con2 = TU).
switch model
    case 45, c = {'RU', 'TU', 'V', 'VTU', 'trial_onset', 'choice_onset', 'feedback_onset'};
    case 29, c = {'DV', 'trial_onset', 'choice_onset', 'feedback_onset'};
    case 71, c = {'DV', 'RT', 'trial_onset', 'choice_onset', 'feedback_onset'};
    case 72, c = {'RT', 'trial_onset', 'choice_onset', 'feedback_onset'};
    case 67, c = {'RU', 'trial_onset', 'feedback_onset', 'trial_onset_L'};
    case 68, c = {'TU', 'trial_onset', 'feedback_onset', 'trial_onset_L'};
    case 69, c = {'V', 'trial_onset', 'feedback_onset', 'trial_onset_L'};
    case 70, c = {'VTU', 'trial_onset', 'feedback_onset', 'trial_onset_L'};
    otherwise, error('repro:con', 'No contrast list recorded for GLM %d', model);
end
end
