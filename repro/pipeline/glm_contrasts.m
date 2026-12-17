function c = glm_contrasts(model)
% GLM_CONTRASTS  Group-level contrasts per GLM, as used for the paper (show_figure 'fig:glms', 'tab:glm1', 'tab:glm4').
% Paper GLM 1 = code 163, GLM 2 = 165, GLM 3 = 162, GLM 4 = 161.
switch model
    case {163, 165}
        c = {'KL_structures', 'KL_weights', 'KL_structures - KL_weights'};
    case 162
        c = {'KL_clusters', 'PEs', 'KL_clusters - PEs'};
    case 161
        c = {'FPEs', 'SPEs', 'SPEs - FPEs'};
    otherwise
        error('repro:glm', 'no paper contrasts defined for GLM %d', model);
end
end
