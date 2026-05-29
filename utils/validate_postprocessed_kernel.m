function postValidation = validate_postprocessed_kernel(lib, post, resultFile, opts)
%VALIDATE_POSTPROCESSED_KERNEL Re-simulate the PBE with fitted Gamma(x).

if nargin < 3 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 4 || isempty(opts)
    opts = struct();
end

Gamma_post = evaluate_postprocessed_kernel(post, lib.x);

firstValid = lib.validRows(1);
if firstValid > 2
    Gamma_post(2:firstValid-1) = 0;
end

raw = validate_pure_breakage_solution(lib, Gamma_post, opts);

postValidation = struct();
postValidation.Gamma_post = Gamma_post;
postValidation.A_post = raw.A_stls;
postValidation.t_post = raw.t_stls;
postValidation.N_post = raw.N_stls;
postValidation.mass_true = raw.mass_true;
postValidation.mass_post = raw.mass_stls;
postValidation.relErr_traj_post = raw.relErr_traj_stls;
postValidation.relErr_gamma_post = raw.relErr_gamma_stls;
postValidation.maxRelErr_traj_post = max(raw.relErr_traj_stls);
postValidation.finalRelErr_traj_post = raw.relErr_traj_stls(end);
postValidation.maxMassDrift_post = max(abs(raw.mass_stls - raw.mass_stls(1)));

fprintf('\n============================================================\n');
fprintf('Post-processed PBE re-simulation error\n');
fprintf('============================================================\n');
fprintf('Kernel rel. L2 error      = %.3e\n', postValidation.relErr_gamma_post);
fprintf('Max PBE traj. rel. error  = %.3e\n', postValidation.maxRelErr_traj_post);
fprintf('Final PBE traj. rel. error= %.3e\n', postValidation.finalRelErr_traj_post);
fprintf('Max mass drift            = %.3e\n', postValidation.maxMassDrift_post);
fprintf('============================================================\n\n');

if ~isempty(resultFile)
    Gamma_post = postValidation.Gamma_post;
    A_post = postValidation.A_post;
    t_post = postValidation.t_post;
    N_post = postValidation.N_post;
    mass_post = postValidation.mass_post;
    relErr_gamma_post = postValidation.relErr_gamma_post;
    relErr_traj_post = postValidation.relErr_traj_post;
    maxRelErr_traj_post = postValidation.maxRelErr_traj_post;
    finalRelErr_traj_post = postValidation.finalRelErr_traj_post;
    maxMassDrift_post = postValidation.maxMassDrift_post;
    postKernel = post;

    save(resultFile, ...
        'Gamma_post', 'A_post', 't_post', 'N_post', 'mass_post', ...
        'relErr_gamma_post', 'relErr_traj_post', ...
        'maxRelErr_traj_post', 'finalRelErr_traj_post', ...
        'maxMassDrift_post', 'postKernel', 'postValidation', '-append');
end
end
