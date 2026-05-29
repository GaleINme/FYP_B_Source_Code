function Gamma = evaluate_postprocessed_kernel(post, x)
%EVALUATE_POSTPROCESSED_KERNEL Evaluate a compact fitted Gamma(x) model.

x = x(:);
p = post.params;

switch post.name
    case 'constant'
        Gamma = p.C * ones(size(x));

    case 'power law'
        Gamma = p.A .* max(x ./ p.xref, eps) .^ p.p;

    case 'thresholded power rise'
        if isfield(post, 'xfit') && ~isempty(post.xfit)
            xmax = max(post.xfit(:));
        else
            xmax = max(x);
        end
        denom = max(xmax - p.xs, eps);
        z = max((x - p.xs) ./ denom, 0);
        Gamma = p.C + p.A .* z .^ p.p;

    case 'thresholded rise-decay'
        Gamma = zeros(size(x));
        m = x >= p.xs;
        z = x(m) - p.xs;
        Gamma(m) = (1 - exp(-z ./ p.tau_r)) .* ...
            (p.C + p.A .* exp(-z ./ p.tau_d));

    case 'lognormal peak'
        xeff = max(x, min(x(x > 0)));
        Gamma = p.C + p.A .* exp(-0.5 .* (log(xeff ./ p.x0) ./ p.sigma) .^ 2);

    case 'exponential decay'
        z = max(x - p.xs, 0);
        Gamma = p.C + p.A .* exp(-z ./ p.tau);

    otherwise
        error('Unknown post-processed kernel model "%s".', post.name);
end

Gamma = max(real(Gamma), 0);
Gamma(~isfinite(Gamma)) = 0;
if ~isempty(Gamma) && x(1) <= 0
    Gamma(1) = 0;
end
end
