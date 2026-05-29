function validation = validate_pure_breakage_solution(lib, Gamma_stls, opts)
% Re-simulate the fixed-pivot PBE with the identified breakage kernel.

if nargin < 3 || isempty(opts)
    opts = struct();
end

x = lib.x;
B = lib.B;
N0 = lib.N0;
tspan = lib.tspan;
N_num = lib.N_num;
Gamma_true = lib.Gamma_true;
validRows = lib.validRows;

N = numel(x);
Nt = numel(tspan);

G = spdiags(Gamma_stls, 0, N, N);
A_stls = B * G - G;

odeRelTol = get_option(opts, 'odeRelTol', get_option(opts, 'RelTol', 1e-10));
odeAbsTol = get_option(opts, 'odeAbsTol', get_option(opts, 'AbsTol', 1e-12));
odeOpts = odeset('RelTol', odeRelTol, 'AbsTol', odeAbsTol, 'NonNegative', 1:N);
[t_stls, N_stls] = ode15s(@(~, Nstate) A_stls * Nstate, tspan, N0, odeOpts);
N_stls = N_stls.';

mass_true = x.' * N_num;
mass_stls = x.' * N_stls;

relErr_traj_stls = zeros(1, Nt);
for k = 1:Nt
    denom = max(norm(N_num(:, k), 2), 1e-14);
    relErr_traj_stls(k) = norm(N_stls(:, k) - N_num(:, k), 2) / denom;
end

relErr_gamma_stls = norm(Gamma_stls(validRows) - Gamma_true(validRows), 2) ...
    / max(norm(Gamma_true(validRows), 2), 1e-14);

validation = struct();
validation.A_stls = A_stls;
validation.t_stls = t_stls.';
validation.N_stls = N_stls;
validation.mass_true = mass_true;
validation.mass_stls = mass_stls;
validation.relErr_traj_stls = relErr_traj_stls;
validation.relErr_gamma_stls = relErr_gamma_stls;
end

function value = get_option(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
