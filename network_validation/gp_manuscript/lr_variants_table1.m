function T = lr_variants_table1(n_boot, n_samp)
% Table 1 rows of the linear regression variants (Linear, Quadratic, Joint, All)
% with the bootstrap of the other rows (table1_bootstrap.m): the same resample
% indices (rng(b), randi(n, n_samp, 1) for resample b) on the 10^3 training and
% 10^3 test samples, NMSE (Eq. 7, nmse_eq7.m), mean and standard deviation.
% Predictions of each variant's selected model from
% linear_regression/lr_variants_bootstrap.py (results/lr_variants_pred_*.csv).
% Writes results/table1_lr_variants.csv.
%
%   T = lr_variants_table1();     % 1000 resamples of 1000
if nargin < 1, n_boot = 1000; end
if nargin < 2, n_samp = 1000; end
here = fileparts(mfilename('fullpath'));
nv = fileparts(here);
addpath(nv);
cfg = sntm_config();
root = cfg.ntm_ml_root;
e3 = fullfile(root, 'data', 'data_baseline_models', 'e3_data');
D = {readmatrix(fullfile(e3, 'bias_train_e3.csv')), readmatrix(fullfile(e3, 'bias_val_e3.csv'))};
P = {readtable(fullfile(root, 'linear_regression', 'results', 'lr_variants_pred_train.csv')), ...
     readtable(fullfile(root, 'linear_regression', 'results', 'lr_variants_pred_test.csv'))};
setname = ["train", "test"];
tname = ["phi_tau", "Delta_tau"];
variants = ["Linear", "Quadratic", "Joint", "All"];
rows = {};
for k = 1:2
    n = size(D{k}, 1);
    I = zeros(n_samp, n_boot);
    for b = 1:n_boot
        rng(b);
        I(:, b) = randi(n, n_samp, 1);
    end
    for t = 1:2
        y = D{k}(:, 6 + t);
        for v = variants
            p = P{k}.(tname(t) + "_" + v);
            e = zeros(n_boot, 1);
            for b = 1:n_boot
                e(b) = nmse_eq7(p(I(:, b)), y(I(:, b)));
            end
            rows(end+1, :) = {v, setname(k), tname(t), mean(e), std(e)}; %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'variant', 'set', 'target', 'nmse_mean', 'nmse_sd'});
writetable(T, fullfile(nv, 'results', 'table1_lr_variants.csv'));
disp(T)
end
