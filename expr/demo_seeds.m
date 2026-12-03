function demo_seeds()
%DEMO_SEEDS  PDS-E and MMPDS on the Seeds data at 25%, 50% and 75% missing.
%
%   This script follows the protocol of Tables 3 and 4 of the paper:
%
%       * one missingness mask per rate (stored in data/seeds);
%       * five repetitions, each with ten initialisations -- run t uses the
%         seeds (t-1)*10+1 ... (t-1)*10+10, the first five with random seed
%         indices and the last five with WKPP;
%       * within a repetition the initialisation with the lowest final
%         objective is kept, together with its ACC and its running time;
%       * ACC, CE and the time are summarised as the mean of the five
%         selected runs, ACC and CE also with their standard deviation.
%
%   Both solvers start from the same centres, so the comparison isolates the
%   effect of the matrix-form updates.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'prog'));

rates  = [25 50 75];
nRun   = 5;        % repetitions
nInit  = 10;       % initialisations per repetition
half   = nInit / 2;
methods = {'PDS-E', 'MMPDS'};

fprintf('\n===== Seeds, c = 3 =====\n');
fprintf('protocol: %d repetitions x %d initialisations, best of each repetition\n', ...
    nRun, nInit);

for r = 1:numel(rates)
    rate = rates(r);
    S = load(fullfile(here, 'data', 'seeds', sprintf('missing_%d.mat', rate)));

    O = logical(S.O);
    X = full(S.X_train);
    X(~O) = 0;
    data = struct();
    data.X_train = sparse(X);
    data.O       = sparse(double(O));
    data.M       = sparse(double(~O));

    lab = double(S.Labels); lab = lab(:);
    c   = numel(unique(lab));

    X0 = full(S.X_train);
    for i = 1:size(X0,1)                     % mean imputation, used only to
        Xi = X0(i,:);                        % pick the initial centres
        Xi(~O(i,:)) = mean(Xi(O(i,:)));
        X0(i,:) = Xi;
    end
    data.X_imputed = X0;                     % WKPP reads this field

    base = struct();
    base.ncenters = c;
    base.f        = 2;
    base.maxit    = 2000;
    base.tol      = 1e-8;
    base.TimeComp = 1;
    base.disp.it  = 0;
    base.algs     = 'ifcmPDS2_E';
    base.labels   = struct('trueLabels', lab);
    base.Lab      = base.labels;

    CE  = nan(nRun, numel(methods));
    ACC = nan(nRun, numel(methods));
    TM  = nan(nRun, numel(methods));
    IT  = nan(nRun, numel(methods));

    for t = 1:nRun
        best = [inf inf];
        for j = 1:nInit
            seed = (t-1)*nInit + j;
            rng(seed);
            if j <= half
                idx = randperm(size(X0,2), c);
                mu  = X0(:, idx);
            else
                o0 = base; o0.seed = seed;
                mu = wkmpp_Xm(data, o0);
            end

            for m = 1:numel(methods)
                mix0 = struct(); mix0.m = mu;
                if m == 1
                    o = base;
                    [mix, o] = fcm_misx_sparse(mix0, data, o, o.Lab);
                else
                    o = base;
                    o.MMvariant = 'MM';
                    o.storePartition = true;      % keep the memberships
                    [mix, o] = fcm_misx_sparse_MM_variants(mix0, data, o, o.Lab);
                end
                ce = o.Obj_fun(end);
                if ce < best(m)
                    best(m)  = ce;
                    CE(t,m)  = ce;
                    TM(t,m)  = sum(o.time.it(1:o.itnum));
                    IT(t,m)  = o.itnum;
                    [~, pred] = max(mix.R, [], 2);
                    met = ClusteringMetrics(struct('trueLabels', lab, ...
                                                   'predictedLabels', pred(:)));
                    ACC(t,m) = met.ACC;
                end
            end
        end
    end

    nnzO = nnz(data.O);
    pm   = char(177);
    fprintf('\n-- missing rate %d%% --\n', rate);
    fprintf('%-8s %16s %18s %10s %7s\n', 'method', 'CE (x100/nnz)', 'ACC', 'time (s)', 'iters');
    fprintf('%s\n', repmat('-', 1, 64));
    for m = 1:numel(methods)
        fprintf('%-8s %8.2f %s %-5.2f %8.3f %s %-6.3f %10.4f %7.1f\n', ...
            methods{m}, 100*mean(CE(:,m))/nnzO, pm, 100*std(CE(:,m))/nnzO, ...
            mean(ACC(:,m)), pm, std(ACC(:,m)), mean(TM(:,m)), mean(IT(:,m)));
    end
    fprintf('speed-up MMPDS over PDS-E: %.2fx\n', mean(TM(:,1)) / mean(TM(:,2)));
end
fprintf('\n');
end
