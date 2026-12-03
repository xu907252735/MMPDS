function [mix, opts] = fcm_misx_sparse_MM_variants(mix, data, opts, labels)
%FCM_MISX_SPARSE_MM_VARIANTS  MMPDS and its blocking variants.
%
%   [mix, opts] = fcm_misx_sparse_MM_variants(mix, data, opts, labels)
%
%   Matrix-form majorization-minimization for incomplete-data fuzzy c-means.
%   Filling the missing coordinates of each squared-distance term with the
%   corresponding coordinate of the current centre gives an upper bound on
%   the observed-data objective; minimizing that bound yields the membership
%   and centre updates (15) of the paper using only observed entries, the
%   observation mask and the current centres.  Five implementations share
%   this update and differ only in the arrays they keep resident.
%
%   Options
%     opts.MMvariant        'MM'          full matrix form (MMPDS)
%                           'MM_block'    sample blocks of opts.blockSize
%                           'MM_cblock'   cluster blocks of
%                                         opts.clusterBlockSize (BMMPDS)
%                           'MM_sparse'   streaming, blockSize = 1
%                           'MM_weighted' weighted FCM, opts.weights
%     opts.blockSize        sample block size for 'MM_block'
%     opts.clusterBlockSize cluster block size for 'MM_cblock'
%     opts.weights          p-by-1 feature weights for 'MM_weighted'
%     opts.storePartition   keep the full mix.R and mix.D (default false)
%     opts.ncenters         number of clusters (required)
%     opts.f                fuzzifier (default 2)
%     opts.maxit            maximum number of iterations (default 2000)
%     opts.tol              relative objective-change tolerance
%     opts.TimeComp         1 for wall-clock timing, 0 for CPU time
%     opts.disp.it          positive values print the objective every
%                           iteration
%
%   Outputs
%     mix.m                 updated centres
%     mix.labels            final hard labels (argmin of the distances)
%     mix.D, mix.R          distances and memberships, only when
%                           opts.storePartition is true
%     opts.Obj_fun          objective after every iteration
%     opts.nObj_fun         final observed-data objective
%     opts.itnum            number of completed iterations
%     opts.time.it          time spent in each iteration
%     opts.metric           clustering metrics, when requested
%
%   Working memory of the five variants is listed in Table 1 of the paper:
%   the full form keeps O(nc + pc) entries, sample blocking keeps
%   O(n_max c + pc), feature blocking O(nc + p_max c) and cluster blocking
%   O(nq + pq + n), where q is the cluster block size.
if ~isfield(opts, 'TimeComp'), opts.TimeComp = 1; end
if opts.TimeComp, tt = tic; else, tstart = cputime; end
if isfield(opts,'maxit'), niters = opts.maxit; else, niters = 2000; end
if isfield(opts,'f'), f = opts.f; else, f = 2; end
if f <= 1, error('opts.f must be larger than 1.'); end
if isfield(opts,'tol'), test = 1; else, test = 0; end
if ~isfield(opts, 'ncenters'), error('opts.ncenters must be specified.'); end
if ~isfield(opts, 'disp') || ~isfield(opts.disp, 'it'), opts.disp.it = 0; end
if ~isfield(opts, 'calcProbe'), opts.calcProbe = 0; end
if ~isfield(opts, 'storePartition'), opts.storePartition = 0; end
if ~isfield(opts, 'MMvariant') || isempty(opts.MMvariant), opts.MMvariant = 'MM'; end

ncenters = opts.ncenters;
X_train  = data.X_train;
O        = data.O;
if isfield(data,'M') && ~isempty(data.M)
    M = data.M;
else
    M = ~O;
end
[d, ndata] = size(X_train);
Id = ones(d, 1);
In = ones(1, ndata);
Ic = ones(ncenters, 1);
lambda = min(0.001, 1/norm(mix.m, 1)^2);
eold = inf;

variant = lower(opts.MMvariant);
if ~isfield(opts, 'blockSize') || isempty(opts.blockSize) || opts.blockSize <= 0
    opts.blockSize = min(ndata, max(1000, floor(2e6/max(ncenters,1))));
end
if ~isfield(opts, 'clusterBlockSize') || isempty(opts.clusterBlockSize) || opts.clusterBlockSize <= 0
    opts.clusterBlockSize = min(ncenters, 256);
end

blockSize  = ndata;
cblockSize = ncenters;
useW       = false;
switch variant
    case 'mm'
    case 'mm_block'
        blockSize = opts.blockSize;
    case 'mm_cblock'
        cblockSize = opts.clusterBlockSize;
    case 'mm_sparse'
        blockSize = 1;
    case 'mm_weighted'
        useW = true;
    otherwise
        error('Unknown opts.MMvariant: %s', opts.MMvariant);
end

if useW
    if ~isfield(opts, 'weights') || isempty(opts.weights)
        error('MM_weighted requires opts.weights.');
    end
    w = opts.weights(:);
    if numel(w) ~= d, error('opts.weights must be a d×1 vector.'); end
    if any(~isfinite(w)) || any(w < 0)
        error('opts.weights must be finite and nonnegative.');
    end
    Xw = spdiags(w, 0, d, d) * X_train;
else
    w = ones(d, 1);
    Xw = X_train;
end
X2w = full((X_train.^2)' * w);

store = (nargout > 1);
opts.time.it = zeros(1, niters);
opts.time.metric = zeros(1, niters);
if store, opts.Obj_fun = zeros(1, niters); end
if opts.storePartition
    mix.R = zeros(ndata, ncenters);
    mix.D = zeros(ndata, ncenters);
else
    mix.R = [];
    mix.D = [];
end

calcRMSE = 0;
if store && opts.calcProbe
    if ~isfield(data, 'X_org')
        error('opts.calcProbe=1 requires data.X_org.');
    end
    X_org = data.X_org;
    [i_rmse, j_rmse] = find(M);
    if ~isempty(i_rmse)
        rmse_ind = sub2ind(size(X_train), i_rmse, j_rmse);
        rmse_val = full(X_org(rmse_ind));
        RMSE = zeros(1, niters);
        calcRMSE = 1;
    else
        opts.calcProbe = 0;
    end
end

calcMetric = 0;
if store && isfield(labels, 'trueLabels') && ~isempty(labels.trueLabels)
    metric = cell(1, niters);
    calcMetric = 1;
end

if opts.TimeComp, opts.time.preit = toc(tt); else, opts.time.preit = cputime - tstart; end

for n = 1:niters
    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    opts.itnum = n;

    V  = mix.m;
    V2 = V.^2;
    wV2 = w .* V2;

    A = zeros(d, ncenters);
    C = zeros(d, ncenters);
    B = zeros(1, ncenters);
    CE = 0;
    idx_all = zeros(ndata, 1);

    for ib = 1:blockSize:ndata
        inds = ib:min(ndata, ib+blockSize-1);
        Xb  = X_train(:, inds);
        Xwb = Xw(:, inds);
        Ob  = O(:, inds);
        Mb  = M(:, inds);
        x2b = X2w(inds);

        if cblockSize >= ncenters
            Db = x2b - 2*(Xwb'*V) + Ob'*wV2;
            Db = max(Db, 0);

            tmp = (Db + eps).^(1/(1-f));
            rowsum = sum(tmp, 2);
            Rb = tmp ./ (rowsum + eps);
            mfb = Rb.^f;

            CE = CE + sum(sum(Db .* mfb));
            A  = A + Xb*mfb;
            C  = C + Mb*mfb;
            B  = B + sum(mfb, 1);

            [~, idxb] = min(Db, [], 2);
            idx_all(inds) = idxb;

            if opts.storePartition
                mix.R(inds, :) = Rb;
                mix.D(inds, :) = Db;
            end
        else
            rowsum = zeros(numel(inds), 1);
            for ks = 1:cblockSize:ncenters
                kk = ks:min(ncenters, ks+cblockSize-1);
                Dk = x2b - 2*(Xwb'*V(:,kk)) + Ob'*wV2(:,kk);
                Dk = max(Dk, 0);
                tmpk = (Dk + eps).^(1/(1-f));
                rowsum = rowsum + sum(tmpk, 2);
            end

            minD = inf(numel(inds), 1);
            idxb = zeros(numel(inds), 1);
            for ks = 1:cblockSize:ncenters
                kk = ks:min(ncenters, ks+cblockSize-1);
                Dk = x2b - 2*(Xwb'*V(:,kk)) + Ob'*wV2(:,kk);
                Dk = max(Dk, 0);
                tmpk = (Dk + eps).^(1/(1-f));
                Rk = tmpk ./ (rowsum + eps);
                mfk = Rk.^f;

                CE = CE + sum(sum(Dk .* mfk));
                A(:, kk) = A(:, kk) + Xb*mfk;
                C(:, kk) = C(:, kk) + Mb*mfk;
                B(kk)    = B(kk) + sum(mfk, 1);

                [dmin, imin] = min(Dk, [], 2);
                better = dmin < minD;
                minD(better) = dmin(better);
                sel = imin(better);
                vals = kk(sel);
                idxb(better) = vals(:);

                if opts.storePartition
                    mix.D(inds, kk) = Dk;
                    mix.R(inds, kk) = Rk;
                end
            end
            idx_all(inds) = idxb;
        end
    end

    e = CE + lambda*sum(V(:).^2);

    mix.m = (w .* (A + C.*V)) ./ (w .* B + lambda);

    if opts.TimeComp, opts.time.it(n) = toc(tt);
    else, opts.time.it(n) = cputime - tstart; end

    labels.predictedLabels = idx_all;
    mix.labels = idx_all;

    if calcRMSE
        X_pred = mix.m(sub2ind(size(mix.m), i_rmse, idx_all(j_rmse)));
        diff = double(X_pred) - double(rmse_val);
        RMSE(n) = sqrt(mean(diff.^2));
    end

    converged = test && n > 1 && abs(eold - e) / max(abs(eold), eps) < opts.tol;
    lastIter  = converged || (n == niters);

    if calcMetric && lastIter
        tmet = tic;
        metric{n} = ClusteringMetrics(labels);
        opts.time.metric(n) = toc(tmet);
    end

    if store
        opts.Obj_fun(n) = CE;
    end

    if opts.disp.it > 0
        if n > 1
            fprintf(1, 'Iter %4d  nObj_fun %11.6f, relative decrement %e\n', ...
                n, e, (eold - e) / max(abs(eold), eps));
        else
            fprintf(1, 'Iter %4d  nObj_fun %11.6f\n', n, e);
        end
        if n > 1 && e > eold
            fprintf('----> nObj_fun increased in iteration %4d\n', n);
        end
    end

    if converged
        break;
    end
    eold = e;
end

opts.time.it     = opts.time.it(1:opts.itnum);
opts.time.metric = opts.time.metric(1:opts.itnum);
opts.nObj_fun = CE;
opts.M_vals   = e;
if store
    opts.Obj_fun = opts.Obj_fun(1:opts.itnum);
    if calcRMSE, opts.RMSE = RMSE(1:opts.itnum); end
    if calcMetric, opts.metric = metric(1:opts.itnum); end
end
end
