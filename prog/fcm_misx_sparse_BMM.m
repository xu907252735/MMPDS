function [mix, opts] = fcm_misx_sparse_BMM(mix, data, opts, labels)
%FCM_MISX_SPARSE_BMM  BMMPDS (MMPDS-C): cluster-block matrix-form solver.
%
%   [mix, opts] = fcm_misx_sparse_BMM(mix, data, opts, labels)
%
%   Evaluates the distances in blocks of at most opts.clusterBlockSize
%   centres and performs the second pass over the blocks to accumulate the
%   centre updates.  Keeping only q columns of the distance matrix resident
%   bounds the working memory by O(nq + pq + n) entries instead of
%   O(nc + pc) for the full form, while reproducing exactly the same updates
%   in exact arithmetic (Proposition 2 of the paper).
%
%   Options
%     opts.clusterBlockSize  centres per block (default min(256, ncenters))
%     opts.storePartition    keep the full mix.D and mix.R (default true)
%     opts.ncenters          number of clusters (required)
%     opts.f                 fuzzifier (default 2)
%     opts.maxit             maximum number of iterations (default 2000)
%     opts.tol               relative objective-change tolerance
%     opts.TimeComp          1 for wall-clock timing, 0 for CPU time
%     opts.disp.it           positive values print the objective
%
%   Outputs
%     mix.m                  updated centres
%     mix.labels             final hard labels
%     mix.D, mix.R           distances and memberships when storePartition
%     opts.Obj_fun           objective after every iteration
%     opts.nObj_fun          final observed-data objective
%     opts.itnum             number of completed iterations
%     opts.time.it           time spent in each iteration
%
%   The block size is the parameter q of Table 1; the blocked variants in
%   Figure 2 use q = 100 (MMPDS-C).
if ~isfield(opts, 'TimeComp'), opts.TimeComp = 1; end
if opts.TimeComp, tt = tic; else, tstart = cputime; end
if isfield(opts,'maxit'), niters = opts.maxit; else, niters = 2000; end
if isfield(opts,'f'), f = opts.f; else, f = 2; end
if f <= 1, error('opts.f must be larger than 1.'); end
membershipPower = 1 / (1 - f);
test = isfield(opts, 'tol');
if isfield(opts, 'RMSE'), opts = rmfield(opts, 'RMSE'); end
if ~isfield(opts, 'ncenters'), error('opts.ncenters must be specified.'); end
if ~isfield(opts, 'disp') || ~isfield(opts.disp, 'it'), opts.disp.it = 0; end
if nargin < 4 || isempty(labels)
    if isfield(opts, 'labels'), labels = opts.labels; else, labels = struct(); end
end

ncenters = double(opts.ncenters);
if ~isfield(opts,'clusterBlockSize') || isempty(opts.clusterBlockSize)
    opts.clusterBlockSize = min(50, ncenters);
end
validateattributes(opts.clusterBlockSize, {'numeric'}, {'scalar','real','finite','positive','integer'}, ...
    mfilename, 'opts.clusterBlockSize');
q = min(double(opts.clusterBlockSize), ncenters);
starts = 1:q:ncenters;
nBlocks = numel(starts);
classBlocks = cell(1, nBlocks);
for b = 1:nBlocks
    classBlocks{b} = starts(b):min(starts(b) + q - 1, ncenters);
end
oneBlock = (nBlocks == 1);
if ~isfield(opts, 'storePartition'), opts.storePartition = true; end
validateattributes(opts.storePartition, {'logical','numeric'}, {'scalar','real'}, ...
    mfilename, 'opts.storePartition');
if opts.storePartition ~= 0 && opts.storePartition ~= 1
    error('opts.storePartition must be true or false.');
end
keep = logical(opts.storePartition);

X_train = data.X_train;
O = data.O;
[d, ndata] = size(X_train);
Id = ones(d, 1);
In = ones(1, ndata);
Ic = ones(ncenters, 1);
lambda = min(0.001, 1/norm(mix.m, 1)^2);
eold = inf;

store = (nargout > 1);
opts.time.it = zeros(1, niters);
opts.time.metric = zeros(1, niters);
if store, opts.Obj_fun = zeros(1, niters); end
if opts.TimeComp, opts.time.preit = toc(tt); else, opts.time.preit = cputime - tstart; end

X2 = Id.' * (X_train.^2);
if isfield(data,'M'), M = data.M; else, M = []; end
calcMetric = store && isfield(labels,'trueLabels') && ~isempty(labels.trueLabels);
if calcMetric, metric = cell(1, niters); end
mix.D = [];
mix.R = [];

for n = 1:niters
    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    opts.itnum = n;
    oldC = mix.m;
    penaltyRow = lambda .* Id';

    for b = 1:nBlocks
        kk = classBlocks{b};
        if oneBlock, Cb = oldC; else, Cb = oldC(:,kk); end
        [Db, C2b] = blockDistance(Cb, X_train, O, X2);
        Wb = distanceWeights(Db, f, membershipPower);
        blockSum = Ic(kk).' * Wb;
        blockPenalty = penaltyRow * C2b;
        if b == 1
            den = blockSum;
            penalty = zeros(1, ncenters, 'like', full(blockPenalty(1)));
        else
            den = den + blockSum;
        end
        penalty(kk) = blockPenalty;

        if keep && ~oneBlock
            if n == 1 && b == 1
                mix.D = zeros(ncenters, ndata, 'like', full(Db(1)));
                mix.R = zeros(ndata, ncenters, 'like', full(Wb(1)));
            end
            mix.D(kk,:) = Db;
            if b < nBlocks
                mix.R(:,kk) = Wb.';
            end
        end
    end
    den = den + eps;

    hasOverflow = false;
    if f < 2
        overflow = isinf(den);
        hasOverflow = any(overflow);
        if hasOverflow
            if oneBlock, cachedD = Db; else, cachedD = mix.D; end
            [offset, scaledDen] = overflowDenominator(oldC, X_train, O, X2, ...
                cachedD, overflow, classBlocks, Ic, membershipPower);
            den(overflow) = scaledDen;
            cachedD = [];
        end
    end

    for b = nBlocks:-1:1
        kk = classBlocks{b};
        if b < nBlocks
            Cb = oldC(:,kk);
            if keep
                Db = mix.D(kk,:);
                Wb = mix.R(:,kk).';
            else
                Db = blockDistance(Cb, X_train, O, X2);
                Wb = distanceWeights(Db, f, membershipPower);
            end
        end
        if hasOverflow
            Wb(:,overflow) = exp(membershipPower .* log(Db(:,overflow) + eps) - offset);
        end
        Rb = (Wb ./ den).';
        mf = Rb.^f;
        blockCE = (Db .* mf.') * In.';
        if b == nBlocks, ceByCluster = zeros(ncenters, 1, 'like', full(blockCE(1))); end
        ceByCluster(kk) = blockCE;

        clusterMass = In * mf;
        if isempty(M)
            Mmf = clusterMass - O * mf;
        else
            Mmf = M * mf;
        end
        nextBlock = (Mmf .* Cb + X_train * mf) ./ (clusterMass + lambda);

        if oneBlock
            mix.m = nextBlock;
            if keep, mix.D = Db; mix.R = Rb; end
        else
            if b == nBlocks
                mix.m = zeros(d, ncenters, 'like', full(nextBlock(1)));
            end
            mix.m(:,kk) = nextBlock;
            if keep, mix.R(:,kk) = Rb; end
        end
    end
    CE = Ic.' * ceByCluster;
    e = CE + penalty * Ic;
    if opts.TimeComp, opts.time.it(n) = toc(tt); else, opts.time.it(n) = cputime - tstart; end

    converged = test && n > 1 && abs(eold - e) / max(abs(eold), eps) < opts.tol;
    lastIter = converged || (n == niters);
    if lastIter
        if keep
            [~, idx] = min(mix.D, [], 1);
        elseif oneBlock
            [~, idx] = min(Db, [], 1);
        else
            [idx, extraTime] = finalBlockLabels(oldC, X_train, O, X2, classBlocks, Db, opts.TimeComp);
            opts.time.it(n) = opts.time.it(n) + extraTime;
        end
        mix.labels = idx(:);
        if calcMetric
            labels.predictedLabels = mix.labels;
            tmet = tic;
            metric{n} = ClusteringMetrics(labels);
            opts.time.metric(n) = toc(tmet);
        end
    end
    if store, opts.Obj_fun(n) = CE; end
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
    if converged, break; end
    eold = e;
end

opts.time.it = opts.time.it(1:opts.itnum);
opts.time.metric = opts.time.metric(1:opts.itnum);
opts.nObj_fun = CE;
opts.M_vals = e;
if store
    opts.Obj_fun = opts.Obj_fun(1:opts.itnum);
    if calcMetric, opts.metric = metric(1:opts.itnum); end
end
end

function [Db, C2b] = blockDistance(Cb, X, O, X2)
C2b = Cb.^2;
Db = max(X2 - 2 * (Cb.' * X) + C2b.' * O, 0);
end

function Wb = distanceWeights(Db, f, membershipPower)
if f == 2
    Wb = 1 ./ (Db + eps);
else
    Wb = (Db + eps).^membershipPower;
end
end

function [offset, scaledDen] = overflowDenominator(C, X, O, X2, cachedD, bad, classBlocks, Ic, power)
if isempty(cachedD)
    X = X(:,bad);
    O = O(:,bad);
    X2 = X2(bad);
end
offset = repmat(log(eps), 1, nnz(bad));
scaledDen = ones(size(offset));
for b = 1:numel(classBlocks)
    kk = classBlocks{b};
    if isempty(cachedD)
        Db = blockDistance(C(:,kk), X, O, X2);
    else
        Db = cachedD(kk,bad);
    end
    logW = power .* log(Db + eps);
    newOffset = max(offset, max(logW, [], 1));
    scaledDen = scaledDen .* exp(offset - newOffset) + Ic(kk).' * exp(logW - newOffset);
    offset = newOffset;
end
end

function [idx, elapsed] = finalBlockLabels(oldC, X, O, X2, classBlocks, firstDb, wallTime)
elapsed = 0;
[best, idx] = min(firstDb, [], 1);
for b = 2:numel(classBlocks)
    kk = classBlocks{b};
    if wallTime, tt = tic; else, tstart = cputime; end
    Db = blockDistance(oldC(:,kk), X, O, X2);
    if wallTime, elapsed = elapsed + toc(tt); else, elapsed = elapsed + (cputime - tstart); end
    [v, localIdx] = min(Db, [], 1);
    take = v < best;
    best(take) = v(take);
    idx(take) = kk(1) - 1 + localIdx(take);
end
end
