function [mix, opts] = fcm_misx_sparse(mix, data, opts, labels)
%FCM_MISX_SPARSE  PDS-E: element-wise partial-distance fuzzy c-means for
%   incomplete data (Algorithm 1 of the paper, element-wise variant).
%
%   [mix, opts] = fcm_misx_sparse(mix, data, opts, labels)
%
%   Each iteration keeps the centres fixed, evaluates the squared partial
%   distances on the observed entries only, updates the memberships with the
%   standard FCM rule and then updates the centres from the observed entries
%   weighted by those memberships.  The objective is evaluated with the
%   centres of the previous iteration, that is L_t = J(R^(t+1), mu^(t)), as in
%   Algorithm 1.  This function is the reference implementation against which
%   the matrix-form solver is compared.
%
%   Inputs
%     mix.m           p-by-c initial cluster centres (required)
%     data.X_train    sparse p-by-n data matrix; missing entries stored as 0
%     data.O          sparse observation mask, 1 for an observed entry
%     data.M          sparse missing-entry mask, 1 for a missing entry
%     labels          struct with the field trueLabels, used for the metrics
%
%   Options
%     opts.ncenters   number of clusters (required)
%     opts.algs       algorithm name (required), e.g. 'ifcmPDS2_E'
%     opts.f          fuzzifier, f > 1 (default 2)
%     opts.maxit      maximum number of iterations (default 2000)
%     opts.tol        relative objective-change tolerance; when omitted the
%                     solver runs for opts.maxit iterations
%     opts.TimeComp   1 for wall-clock timing, 0 for CPU time (default 1)
%     opts.disp.it    positive values print the objective every iteration
%
%   Outputs
%     mix.m           updated centres
%     mix.D           c-by-n squared partial distances
%     mix.R           n-by-c memberships
%     opts.Obj_fun    objective after every iteration (second output only)
%     opts.nObj_fun   final observed-data objective L_t
%     opts.M_vals     final value of the regularised objective
%     opts.itnum      number of completed iterations
%     opts.time.it    time spent in each iteration
%     opts.time.metric  time spent on the clustering metrics
%     opts.metric     clustering metrics of every iteration, when requested
%
%   See also FCM_MISX_SPARSE_MM_VARIANTS, PDSE_PAR, FCM_MISX_SPARSE_BMM.
if ~isfield(opts, 'TimeComp'), opts.TimeComp = 1; end
if opts.TimeComp, tt = tic; else, tstart = cputime; end
if isfield(opts,'maxit'), niters = opts.maxit; else, niters = 2000; end
if isfield(opts,'f'),f = opts.f;else, f = 2;end
if f <= 1,error('opts.f must be larger than 1.');end
membershipPower = 1 / (1 - f);
if isfield(opts,'tol'), test = 1; else, test = 0; end
if isfield(opts, 'RMSE'), opts = rmfield(opts, 'RMSE'); end
if ~isfield(opts, 'ncenters'),error('opts.ncenters must be specified.');end
if ~isfield(opts, 'algs'),error('opts.algs must be specified.');end
if ~isfield(opts, 'disp') || ~isfield(opts.disp, 'it'),opts.disp.it = 0;end
if nargin < 4 || isempty(labels)
    if isfield(opts, 'labels'),labels = opts.labels;else,labels = struct();end
end

ncenters   = opts.ncenters;
X_train    = data.X_train;
O          = data.O;
[d, ndata] = size(X_train);
Id         = ones(d, 1);
In         = ones(1, ndata);
Ic         = ones(ncenters, 1);
lambda     = min(0.001,1/norm(mix.m, 1)^2);
eold       = inf;
store = (nargout > 1);
opts.time.it     = zeros(1, niters);
opts.time.metric = zeros(1, niters);
if store,opts.Obj_fun = zeros(1, niters);end
if opts.TimeComp,opts.time.preit = toc(tt);else,opts.time.preit = cputime - tstart;end

isOCS = strcmp(opts.algs, 'ifcmOCS');
isNPS = strcmp(opts.algs, 'ifcmNPS');
isPDS2 = false;
if isfield(opts, 'A') && strcmp(opts.A, 'ifcmPDS2'),isPDS2 = true;end
if startsWith(opts.algs, 'ifcmPDS2'),isPDS2 = true;end
if ~(isPDS2 || isOCS || isNPS), error('Unknown algorithm: %s', opts.algs);end
if isPDS2
    if ~isfield(opts, 'Loopmethod')
        if endsWith(opts.algs, '_E')
            opts.Loopmethod = 'E';
        elseif endsWith(opts.algs, '_M')
            opts.Loopmethod = 'M';
        elseif endsWith(opts.algs, '_MM')
            opts.Loopmethod = 'MM';
        else
            error('PDS2 must specify opts.Loopmethod.');
        end
    end
    if any(strcmp(opts.Loopmethod, {'M','MM'}))
        X2 = Id.' * (X_train.^2);
    end
    if strcmp(opts.Loopmethod, 'MM')
        if isfield(data, 'M'), M = data.M; else, M = []; end
    end
end

isPDS2E = isPDS2 && strcmp(opts.Loopmethod, 'E');
if isPDS2E
    if opts.TimeComp, tIndex = tic; else, tIndex = cputime; end

    [obsFeature, samplePtr] = observationColumns(O);
    [obsSample, featurePtr] = observationColumns(O.');

    if opts.TimeComp
        opts.time.preit = opts.time.preit + toc(tIndex);
    else
        opts.time.preit = opts.time.preit + (cputime - tIndex);
    end
    mix.D = zeros(ncenters, ndata);
    mix.R = zeros(ndata, ncenters);
end

numMissing = 0;
if isOCS || isNPS
    if ~isfield(data, 'X_imputed') || isempty(data.X_imputed)
        error('OCS/NPS must have data.X_imputed.');
    end
    X_imputed = data.X_imputed;
    if store
        X0 = X_imputed .* O;
        X02 = Id.' * (X0.^2);
    end
    [i_miss, j_miss] = find(data.M);
    i_miss = i_miss(:);
    j_miss = j_miss(:);
    miss_ind = sub2ind(size(X_train), i_miss, j_miss);
    numMissing = numel(miss_ind);
    if isOCS && numMissing > 0
        missBlockSize = max(1, floor(2^20 / ncenters));
        bufferSparseUpdates = issparse(X_imputed) && numMissing > missBlockSize;
    end
end

calcMetric = 0;
if store && isfield(labels, 'trueLabels') && ~isempty(labels.trueLabels)
    metric = cell(1, niters);
    calcMetric = 1;
end
for n = 1:niters
    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    opts.itnum = n;
    if isPDS2
        switch opts.Loopmethod
            case 'E'
                for i=1:ndata
                    obs = obsFeature(samplePtr(i):samplePtr(i+1)-1);
                    xm_obs=full(X_train(obs,i));
                    C_obs = mix.m(obs,:);
                    Di = zeros(ncenters, 1);
                    for k = 1:ncenters
                        diff=xm_obs-C_obs(:,k);
                        Di(k)=sum(diff.^2);
                    end
                    mix.D(:,i) = Di;
                end
            case {'M','MM'}
                mix.D = max(X2 - 2 * (mix.m.' * X_train) + (mix.m.^2).' * O, 0);
        end
    elseif isOCS || isNPS
        mix.D = max(Id.' * (X_imputed.^2) - 2 * (mix.m.' * X_imputed) ...
            + (mix.m.^2).' * Id, 0);
    end

    if f == 2
        tmp = 1 ./ (mix.D + eps);
    else
        tmp = (mix.D + eps).^membershipPower;
    end
    den = Ic.' * tmp + eps;
    if f < 2
        overflow = isinf(den);
        if any(overflow)
            logW = membershipPower .* log(mix.D(:,overflow) + eps);
            offset = max(max(logW, [], 1), log(eps));
            scaled = exp(logW - offset);
            tmp(:,overflow) = scaled;
            den(overflow) = Ic.' * scaled + exp(log(eps) - offset);
        end
    end
    if isPDS2E
        mf = zeros(ndata, ncenters);
        for j = 1:ndata
            den_j = den(j);
            for s = 1:ncenters
                mix.R(j,s) = tmp(s,j) / den_j;
                mf(j,s) = mix.R(j,s)^f;
            end
        end
    else
        mix.R = (tmp ./ den).';
        mf = mix.R.^f;
    end
    tmp = mf.';
    CE = Ic.' * ((mix.D .* tmp) * In.');
    e  = CE + lambda .* Id' * (mix.m.^2) * Ic;
    if opts.TimeComp,opts.time.it(n) = toc(tt);else,opts.time.it(n) = cputime - tstart;end
    if store && (isOCS || isNPS)
        D_obs = max(X02 - 2 * (mix.m.' * X0) + (mix.m.^2).' * O, 0);
        CE = Ic.' * ((D_obs .* tmp) * In.');
    end

    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    if isPDS2
        switch opts.Loopmethod
            case 'E'
                for t = 1:d
                    obs_d = obsSample(featurePtr(t):featurePtr(t+1)-1);
                    x_obs = reshape(full(X_train(t,obs_d)), 1, []);
                    mf_obs = mf(obs_d,:);
                    for r = 1:ncenters
                        mix.m(t,r) = (x_obs * mf_obs(:,r)) / (sum(mf_obs(:,r)) + lambda);
                    end
                end
            case 'M'
                mix.m = (X_train * mf) ./ (O * mf + lambda);

            case 'MM'
                clusterMass = In * mf;
                if isempty(M)
                    Mmf = clusterMass - O * mf;
                else
                    Mmf = M * mf;
                end
                mix.m = (Mmf .* mix.m + X_train * mf) ./ ...
                    (clusterMass + lambda);
        end
    elseif isOCS || isNPS
        mix.m = (X_imputed * mf) ./ (In * mf + lambda);
    end
    if opts.TimeComp,opts.time.it(n) =opts.time.it(n)+ toc(tt);else,opts.time.it(n) =opts.time.it(n)+ cputime - tstart;end

    converged = test && n > 1 && abs(eold - e) / max(abs(eold), eps) < opts.tol;
    lastIter  = converged || (n == niters);
    if (isNPS && numMissing > 0) || (calcMetric && lastIter)
        [~, idx] = min(mix.D, [], 1);
        idx = idx(:);
    end

    if numMissing > 0
        if opts.TimeComp, tt = tic; else, tstart = cputime; end
        if isNPS
            centerIdx = reshape(idx(j_miss), [], 1);
            X_imputed(miss_ind) = mix.m(sub2ind(size(mix.m), i_miss, centerIdx));
        else
            den_sample = mf * Ic + eps;
            if bufferSparseUpdates && n == 1
                X_pred_miss = zeros(numMissing, 1, 'like', full(X_imputed(1)));
            end
            for first = 1:missBlockSize:numMissing
                block = first:min(first + missBlockSize - 1, numMissing);
                cols = j_miss(block);
                values = sum(mix.m(i_miss(block),:) .* mf(cols,:), 2) ./ ...
                    reshape(den_sample(cols), [], 1);
                if bufferSparseUpdates
                    X_pred_miss(block) = values;
                else
                    X_imputed(miss_ind(block)) = values;
                end
            end
            if bufferSparseUpdates
                X_imputed(miss_ind) = X_pred_miss;
            end
        end
        if opts.TimeComp
            opts.time.it(n) = opts.time.it(n) + toc(tt);
        else
            opts.time.it(n) = opts.time.it(n) + (cputime - tstart);
        end
    end

    if calcMetric && lastIter
        labels.predictedLabels = idx;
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
    if calcMetric,opts.metric = metric(1:opts.itnum);end
end

end

function [rowIdx, colPtr] = observationColumns(mask)
[rowIdx, colIdx] = find(mask);
if size(mask, 1) <= double(intmax('uint32'))
    rowIdx = uint32(rowIdx(:));
else
    rowIdx = rowIdx(:);
end
counts = accumarray(colIdx(:), 1, [size(mask, 2), 1]);
colPtr = [1; 1 + cumsum(counts)];
end
