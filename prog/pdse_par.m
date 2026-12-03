function [mix, opts] = pdse_par(mix, data, opts, labels)
%PDSE_PAR  PDS-E with the three outer loops executed in parallel.
%
%   [mix, opts] = pdse_par(mix, data, opts, labels)
%
%   Same iteration as FCM_MISX_SPARSE, but the loops over the cluster blocks
%   and the sample blocks are distributed over a Processes pool with parfor.
%   The pool must be open before the call; start it with
%
%       parpool('Processes', nWorkers)
%
%   when the wall-clock time is to be compared with the serial solver.
%   The numerical result is identical to the serial solver in exact
%   arithmetic; only the running time differs.
%
%   Inputs, options and outputs are those of FCM_MISX_SPARSE.
if ~isfield(opts, 'TimeComp'), opts.TimeComp = 1; end
if opts.TimeComp, tt = tic; else, tstart = cputime; end
if isfield(opts,'maxit'), niters = opts.maxit; else, niters = 2000; end
if isfield(opts,'f'),f = opts.f;else, f = 2;end
if f <= 1,error('opts.f must be larger than 1.');end
membershipPower = 1 / (1 - f);
if isfield(opts,'tol'), test = 1; else, test = 0; end
if isfield(opts, 'RMSE'), opts = rmfield(opts, 'RMSE'); end
if ~isfield(opts, 'ncenters'),error('opts.ncenters must be specified.');end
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
C          = mix.m;
lambda     = min(0.001,1/norm(C, 1)^2);
eold       = inf;
store = (nargout > 1);
opts.time.it     = zeros(1, niters);
opts.time.metric = zeros(1, niters);
if store,opts.Obj_fun = zeros(1, niters);end
if opts.TimeComp,opts.time.preit = toc(tt);else,opts.time.preit = cputime - tstart;end

if ~isfield(opts, 'Loopmethod'), opts.Loopmethod = 'E'; end
if opts.TimeComp, tIndex = tic; else, tIndex = cputime; end

[obsFeature, samplePtr] = observationColumns(O);
[obsSample, featurePtr] = observationColumns(O.');

if opts.TimeComp
    opts.time.preit = opts.time.preit + toc(tIndex);
else
    opts.time.preit = opts.time.preit + (cputime - tIndex);
end

mix.m = [];
mix.D = [];
mix.R = [];
D = zeros(ncenters, ndata);
R = zeros(ndata, ncenters);

calcMetric = 0;
if store && isfield(labels, 'trueLabels') && ~isempty(labels.trueLabels)
    metric = cell(1, niters);
    calcMetric = 1;
end
for n = 1:niters
    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    opts.itnum = n;
    parfor i = 1:ndata
        obs = obsFeature(samplePtr(i):samplePtr(i+1)-1);
        xm_obs = full(X_train(obs,i));
        C_obs = C(obs,:);
        Di = zeros(ncenters, 1);
        for k = 1:ncenters
            diff = xm_obs - C_obs(:,k);
            Di(k) = sum(diff.^2);
        end
        D(:,i) = Di;
    end

    if f == 2
        tmp = 1 ./ (D + eps);
    else
        tmp = (D + eps).^membershipPower;
    end
    den = Ic.' * tmp + eps;
    if f < 2
        overflow = isinf(den);
        if any(overflow)
            logW = membershipPower .* log(D(:,overflow) + eps);
            offset = max(max(logW, [], 1), log(eps));
            scaled = exp(logW - offset);
            tmp(:,overflow) = scaled;
            den(overflow) = Ic.' * scaled + exp(log(eps) - offset);
        end
    end
    mf = zeros(ndata, ncenters);
    parfor j = 1:ndata
        den_j = den(j);
        for s = 1:ncenters
            R(j,s) = tmp(s,j) / den_j;
            mf(j,s) = R(j,s)^f;
        end
    end
    tmp = mf.';
    CE = Ic.' * ((D .* tmp) * In.');
    e  = CE + lambda .* Id' * (C.^2) * Ic;
    if opts.TimeComp,opts.time.it(n) = toc(tt);else,opts.time.it(n) = cputime - tstart;end

    if opts.TimeComp, tt = tic; else, tstart = cputime; end
    parfor t = 1:d
        obs_d = obsSample(featurePtr(t):featurePtr(t+1)-1);
        x_obs = reshape(full(X_train(t,obs_d)), 1, []);
        mf_obs = mf(obs_d,:);
        for r = 1:ncenters
            C(t,r) = (x_obs * mf_obs(:,r)) / (sum(mf_obs(:,r)) + lambda);
        end
    end
    if opts.TimeComp,opts.time.it(n) =opts.time.it(n)+ toc(tt);else,opts.time.it(n) =opts.time.it(n)+ cputime - tstart;end

    converged = test && n > 1 && abs(eold - e) / max(abs(eold), eps) < opts.tol;
    lastIter  = converged || (n == niters);
    if calcMetric && lastIter
        [~, idx] = min(D, [], 1);
        labels.predictedLabels = idx(:);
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

mix.D = D;
mix.R = R;
mix.m = C;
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
