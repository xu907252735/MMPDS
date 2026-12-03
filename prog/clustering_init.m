function [data,mix,opts] = clustering_init(data,opts,transpose)
%CLUSTERING_INIT  Initial centres for the incomplete-data solvers.
%
%   [data, mix, opts] = clustering_init(data, opts, transpose)
%
%   Builds the mean-imputed working copy data.X_imputed and selects the
%   initial centres either uniformly at random or with WKPP.
%
%   Inputs
%     data.X_train  data matrix, p-by-n when transpose is true
%     data.O        observation mask
%     data.M        missing-entry mask
%     opts.ncenters number of centres (required)
%     opts.ini      'random' (default) or 'wkmpp_Xm'
%     opts.seed     seed of the random stream (default 1)
%     opts.ZeroIni  1 to use the raw matrix instead of the imputed one
%     transpose     true for p-by-n input (default), false for n-by-p
%
%   Outputs
%     data.X_imputed  working copy with the missing entries replaced by the
%                     observed feature means
%     mix.m           p-by-c initial centres (c-by-p when transpose is false)
%     opts.time.ini   time spent in the initialisation
%
%   See also WKPP_XM.
if nargin < 2 || isempty(opts),opts = struct();end
if nargin < 3 || isempty(transpose),transpose = true;end
if ~isfield(opts,'TimeComp'),opts.TimeComp = 1;end
if ~isfield(opts,'ini'),opts.ini = 'random';end
if ~isfield(opts,'seed'),opts.seed = 1;end
if ~isfield(opts,'ZeroIni'),opts.ZeroIni = 0;end
if opts.TimeComp,tt = tic;else,tstart = cputime;end
X0    = data.X_train;
ncens = opts.ncenters;
if transpose
    [d,N] = size(X0);
    if opts.ZeroIni
        X1 = X0;
    else
        O     = data.O;
        M     = data.M;
        if issparse(X0)
            cnt = full(sum(O,2));
            mu = full(sum(X0,2)) ./ max(cnt,1);
            mu(cnt == 0) = 0;
            X1 = X0 + spdiags(mu,0,d,d) * M;
        else
            mu = mean(X0,2,'omitnan');
            mu(isnan(mu)) = 0;
            X1 = fillmissing(X0','constant',mu')';
        end
    end
    data.X_imputed = X1;
    switch char(opts.ini)
        case 'random'
            rng(opts.seed,'twister');
            id = randperm(N,ncens);
            mix.m = X1(:,id);
        case 'wkmpp_Xm'
            mix.m = wkmpp_Xm(data,opts);
        otherwise
            error('Unknown initialisation method: %s', char(opts.ini));
    end

else
    [N,d] = size(X0);
    if opts.ZeroIni
        X1 = X0;
    else
        M     = data.M;
        if isfield(data,'O'),O = data.O;else,O = ~isnan(X0);end
        if issparse(X0)
            cnt = full(sum(O,1));
            mu = full(sum(X0,1)) ./ max(cnt,1);
            mu(cnt == 0) = 0;
            X1 = X0 + M * spdiags(mu(:),0,d,d);
        else
            mu = mean(X0,1,'omitnan');
            mu(isnan(mu)) = 0;
            X1 = fillmissing(X0,'constant',mu);
        end
    end
    data.X_imputed = X1;
    switch char(opts.ini)
        case 'random'
            rng(opts.seed,'twister');
            id = randperm(N,ncens);
            mix.m = X1(id,:);
        case 'wkmpp_Xm'
            data2 = data;
            data2.X_imputed = X1';
            data2.O = O';
            m = wkmpp_Xm(data2,opts);
            mix.m = m';
            clear data2 m
        otherwise
            error('Unknown initialisation method: %s', char(opts.ini));
    end
end
if opts.TimeComp,opts.time.ini = toc(tt);else,opts.time.ini = cputime - tstart;end
clear X1
end
