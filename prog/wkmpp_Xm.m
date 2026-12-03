function C = wkmpp_Xm(data,opts)
%WKPP_XM  Weighted k-means++ centre selection for incomplete data.
%
%   C = wkmpp_Xm(data, opts)
%
%   Picks the first centre uniformly at random and each further centre with
%   probability proportional to its distance to the closest centre already
%   chosen.  Each distance is evaluated on the features that are observed in
%   both the candidate and the previously selected centre, so that missing
%   entries never enter the sampling probabilities.
%
%   Inputs
%     data.X_imputed  p-by-n mean-imputed data matrix; the candidate centres
%                     are columns of this matrix
%     data.O          p-by-n observation mask
%     opts.ncenters   number of centres (required)
%     opts.seed       seed of the random stream (default 1)
%
%   Output
%     C               p-by-c selected centres
%
%   Reference: Lithio and Maitra (2018); used for the last five of the ten
%   initialisations in Tables 3 and 4 of the paper.
    if ~isfield(opts,'seed'),opts.seed=1; end
    rng(opts.seed);
    X=data.X_imputed;
    O=data.O;
    [d,~]=size(X);
    k=opts.ncenters;
    S=RandStream.getGlobalStream;

    index=zeros(1,k);
    [C(:,1),index(1)]=datasample(S,X,1,2);

    for ii=2:k
        ON=O.*O(:,index(ii-1));
        SUMON=sum(ON,1)'+realmin;
        X_masked=X.*ON;
        Dist=((X_masked.^2)'*ones(d,1)- (2*X_masked)'*C(:,ii-1)+ ON'*C(:,ii-1).^2)./SUMON';
        Dist(SUMON==realmin)=Inf;
        minDist=min(Dist,[],2);
        denominator=sum(minDist);
        if denominator==0||isinf(denominator)||isnan(denominator)
            C(:,ii:k)=datasample(S,X,k-ii+1,2,'Replace',false);
            break;
        end
        sampleProbability=minDist/denominator;
        sampleProbability(sampleProbability<=0)=eps;
        [C(:,ii),index(ii)]=datasample(S,X,1,2,'Replace',false,'Weights',sampleProbability);
    end
end
