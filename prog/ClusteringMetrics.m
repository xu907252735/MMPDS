function metrics = ClusteringMetrics(label)
    %CLUSTERINGMETRICS  Clustering indices against the reference labels.
    %
    %   metrics = ClusteringMetrics(label)
    %
    %   label.predictedLabels  cluster labels returned by a solver
    %   label.trueLabels       reference labels, used for evaluation only
    %
    %   Output fields: ACC, NMI, F1, Purity, RI and ARI.  ACC and purity are
    %   computed after the optimal label matching, so that the arbitrary
    %   numbering of the clusters does not matter.

    pred       = label.predictedLabels(:);
    trueLabels = label.trueLabels(:);

    metrics.ACC    = NaN;
    metrics.NMI    = NaN;
    metrics.F1     = NaN;
    metrics.RI     = NaN;
    metrics.ARI    = NaN;
    metrics.Purity = NaN;

    if numel(trueLabels) == numel(pred)
        metrics.Purity = purFuc(trueLabels, pred);
        if numel(unique(trueLabels)) >= numel(unique(pred))
            aligned = bestMap(trueLabels, pred);
            aligned = aligned(:);
            metrics.ACC = mean(trueLabels == aligned);
        end
        metrics.NMI = MutualInfo(trueLabels, pred);
        [metrics.RI, metrics.ARI] = randindex(trueLabels, pred);
        metrics.F1 = Fmeasure(trueLabels', pred');
    else
        % warning('Mismatch in sample size!');
        metrics.ACC    = NaN;
        metrics.NMI    = NaN;
        metrics.F1     = NaN;
        metrics.RI     = NaN;
        metrics.ARI    = NaN;
        metrics.Purity = NaN;
    end
end