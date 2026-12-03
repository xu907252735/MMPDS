% Partial-Distance Fuzzy c-Means for Incomplete Data: A Majorization-Minimization
% Algorithm with Matrix Updates.
% Version 1.0 (R2024)
%
% The observation pattern is recorded by the mask O (one for an observed
% entry).  The methods proposed in the paper are PDS-E (element-wise
% partial-distance updates) and MMPDS (matrix-form majorization-minimization),
% together with the cluster-block implementation BMMPDS.

% In the /expr directory:
% Reproduce the results reported in the paper:
%   demo_table1            - peak working memory per MMPDS iteration,
%                            Table 1.
%   demo_table2            - the data sets used in the experiments, Table 2.
%   demo_table3            - clustering results on the five benchmark data
%                            sets at 25%, 50% and 75% missing, Table 3.
%   demo_table4            - clustering results on Pendigits with c = 10 and
%                            c = 15, Table 4.
%   demo_table5            - observed error and wall-clock time on SVHN with
%                            ten clusters, Table 5.
%   demo_table6            - per-iteration timing on SVHN versus the number
%                            of clusters, Table 6.
%   demo_fig1              - scaling with sample size (SVHN_a) and feature
%                            dimension (ORL_a) at 25% missing, Figure 1.
%   demo_fig2              - iteration time and estimated working-array
%                            storage on Covtype and SVHN_a, Figure 2.
%   demo_seeds             - PDS-E and MMPDS on the Seeds data at 25%, 50%
%                            and 75% missing, following the protocol of
%                            Tables 3 and 4.

%   demo_all               - runs all of the above in turn.
%
% Build the result files:
%   build_package          - result/tables.json -> result/table1.mat ...
%                            result/table6.mat.
%
% In the /prog directory:
%   fcm_misx_sparse             - PDS-E, element-wise partial-distance solver.
%   pdse_par                    - PDS-E_par, the parallel element-wise solver.
%   fcm_misx_sparse_MM_variants - MMPDS (opts.MMvariant = 'MM') and its
%                                 sample-block, cluster-block, sparse and
%                                 weighted variants.
%   fcm_misx_sparse_BMM         - BMMPDS (MMPDS-C), cluster-block solver.
%   clustering_init             - initialisation (random or WKPP).
%   wkmpp_Xm                    - overlap-based centre selection (WKPP).
%
% Basic functions:
%   ClusteringMetrics           - ACC, NMI, F1, Purity, RI and ARI.
%   bestMap, purFuc             - label matching used by ClusteringMetrics.
%   hungarian                   - assignment solver.
%   MutualInfo, randindex       - information-theoretic indices.
