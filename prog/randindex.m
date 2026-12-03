function [RI, ARI] = randindex(labels1, labels2)
%RANDINDEX  Rand index (RI) and adjusted Rand index (ARI).
%
%   [RI, ARI] = randindex(labels1, labels2)
%
%   Both indices are computed from the contingency table in O(N), which is
%   what makes the per-iteration evaluation of the clustering metrics cheap
%   in the experiments of the paper:
%
%       RI  = (TP + TN) / C(N,2)
%       ARI = (TP - r*c/C(N,2)) / (0.5*(r+c) - r*c/C(N,2))
%
%   with r = sum_i C(a_i,2), c = sum_j C(b_j,2) and TP = sum_ij C(n_ij,2).

labels1 = labels1(:);
labels2 = labels2(:);
N = numel(labels1);

if numel(labels2) ~= N
    error('labels1 and labels2 must have the same number of elements.');
end

if N < 2
    RI  = 1;
    ARI = 1;
    return;
end

% contingency table: rows are the values of labels1, columns those of labels2
[~, ~, i1] = unique(labels1);
[~, ~, i2] = unique(labels2);
C = accumarray([i1, i2], 1, [max(i1), max(i2)]);

choose2 = @(v) sum(v(:) .* (v(:) - 1)) / 2;

nPairs   = N * (N - 1) / 2;
TP       = choose2(C);                % pairs that agree in both partitions
rowPairs = choose2(sum(C, 2));        % pairs in the same group of labels1
colPairs = choose2(sum(C, 1));        % pairs in the same group of labels2

FN = rowPairs - TP;
FP = colPairs - TP;
TN = nPairs - TP - FN - FP;

RI = (TP + TN) / nPairs;

expected = rowPairs * colPairs / nPairs;
den      = 0.5 * (rowPairs + colPairs) - expected;

if den == 0
    % a single group in both partitions: ARI is 1 when they agree, 0 otherwise
    if TP == rowPairs && TP == colPairs
        ARI = 1;
    else
        ARI = 0;
    end
else
    ARI = (TP - expected) / den;
end

end
