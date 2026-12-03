function NMI = MutualInfo(trueLabels, predLabels)

trueLabels = trueLabels(:);
predLabels = predLabels(:);

if numel(trueLabels) ~= numel(predLabels)
    error('trueLabels and predLabels must have the same length.');
end

N = numel(trueLabels);

if N == 0
    NMI = NaN;
    return;
end

[~, ~, classIdx]   = unique(trueLabels);
[~, ~, clusterIdx] = unique(predLabels);

c = max(classIdx);
M = max(clusterIdx);

G = accumarray([clusterIdx, classIdx], 1, [M, c]);

n_l = sum(G, 2);
n_h = sum(G, 1)';

p_l = n_l / N;
p_l = p_l(p_l > 0);
H_pi = -sum(p_l .* log2(p_l));

p_h = n_h / N;
p_h = p_h(p_h > 0);
H_zeta = -sum(p_h .* log2(p_h));

[l_idx, h_idx, nij] = find(G);

l_idx = l_idx(:);
h_idx = h_idx(:);
nij   = nij(:);

MI = sum((nij / N) .* ...
    log2((nij * N) ./ (n_l(l_idx) .* n_h(h_idx))));

if H_pi + H_zeta == 0
    NMI = 1;
else
    NMI = 2 * MI / (H_pi + H_zeta);
end

NMI = real(NMI);
NMI = max(0, min(1, NMI));

end