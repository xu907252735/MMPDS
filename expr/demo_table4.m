function demo_table4()
%DEMO_TABLE4  Table 4: Pendigits with c = 10 and c = 15 clusters.
%   Label agreement is ACC for c = 10 and purity for c = 15.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table4.mat')); T = S.out;
show_table(T, [1 2]);
end