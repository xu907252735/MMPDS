function demo_table3()
%DEMO_TABLE3  Table 3: clustering results on the five benchmark datasets.
%   ACC and CE are mean $\pm$ standard deviation, CE is scaled by 100, and the
%   two times in the PDS-E/MMPDS column are the PDS-E and MMPDS run times.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table3.mat')); T = S.out;
show_table(T, [1 2]);      % blank repeated dataset and missing-rate labels
end