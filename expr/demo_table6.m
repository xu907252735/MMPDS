function demo_table6()
%DEMO_TABLE6  Table 6: per-iteration timing on SVHN versus the number of
%   clusters, with the PDS-E/MMPDS speed-up of the paper.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table6.mat')); T = S.out;
show_table(T, [1]);
end