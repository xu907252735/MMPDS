function demo_table2()
%DEMO_TABLE2  Table 2: the data sets used in the experiments.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table2.mat')); T = S.out;
show_table(T);
end