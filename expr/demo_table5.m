function demo_table5()
%DEMO_TABLE5  Table 5: observed error and wall-clock time on SVHN, c = 10.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table5.mat')); T = S.out;
show_table(T, [1]);
end