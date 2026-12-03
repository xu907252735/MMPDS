function demo_table1()
%DEMO_TABLE1  Table 1: peak working memory per MMPDS iteration.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here,'result','table1.mat')); T = S.out;
show_table(T);
end