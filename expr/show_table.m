function show_table(T, repeatCols)
%SHOW_TABLE  Print a table structure built by build_package.
%
%   show_table(T)            prints every entry of every row
%   show_table(T, cols)      blanks repeated values in the given columns,
%                            the way multirow cells are printed in the paper

if nargin < 2 || isempty(repeatCols), repeatCols = []; end

ncol = numel(T.header);
rows = T.rows;
if size(rows, 2) ~= ncol
    nr  = numel(rows);
    tmp = cell(nr, ncol);
    for i = 1:nr
        r = rows{i};
        if iscell(r), r = r(:)'; end
        tmp(i, :) = r(1:ncol);
    end
    rows = tmp;
end
nrow = size(rows, 1);

% ---- blank repeats (multirow style) ----
orig = rows;                       % compare against the unmodified labels
for j = repeatCols(:)'
    for i = 2:nrow
        if strcmp(orig{i,j}, orig{i-1,j})
            rows{i,j} = '';
        end
    end
end

% ---- column widths ----
w = zeros(1, ncol);
for j = 1:ncol
    w(j) = numel(T.header{j});
end
for i = 1:nrow
    for j = 1:ncol
        w(j) = max(w(j), numel(rows{i,j}));
    end
end

% ---- caption ----
fprintf('\n%s\n', T.title);
if ~isempty(T.note)
    fprintf('%s\n', T.note);
end
fprintf('\n');

% ---- header ----
line = '';
for j = 1:ncol
    line = [line, pad(T.header{j}, w(j)), '  '];
end
fprintf('%s\n', deblank(line));
fprintf('%s\n', repmat('-', 1, numel(deblank(line))));

% ---- rows ----
for i = 1:nrow
    line = '';
    for j = 1:ncol
        line = [line, pad(rows{i,j}, w(j)), '  '];
    end
    fprintf('%s\n', deblank(line));
end
fprintf('\n');
end

function s = pad(s, w)
s = char(s);
if numel(s) < w
    s = [s, repmat(' ', 1, w - numel(s))];
end
end
