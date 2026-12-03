function build_package()
%BUILD_PACKAGE  result/tables.json -> result/table1.mat ... table6.mat
%
%   The six tables of the paper are stored in tables.json as plain text.
%   This script converts them into MATLAB structures so that every demo_*
%   script can load one small file instead of parsing the JSON itself.
%
%   Table structure
%       T.id      table number
%       T.title   caption
%       T.note    table note (empty when there is none)
%       T.header  1-by-k cell array of column headings
%       T.rows    r-by-k cell array of the printed entries

here = fileparts(mfilename('fullpath'));
jsonfile = fullfile(here, 'result', 'tables.json');
if ~exist(jsonfile, 'file')
    error('missing %s', jsonfile);
end

S = jsondecode(fileread(jsonfile));
T = S.tables;

for i = 1:numel(T)
    one = T(i);
    if ischar(one.rows)
        error('table %d: rows were decoded as a char, check the JSON', one.id);
    end
    % jsondecode returns a cell of row cells for a 2-D cell array
    rows = one.rows;
    if ~iscell(rows{1})
        error('table %d: rows are not a cell of rows', one.id);
    end
    % jsondecode returns a cell of row cells; rebuild an explicit r-by-k cell
    nr  = numel(rows);
    tmp = cell(nr, numel(one.header));
    for i = 1:nr
        r = rows{i};
        if iscell(r), r = r(:)'; end
        tmp(i, :) = r(1:numel(one.header));
    end
    rows = tmp;
    out = struct();
    out.id     = one.id;
    out.title  = one.title;
    out.note   = one.note;
    out.header = one.header(:)';
    out.rows   = rows;
    fname = fullfile(here, 'result', sprintf('table%d.mat', one.id));
    save(fname, 'out');
    fprintf('table %d: %2d rows x %d columns -> %s\n', ...
        one.id, size(rows, 1), numel(out.header), fname);
end
fprintf('done\n');
end
