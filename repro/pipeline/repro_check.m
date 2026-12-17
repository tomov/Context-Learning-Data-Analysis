function T = repro_check(cfg)
% REPRO_CHECK  Compare the numbers written by the figure scripts (FIG_DIR/*.json) with the paper's
% values in expected/expected.tsv and print/write a PASS/FAIL table (FIG_DIR/check_report.tsv).
% expected.tsv columns: key  expected  tol  op  source  note
%   key = <json file>.<field>.<field>... (numeric parts index arrays, 1-based)
%   op  = abs (|obs-exp| <= tol) | le (obs <= expected) | ge (obs >= expected)
%   status KNOWN = outside tolerance, but the note starts with [known]: a documented discrepancy (see README)
E = read_expected(fullfile(cfg.expected_dir, 'expected.tsv'));
cache = containers.Map();
T = E; [T.observed] = deal(NaN); [T.status] = deal('MISSING');
for i = 1:numel(E)
    parts = strsplit(E(i).key, '.');
    f = fullfile(cfg.fig_dir, [parts{1} '.json']);
    if ~isKey(cache, f)
        if exist(f, 'file'); cache(f) = jsondecode(fileread(f)); else; cache(f) = []; end
    end
    v = cache(f);
    try
        for k = 2:numel(parts)
            p = parts{k};
            if all(isstrprop(p, 'digit'))
                n = str2double(p);
                if iscell(v); v = v{n}; else; v = v(n); end
            else
                v = v.(p);
            end
        end
        assert(isnumeric(v) || islogical(v));
        obs = double(v);
    catch
        continue;
    end
    T(i).observed = obs;
    switch E(i).op
        case 'abs'; ok = abs(obs - E(i).expected) <= E(i).tol;
        case 'le';  ok = obs <= E(i).expected + E(i).tol;
        case 'ge';  ok = obs >= E(i).expected - E(i).tol;
    end
    if ok; T(i).status = 'PASS'; else; T(i).status = 'FAIL'; end
    % rows whose note starts with [known] are documented, explained discrepancies (README "Known discrepancies")
    if ~ok && startsWith(E(i).note, '[known]'); T(i).status = 'KNOWN'; end
end
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
fid = fopen(fullfile(cfg.fig_dir, 'check_report.tsv'), 'w');
fprintf(fid, 'status\tkey\texpected\tobserved\ttol\top\tsource\tnote\n');
for i = 1:numel(T)
    fprintf(fid, '%s\t%s\t%g\t%g\t%g\t%s\t%s\t%s\n', T(i).status, T(i).key, T(i).expected, T(i).observed, T(i).tol, T(i).op, T(i).source, T(i).note);
    fprintf('%-8s %-60s exp %-12g obs %-12g (%s %g)\n', T(i).status, T(i).key, T(i).expected, T(i).observed, T(i).op, T(i).tol);
end
fclose(fid);
st = {T.status};
fprintf('\nrepro check: %d PASS, %d KNOWN (documented discrepancies), %d FAIL, %d MISSING (of %d)  -> %s\n', sum(strcmp(st, 'PASS')), ...
    sum(strcmp(st, 'KNOWN')), sum(strcmp(st, 'FAIL')), sum(strcmp(st, 'MISSING')), numel(T), fullfile(cfg.fig_dir, 'check_report.tsv'));
end

function E = read_expected(f)
L = strsplit(fileread(f), {'\r\n', '\n'});
E = struct('key', {}, 'expected', {}, 'tol', {}, 'op', {}, 'source', {}, 'note', {});
for i = 2:numel(L)
    if isempty(strtrim(L{i})) || L{i}(1) == '#'; continue; end
    c = strsplit(L{i}, '\t', 'CollapseDelimiters', false);
    c(end+1:6) = {''};
    E(end+1) = struct('key', c{1}, 'expected', str2double(c{2}), 'tol', str2double(c{3}), 'op', c{4}, ...
        'source', c{5}, 'note', c{6}); %#ok<AGROW>
end
end
