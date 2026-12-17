function file = fig_write_json(cfg, name, s)
% FIG_WRITE_JSON  Write the key plotted numbers of a figure/table to <FIG_DIR>/<name>.json
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
file = fullfile(cfg.fig_dir, [name '.json']);
s.generated = datestr(now, 'yyyy-mm-ddTHH:MM:SS');
s.behav_source = cfg.behav_source;
fid = fopen(file, 'w');
fprintf(fid, '%s\n', jsonencode(s, 'PrettyPrint', true));
fclose(fid);
fprintf('wrote %s\n', file);
end
