function files = fig_save(f, cfg, name)
% FIG_SAVE  Save figure f as <FIG_DIR>/<name>.png and .pdf (headless-safe).
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
if ~isequal(get(f, 'UserData'), 'keep_background'); set(f, 'Color', 'w'); end  % brain renders stay black like bspmview
set(f, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
files = {fullfile(cfg.fig_dir, [name '.png']), fullfile(cfg.fig_dir, [name '.pdf'])};
print(f, files{1}, '-dpng', '-r200');
set(f, 'PaperUnits', 'points');
pos = get(f, 'Position');
set(f, 'PaperSize', pos(3:4), 'PaperPosition', [0 0 pos(3:4)]);
print(f, files{2}, '-dpdf', '-painters');
fprintf('saved %s\n', strjoin(files, ', '));
end
