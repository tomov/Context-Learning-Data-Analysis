function P = fig_extract_axes(f)
% FIG_EXTRACT_AXES  Pull the plotted numbers out of a figure (lines, bars, errorbars, scatter),
% so figure scripts that call the original show_figure.m can report what was drawn.
ax = findobj(f, 'Type', 'axes');
ax = flipud(ax(:));   % creation order
P = struct('title', {}, 'xlabel', {}, 'ylabel', {}, 'objects', {});
for i = 1:numel(ax)
    a = ax(i);
    if strcmp(get(a, 'Visible'), 'off') && isempty(get(a, 'Children')); continue; end
    p.title = get(get(a, 'Title'), 'String');
    p.xlabel = get(get(a, 'XLabel'), 'String');
    p.ylabel = get(get(a, 'YLabel'), 'String');
    p.objects = {};
    ch = flipud(get(a, 'Children'));
    for j = 1:numel(ch)
        c = ch(j); o = struct('type', get(c, 'Type'));
        switch o.type
            case {'line', 'scatter'}
                o.x = get(c, 'XData'); o.y = get(c, 'YData');
            case 'bar'
                o.x = get(c, 'XData') + get(c, 'XOffset'); o.y = get(c, 'YData');
            case 'errorbar'
                o.x = get(c, 'XData'); o.y = get(c, 'YData'); o.err = get(c, 'YPositiveDelta');
            otherwise
                continue;
        end
        p.objects{end+1} = o;
    end
    P(end+1) = p; %#ok<AGROW>
end
end
