function ax = label_oscillator_traces(fig,row_labels,time_limits,time_label,heading)
% Label oscillator panels from top to bottom and share the time axis.
    set(fig,'Color','w','Position',[60 50 1050 850]);
    ax = findall(fig,'Type','axes');
    height = arrayfun(@(a) a.Position(2),ax);
    [~,order] = sort(height,'descend');
    ax = ax(order);
    for k=1:numel(ax)
        ylabel(ax(k),row_labels(k),'Rotation',0, ...
            'HorizontalAlignment','right','VerticalAlignment','middle');
        ax(k).FontSize = 9;
        ax(k).Box = 'off';
        ax(k).TickDir = 'out';
        if k<numel(ax)
            ax(k).XTickLabel = [];
        end
    end
    linkaxes(ax,'x');
    xlim(ax(1),time_limits);
    xlabel(ax(end),time_label);
    sgtitle(fig,heading);
end
