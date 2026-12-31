function plot_phase_area(t,phase_lower,phase_upper,color)

    N = length(t);
    hold on;
    % Batch the clipped quadrilaterals into one graphics object per axis.
    vertices = zeros(20*(N-1),2);
    count = 0;

    for i = 1:N-1
        ti  = t(i);
        ti1 = t(i+1);

        lp0 = phase_lower(i);  lp1 = phase_lower(i+1);
        up0 = phase_upper(i);  up1 = phase_upper(i+1);

        while up0 < lp0, up0 = up0 + 2*pi; end
        while up0 - lp0 > 2*pi, up0 = up0 - 2*pi; end

        while lp1 < lp0 - pi,   lp1 = lp1 + 2*pi; end
        while lp1 > lp0 + pi,   lp1 = lp1 - 2*pi; end

        while up1 < up0 - pi,   up1 = up1 + 2*pi; end
        while up1 > up0 + pi,   up1 = up1 - 2*pi; end

        while up1 < lp1, up1 = up1 + 2*pi; end
        while up1 - lp1 > 2*pi, up1 = up1 - 2*pi; end

        x_poly = [ti; ti1; ti1; ti];
        y_poly = [lp0; lp1; up1; up0];

        for shift = -2:2
            y_shift = y_poly + shift * 2 * pi;

            if any(y_shift >= -pi & y_shift <= pi) || ...
               (min(y_shift) < -pi && max(y_shift) > pi)

                y_clipped = max(-pi, min(pi, y_shift));

                if max(y_clipped) - min(y_clipped) > 1e-5
                    vertices(count+(1:4),:) = [x_poly,y_clipped];
                    count = count+4;
                end
            end
        end
    end

    if count>0
        patch('Vertices',vertices(1:count,:),'Faces',reshape(1:count,4,[])', ...
            'FaceColor',color,'EdgeColor','none','FaceAlpha',0.3);
    end
    ylim([-pi pi]);
end
