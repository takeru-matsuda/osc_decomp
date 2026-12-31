function result = make_readme_figure(out_file)
%MAKE_README_FIGURE Regenerate the OSC-DECOMP example in the README.
% From the repository root in MATLAB:
%   addpath('docs')
%   result = make_readme_figure();
% The default output is docs/decomposition.svg. Pass a filename to save
% a separate copy. The function preserves the caller's random stream.
    here = fileparts(mfilename('fullpath'));
    if nargin == 0
        out_file = fullfile(here,'decomposition.svg');
    end
    old_path = path;
    restore_path = onCleanup(@() path(old_path));
    addpath(fileparts(here),'-begin');

    % Fit all four seconds over the full frequency range. The three
    % simulated frequencies are never supplied to the estimator.
    [y,fs,truth] = simulate_series();
    args = {};
    if exist('OCTAVE_VERSION','builtin')
        args = {'Solver','fminunc'};
    end
    K_max = 5;
    [param,AIC,state] = osc_decomp(y,fs,K_max,args{:});
    [~,K] = min(AIC);
    f = param(K).f;
    components = state(K).mean(1:2:end,:);
    fprintf('AIC for 1 to 5 oscillators:');
    fprintf(' %.3f',AIC);
    fprintf('\nSelected K = %d. Estimated frequencies (Hz):',K);
    fprintf(' %.3f',f);
    fprintf('\n');

    % Check the selected fit before replacing an existing three-panel figure.
    assert(all(isfinite(AIC)) && K==3, ...
        'Expected three components for this layout. Check the fit before exporting.');
    assert(all(isfinite(components(:))) && all(isfinite(f)), ...
        'Nonfinite estimates. Check the fit before exporting.');
    show = 1:(fs/2+1);
    draw_svg(out_file,y(show),components(:,show),f);
    result = struct('fs',fs,'y',y,'truth',truth,'param',param,'AIC',AIC, ...
        'K',K,'f',f,'components',components,'show',show);
end

function [y,fs,truth] = simulate_series()
% Three independent stochastic oscillators, as in examples/twin_uni.m.
% Higher sampling rate for a legible half-second segment.
    fs = 500;
    n = 4*fs;
    f = [20 50 75];
    a = [0.992 0.990 0.987];
    scale = [0.82 0.65 0.48];
    z = normal_draws(7,n);
    truth = zeros(3,n);
    for k = 1:3
        omega = 2*pi*f(k)/fs;
        rotation = [cos(omega) -sin(omega); sin(omega) cos(omega)];
        pair = 2*k-1:2*k;
        x = z(pair,1);
        truth(k,1) = scale(k)*x(1);
        for j = 2:n
            x = a(k)*rotation*x + sqrt(1-a(k)^2)*z(pair,j);
            truth(k,j) = scale(k)*x(1);
        end
    end
    y = sum(truth,1) + 0.32*z(7,:);
    y = y - mean(y);
end

function z = normal_draws(m,n)
% Fixed Park-Miller stream and Box-Muller transform, independent of the
% host's random generator and its current state.
    seed = 2022;
    u = zeros(2,m*n/2);
    for j = 1:numel(u)
        seed = mod(16807*seed,2147483647);
        u(j) = seed/2147483647;
    end
    radius = sqrt(-2*log(u(1,:)));
    angle = 2*pi*u(2,:);
    z = reshape([radius.*cos(angle); radius.*sin(angle)],m,n);
end

function draw_svg(out_file,y,w,f)
% Write static vector paths so the figure needs no graphics toolkit.
    assert(max(abs(y))<3.5 && max(abs(w(:)))<2, ...
        'Adjust the axis limits before exporting.');
    fid = fopen(out_file,'wt');
    assert(fid>=0,'Cannot open the output file.');
    close_file = onCleanup(@() fclose(fid));
    fprintf(fid,'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="444" viewBox="0 0 1120 444" role="img">\n');
    fprintf(fid,'<title>Oscillator decomposition of a simulated time series</title>\n');
    fprintf(fid,['<desc>First half-second of a four-second observation and its three ' ...
        'smoothed components. Estimated center frequencies: %.1f, %.1f and %.1f Hz.</desc>\n'],f);
    fprintf(fid,'<rect width="1120" height="444" fill="white"/>\n');
    fprintf(fid,'<g font-family="Arial, Helvetica, sans-serif" fill="#43566B" font-size="16" text-anchor="middle">\n');
    ink = '#142F50';
    colors = {'#1263C2','#008370','#A04B9C'};
    left = 42;
    right = 578;
    width = 435;
    label(left+width/2,30,'Observed time series',ink,23);
    label(right+width/2,30,'Estimated components',ink,23);
    panel(left,52,320,3.5,-3:3,y,ink);
    fprintf(fid,'<path fill="#D95031" d="M493 207 h33 v-10 l20 15 -20 15 v-10 h-33 Z"/>\n');
    for k = 1:3
        top = 52+(k-1)*116;
        panel(right,top,88,2,[-2 0 2],w(k,:),colors{k});
        label(1066,top+50,sprintf('%.1f Hz',f(k)),colors{k},19);
    end
    for start = [left right]
        for j = 0:5
            fprintf(fid,'<text x="%d" y="397">%.1f</text>\n',start+j*width/5,j/10);
        end
        fprintf(fid,'<text x="%.1f" y="428" font-size="18">Time (s)</text>\n',start+width/2);
    end
    fprintf(fid,'</g>\n</svg>\n');

    function label(x,ypos,str,color,size_px)
        fprintf(fid,['<text x="%.1f" y="%d" font-size="%d" font-weight="bold" ' ...
            'fill="%s">%s</text>\n'],x,ypos,size_px,color,str);
    end

    function panel(x0,y0,h,limit,ticks,values,color)
        mid = y0+h/2;
        unit = h/(2*limit);
        for jx = 0:5
            fprintf(fid,'<path d="M%d %d v%d" stroke="#DFE7EE"/>\n',x0+jx*width/5,y0,h);
        end
        for tick = ticks
            ypos = mid-tick*unit;
            stroke = '#DFE7EE';
            if tick==0, stroke = '#A2B5C6'; end
            fprintf(fid,'<path d="M%d %.2f h%d" stroke="%s"/>\n',x0,ypos,width,stroke);
            fprintf(fid,'<text text-anchor="end" x="%d" y="%.2f">%d</text>\n',x0-9,ypos+5,tick);
        end
        xy = [x0+linspace(0,width,numel(values)); mid-unit*values];
        fprintf(fid,['<polyline fill="none" stroke="%s" stroke-width="2.35" ' ...
            'stroke-linejoin="round" stroke-linecap="round" points="'],color);
        fprintf(fid,'%.2f,%.2f ',xy);
        fprintf(fid,'"/>\n');
    end
end
