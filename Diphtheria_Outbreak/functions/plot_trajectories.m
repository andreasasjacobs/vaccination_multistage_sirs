function [] = plot_trajectories(v_intervals, p_opt, x_0_opt, t_data) 
%---
for n = 1:2
    x_0 = x_0_opt{n};
    p = p_opt{n};
    v_min = v_intervals(n,1);
    v_max = v_intervals(n,2);
    figure;
    plot_trajectories_n(v_min, v_max, p, x_0, t_data{n});    
end
%---
end
%==========================================================================
function [] = plot_trajectories_n(v_min, v_max, p, x_0, t_data)
%---
my_col = {[0.000 0.447 0.698], ...   % blue
          [0.902 0.369 0.000], ...   % vermilion
          [0.000 0.620 0.451], ...   % green
          [0.800 0.475 0.655], ...   % purple
          [0.929 0.694 0.125]};      % golden yellow
%---
v = v_min:(v_max-v_min)/4:v_max;
%---
for i = 1:numel(v)
    %---
    v_i = v(i);
    %---
    I_vi = model_integration(p, v_i, x_0, t_data);
    %---
    plot(t_data, 100*I_vi, 'color', my_col{i}, 'LineStyle', '-', 'LineWidth', 3);
    %---
    hold on;
    %---
end
%---
hold off;
%---
legend_str = arrayfun(@(x) sprintf('$v=%.3g$', x), v, 'UniformOutput', false);
legend(legend_str, 'Interpreter', 'latex', 'FontSize', 25, 'Location', 'northeast');
%---
xlabel('Year', 'Interpreter', 'latex', 'FontSize', 16);
ylabel({'Diphtheria prevalence', '($100I/N\,\,\%$)'}, 'Interpreter', 'latex', 'FontSize', 16);
%---
xticks(0:10:t_data(end));
xticklabels(2000:10:2000+t_data(end));
xtickangle(45);
%---
set(gca, 'FontSize', 30);
%---
end
%==========================================================================
