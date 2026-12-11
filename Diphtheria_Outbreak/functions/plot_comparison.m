function [] = plot_comparison (t_data, Diphteria, p, x_0, v)
%---
t_data_1 = t_data{1};
t_data_2 = t_data{2};
%---
c_data = [0.20 0.20 0.20];           % charcoal   – reported cases (markers)
c_link = [0.70 0.70 0.70];           % light gray – line joining the data
my_col = {[0.000 0.447 0.698], ...   % blue       – n = 1
          [0.933 0.400 0.400]};
%---
my_line = {'-','--'};
%---
%---
figure;
%---
plot(t_data_1, 100*Diphteria, '-o', 'Color', c_link, 'LineWidth', 2, ...
     'MarkerSize', 10, 'MarkerFaceColor', c_data, 'MarkerEdgeColor', 'w');
%--- 
hold on;
%---
for n = 1:2
    %---
    I_v_n = model_integration(p{n}, v, x_0{n}, t_data_1);
    %---
    plot(t_data_1, 100*I_v_n, 'color', my_col{n}, 'LineStyle', my_line{n}, 'LineWidth', 3);
    %---
    hold on;
    %---
end
%---
hold off
%---
xticks(0:4:t_data_1(end));
xticklabels(2000:4:2000+t_data_1(end));
xtickangle(45);
%---
legend_str = {'Reported cases', 'Predicted cases$(n=1)$', 'Predicted cases$(n=2)$'};
legend(legend_str, 'Interpreter', 'latex', 'FontSize', 25, 'Location', 'northeast');
%---
xlabel('Year', 'Interpreter', 'latex', 'FontSize', 16);
ylabel({'Diphtheria prevalence', '($100I/N\,\,\%$)'}, 'Interpreter', 'latex', 'FontSize', 16);
%---
set(gca, 'FontSize', 30);
%---
%---
figure;
%---
for n = 1:2
    %---
    I_v_n = model_integration(p{n}, v, x_0{n}, t_data_2);
    %---
    plot(t_data_2, 100*I_v_n, 'color', my_col{n}, 'LineStyle', my_line{n}, 'LineWidth', 3);
    %---
    hold on;
    %---
end
%---
hold off
%---
xticks(0:40:t_data_2(end));
xticklabels(2000:40:2000+t_data_2(end));
xtickangle(45);
%---
legend_str = {'Predicted cases$(n=1)$', 'Predicted cases$(n=2)$'};
legend(legend_str, 'Interpreter', 'latex', 'FontSize', 25, 'Location', 'northeast');
%---
xlabel('Year', 'Interpreter', 'latex', 'FontSize', 16);
ylabel({'Diphtheria prevalence', '($100I/N\,\,\%$)'}, 'Interpreter', 'latex', 'FontSize', 16);
%---
set(gca, 'FontSize', 30);
%---
%---
end