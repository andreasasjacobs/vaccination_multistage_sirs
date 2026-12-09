% TWO_STAGE_SIRS_VACCINATION
% Created by Jacobs Somnic on 2026-03-24
% Latest revision: 2026-12-05
% Purpose: Vaccination simulations for the two-stage SIRS model (n = 2).

clc;
clear all;

%% 1. Model parameters

scale = 10^4;

alpha  = 2.9;
beta   = 1.32 / scale;
lambda = 1.41 * scale;
mu     = 0.51;
delta1 = 1.2;
theta1 = 0.9;
gamma1 = 0.7;
delta2 = 0.3;
theta2 = 0.8;
v      = 0.38;

parameters = [alpha, beta, lambda, mu, delta1, theta1, ...
              gamma1, delta2, theta2, v];

%% 2. Reproduction numbers

R_0 = (beta * lambda) / (mu * (mu + delta1 + gamma1 + theta1))
R_V = R_0 * (alpha + mu) / (alpha + mu + v)

%% 3. Vaccination constraints

% Additional upper bound on the vaccination rate.
V_max_12_num = delta2^2*theta1 + 4*mu^2*theta1 ...
    + alpha*delta2*theta1 + delta2*gamma1*theta2 ...
    + 2*alpha*mu*theta1 + 4*delta2*mu*theta1 ...
    + 2*gamma1*mu*theta2 + delta2*theta1*theta2 ...
    + 2*mu*theta1*theta2;

V_max_12_den = theta2*(2*mu + delta1) - theta1*(2*mu + delta2);
V_max_12 = V_max_12_num / V_max_12_den;

% Additional lower bound on the vaccination rate.
alpha_min = (delta1*gamma1*(delta2 + 2*mu) ...
    + (gamma1 + theta1)*((delta2 + 2*mu)*(gamma1 + 2*mu) ...
    + 2*mu*theta2)) / (delta1*theta1)

V_min_12_num = (alpha_min - alpha)*delta1*theta1;
V_min_12_den = delta1*delta2 + delta1*gamma1 + delta2*gamma1 ...
    + 4*delta1*mu + 2*delta2*mu + 2*gamma1*mu ...
    + delta1*theta1 + delta1*theta2 + 2*mu*theta2 ...
    + delta1^2 + 4*mu^2;
V_min_12 = V_min_12_num / V_min_12_den;

% Lyapunov function coefficients.
C3_num = delta2^2*theta1 + 4*mu^2*theta1 ...
    + alpha*delta2*theta1 + delta2*gamma1*theta2 ...
    + 2*alpha*mu*theta1 + 4*delta2*mu*theta1 ...
    + 2*gamma1*mu*theta2 + delta2*theta1*theta2 ...
    - delta1*theta2*v + delta2*theta1*v ...
    + 2*mu*theta1*theta2 + 2*mu*theta1*v - 2*mu*theta2*v;
C3_den = theta2*(alpha*theta1 + delta2*theta1 + delta1*v ...
    + gamma1*theta2 + gamma1*v + 2*mu*theta1 ...
    + 2*mu*v + theta1*theta2 + theta1*v);
C3 = C3_num / C3_den;

C4_num = delta1*delta2 + delta2*gamma1 + 2*delta1*mu ...
    + 2*delta2*mu + 2*gamma1*mu + delta1*theta2 ...
    + 2*mu*theta2 + 4*mu^2;
C4_den = alpha*theta1 + delta2*theta1 + delta1*v ...
    + gamma1*theta2 + gamma1*v + 2*mu*theta1 ...
    + 2*mu*v + theta1*theta2 + theta1*v;
C4 = C4_num / C4_den;

C6_num = (alpha + delta2 + 2*mu + v) ...
    * (delta1*delta2 + delta2*gamma1 + 2*delta1*mu ...
    + 2*delta2*mu + 2*gamma1*mu + delta1*theta2 ...
    + 2*mu*theta2 + 4*mu^2);
C6_den = C3_den;
C6 = C6_num / C6_den;

% Vaccination-dependent upper bound evaluated at the selected v.
V_max_11 = 2*mu*(1 + C3) / (C4 + C6)
Constraints = v - V_max_11

% Threshold corresponding to R_V = 1.
V_min_11 = (alpha + mu)*(R_0 - 1)

% Candidate DFE stability bounds.
V_min1 = max(V_min_11, V_min_12)
V_max1 = min(V_max_11, V_max_12)

% Candidate EE stability bounds.
V_min2 = V_min_12
V_max_21 = V_min_11;
V_max_22 = V_max_11;
V_max_23 = V_max_12;
a = [V_max_21, V_max_22, V_max_23];
V_max2 = min(a)

R0_Threshold = 1 + 2*mu*(1 + C3)/((C4 + C6)*(alpha + mu))

%% 4. Initial conditions

S0  = 0.98;
I10 = 0.02;
I20 = 0;
R0  = 0;

y0 = [S0; I10; I20; R0] * scale;

%% 5. Disease-free equilibrium

S_dfe  = lambda*(alpha + mu)/(mu*(alpha + mu + v));
I1_dfe = 0;
I2_dfe = 0;
R_dfe  = lambda*v/(mu*(alpha + mu + v));

DFE = [S_dfe; I1_dfe; I2_dfe; R_dfe]
N_dfe = sum(DFE)

%% 6. Simulations with and without vaccination

tspan = [0, 70];
col_vec = ['r', 'g', 'b', 'm', 'c', 'k'];

% Without vaccination.
parameters = [alpha, beta, lambda, mu, delta1, theta1, ...
              gamma1, delta2, theta2, 0];
[t_nv, y_nv] = ode45(@(t,y) sir_v(t,y,parameters), tspan, y0);

% With vaccination.
parameters = [alpha, beta, lambda, mu, delta1, theta1, ...
              gamma1, delta2, theta2, v];
[t_v, y_v] = ode45(@(t,y) sir_v(t,y,parameters), tspan, y0);

figure('Name', 'With and without vaccination');

subplot(2, 2, 1);
h(1) = plot(t_nv, y_nv(:,1), 'LineWidth', 3);
hold on;
h(2) = plot(t_v, y_v(:,1), 'LineWidth', 3);
xlim([0, 40]);
title("Susceptible", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

subplot(2, 2, 2);
h(1) = plot(t_nv, y_nv(:,2), 'LineWidth', 3);
hold on;
h(2) = plot(t_v, y_v(:,2), 'LineWidth', 3);
xlim([0, 40]);
title("Infected stage 1", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

subplot(2, 2, 3);
h(1) = plot(t_nv, y_nv(:,3), 'LineWidth', 3);
hold on;
h(2) = plot(t_v, y_v(:,3), 'LineWidth', 3);
xlim([0, 40]);
title("Infected stage 2", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

subplot(2, 2, 4);
h(1) = plot(t_nv, y_nv(:,4), 'LineWidth', 3);
hold on;
h(2) = plot(t_v, y_v(:,4), 'LineWidth', 3);
xlim([0, 40]);
title("Recovered", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

legend(ax, h, 'No vaccination', 'With vaccination', ...
    'Location', 'southeast', 'FontSize', 32);

%% 7. Simulations for different vaccination rates

vacc_vector = [0, 0.2, 0.3, 0.35, 0.4];

figure('Name', 'Different vaccination rates');
clear h;

for i = 1:length(vacc_vector)
    v = vacc_vector(i);
    parameters_v = [alpha, beta, lambda, mu, delta1, theta1, ...
                    gamma1, delta2, theta2, v];

    R_V_vector(i) = R_0*(alpha + mu)/(alpha + mu + v);

    % Original single-stage EE expression retained for reference only.
    % This is not the two-stage endemic equilibrium and is not plotted.
    I_ee_vector(i) = mu*(mu + delta1 + theta1)*(alpha + mu + v) ...
        * (R_V_vector(i) - 1)/(beta*(alpha*delta1 + alpha*mu ...
        + delta1*mu + mu*theta1 + mu^2));

    [t_v, y_v] = ode45(@(t,y) sir_v(t,y,parameters_v), tspan, y0);

    subplot(1, 2, 1);
    plot(t_v, y_v(:,2), col_vec(i), 'LineWidth', 3);
    xlim([0, 70]);
    hold on;

    subplot(1, 2, 2);
    h(i) = plot(t_v, y_v(:,3), col_vec(i), 'LineWidth', 3);
    xlim([0, 70]);
    ylim([0, 0.04*scale]);
    hold on;
end

subplot(1, 2, 1);
title("Infected stage 1", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

subplot(1, 2, 2);
title("Infected stage 2", 'FontSize', 27);
xlabel("Time", 'FontSize', 24);
ylabel("Population", 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;

legend(ax, h, '$v=0$', '$v=0.2$', '$v=0.3$', '$v=0.35$', '$v=0.4$', ...
    'Location', 'southeast', 'FontSize', 24, 'Interpreter', 'latex');

%% 8. Two-stage SIRS model with vaccination


function dydt = sir_v(t, y, parameters)
    % Model parameters.
    alpha  = parameters(1);
    beta   = parameters(2);
    lambda = parameters(3);
    mu     = parameters(4);
    delta1 = parameters(5);
    theta1 = parameters(6);
    gamma1 = parameters(7);
    delta2 = parameters(8);
    theta2 = parameters(9);
    v      = parameters(10);

    % State variables.
    S  = y(1);
    I1 = y(2);
    I2 = y(3);
    R  = y(4);

    % System of differential equations.
    dS  = lambda + alpha*R - mu*S - beta*S*I1 - v*S;
    dI1 = beta*S*I1 - (mu + delta1 + gamma1 + theta1)*I1;
    dI2 = gamma1*I1 - (mu + delta2 + theta2)*I2;
    dR  = theta1*I1 + theta2*I2 - (alpha + mu)*R + v*S;

    dydt = [dS; dI1; dI2; dR];
end

