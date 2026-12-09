% Created by Jacobs Somnic on 2026-03-16
% Purpose: Vaccination simulation for a single-stage SIRS model (n = 1).

clc;
clear all;

%% 1. Model parameters
alpha = 1;
beta = 2.2*10^-4;
lambda = 1.1*10^4;
mu = 1;
delta1 = 0.5;
theta1 = 0.7;
v = 0.376;

parameters = [alpha beta lambda mu delta1 theta1 v];

%% 2. Reproduction numbers
R_0 = (beta*lambda)/(mu*(mu + delta1 + theta1))
R_V = R_0*(alpha + mu)/(alpha + mu + v)

%% 3. Vaccination constraints and Lyapunov coefficients
R_0_upper_bound = 1 + (2*mu + theta1)/((2*mu + delta1)*(alpha*mu))
V_min = (alpha + mu)*(R_0 - 1)
V_max = (2*mu*theta1)/(2*mu + delta1)

C3 = (2*mu + delta1)/theta1
C2 = (2*mu + delta1)/beta;

%% 4. Initial conditions
S0 = 0.99;
I0 = 0.1;
R0 = 0;
y0 = [S0; I0; R0]*10^4;

%% 5. Equilibrium calculations
% Disease-free equilibrium (DFE).
S_dfe = lambda*(alpha + mu)/(mu*(alpha + mu + v));
I_dfe = 0;
R_dfe = lambda*v/(mu*(alpha + mu + v));

DFE = [S_dfe; I_dfe; R_dfe]
N_dfe = sum(DFE)

% Endemic equilibrium (EE).
% The expression represents a positive endemic equilibrium only if R_V > 1.
S_ee = (mu + delta1 + theta1)/beta;
I_ee = mu*(mu + delta1 + theta1)*(alpha + mu + v)*(R_V - 1) ...
    /(beta*(alpha*delta1 + alpha*mu + delta1*mu + mu*theta1 + mu^2));
R_ee = (theta1*I_ee + v*S_ee)/(alpha + mu);

EE = [S_ee; I_ee; R_ee]
N_ee = sum(EE)

%% 6. Simulations with and without vaccination
tspan = [0 20];
vacc_vector = [0 0.1 0.2 0.4 1];
col_vec = ['r' 'g' 'b' 'm' 'c' 'k'];

% Simulation with vaccination.
parameters_v = [alpha beta lambda mu delta1 theta1 v];
[t_v, y_v] = ode45(@(t,y) sir_v(t,y,parameters_v), tspan, y0);

% Simulation without vaccination.
parameters_v0 = [alpha beta lambda mu delta1 theta1 0];
[t_nv, y_nv] = ode45(@(t,y) sir_v(t,y,parameters_v0), tspan, y0);

% Figure 1: All compartments with and without vaccination.
figure(1);
clf;
plot(t_v, y_v(:,1), 'r', 'LineWidth', 3);
hold on;
plot(t_v, y_v(:,2), 'm', 'LineWidth', 3);
plot(t_v, y_v(:,3), 'b', 'LineWidth', 3);

plot(t_nv, y_nv(:,1), 'r--', 'LineWidth', 3);
plot(t_nv, y_nv(:,2), 'm--', 'LineWidth', 3);
plot(t_nv, y_nv(:,3), 'b--', 'LineWidth', 3);

legend('$S$', '$I_1$', '$R$', ...
    '$S$ (no vaccine)', '$I_1$ (no vaccine)', ...
    '$R$ (no vaccine)', 'Location', 'east', ...
    'FontSize', 32, 'Interpreter', 'latex');
xlabel('Time', 'FontSize', 24);
ylabel('Population', 'FontSize', 24);
grid on;
ax = gca;
ax.FontSize = 24;
hold off;

%% 7. Simulations for different vaccination rates
% Figure 2: Infected population for different vaccination rates.
figure(2);
clf;
y0 = [S0; I0; R0]*10^4;

for i = 1:length(vacc_vector)
    v = vacc_vector(i);
    parameters_v = [alpha beta lambda mu delta1 theta1 v];

    R_V_vector(i) = R_0*(alpha + mu)/(alpha + mu + v);
    I_ee_vector(i) = mu*(mu + delta1 + theta1)*(alpha + mu + v) ...
        *(R_V_vector(i) - 1) ...
        /(beta*(alpha*delta1 + alpha*mu + delta1*mu + mu*theta1 + mu^2));

    [t_v, y_v] = ode45(@(t,y) sir_v(t,y,parameters_v), tspan, y0);
    plot(t_v, y_v(:,2), col_vec(i), 'LineWidth', 3);
    hold on;
end

grid on;
hold off;
legend('$v=0$', '$v=0.1$', '$v=0.2$', '$v=0.4$', '$v=1$', ...
    'FontSize', 24, 'Interpreter', 'latex');
xlabel('Time', 'FontSize', 24);
ylabel('Infected population', 'FontSize', 24);
ax = gca;
ax.FontSize = 24;

%% 8. Reproduction number versus vaccination rate
% Figure 3: Vaccination reproduction number.
figure(3);
clf;
plot(vacc_vector, R_V_vector);
xlabel('v', 'FontSize', 12);
ylabel('R_v', 'FontSize', 12);
grid on;

%% 9. Single-stage SIRS model with vaccination

function dydt = sir_v(t, y, parameters)
    % Model parameters.
    alpha = parameters(1);
    beta = parameters(2);
    lambda = parameters(3);
    mu = parameters(4);
    delta1 = parameters(5);
    theta1 = parameters(6);
    v = parameters(7);

    % State variables.
    S = y(1);
    I = y(2);
    R = y(3);

    % Differential equations.
    dS = lambda + alpha*R - mu*S - beta*S*I - v*S;
    dI = beta*S*I - (mu + delta1 + theta1)*I;
    dR = theta1*I - (alpha + mu)*R + v*S;

    dydt = [dS; dI; dR];
end

