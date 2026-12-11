function [I_v] = model_integration(p, v, x_0, t_data)
%---
ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-14);
%---
n = numel(x_0) - 2;
%---
dx = @(t,x) model(t, x, p, n, v);
%---
[~,x_v] = ode45(dx, t_data, x_0, ode_opts);
%---
I_v = sum(x_v(:, 3:n+2), 2);                  
%---
end
%==========================================================================
function dx = model(~, x, p, n, v)
%---
S = x(1);
R = x(2);
I = x(3:n+2);
%---
delta = p(1:n);
theta = p(n+1:2*n);
gamma = [p(2*n+1:3*n-1); 0];
%---
alpha  = p(3*n);
mu     = p(3*n+1);
beta   = p(3*n+2);
lambda = p(3*n+3);
%---
y = mu + delta + gamma + theta;
%---
dS = lambda + alpha*R - mu*S - beta*S*I(1) - v*S;
dR = theta.'*I - (alpha + mu)*R + v*S;
dI = [beta*S*I(1); gamma(1:n-1).*I(1:n-1)] - y.*I;   % same as your loop
%---
dx = [dS; dR; dI];
%---
end
%==========================================================================
