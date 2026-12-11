function [v_0, x_0, p, e] = estimaiton_procedure (Diphteria, t_data_1)
%---
x_0 = cell(2,1);
p = cell(2,1);
e = zeros(2,1);
v_0 = cell(2,1);
%---
for n = 1:2
    %---
    [v0, v, e_i] = optimal_parameters(Diphteria, n, t_data_1);
    %---
    x_0{n} = v(1:n+2);
    p{n}   = v(n+3:end);              
    e(n)   = e_i;
    v_0{n} = v0;
    %---
end
%---
end
%==========================================================================
function [v0, v_opt, e_min] = optimal_parameters(I_data, n, t_data)
%--- starting point
mu = 1/70;  lambda = mu;  alpha = 0.5;                       
if n == 1
    delta = 0.3;  theta = 25;                                
    y     = mu + delta + theta;
    beta  = 1.03984*mu*y/lambda;                             
    x0    = [(y - 0.19516)/beta; 2.088e-3; 1.966e-6];        
    v0    = [x0; delta; theta; alpha; mu; beta; lambda];
    v0 = [0.320166; 0.01; 1.89024e-6; 0.3; 25; 0.5; 1/70; 75.9429; 1/70];
elseif n == 2
    delta = [5.9; 1e-4];  theta = [52; 0.38];  gamma = 1.2;  
    y1    = mu + delta(1) + gamma + theta(1);
    beta  = 1.011154*mu*y1/lambda;                           
    x0    = [(y1 - 1.30931)/beta; 0.021744; 1.8655e-6; 1e-8]; 
    v0    = [x0; delta; theta; gamma; alpha; mu; beta; lambda];
    v0 = [0.327695; 0.01; 1.89024e-6; 0; 5.9; 1e-4; 52; 0.38; 1.2; 0.5; 1/70; 177.343; 1/70];
end
%--- 
v_0 = v0;
%---
lb = v_0/4;            ub = v_0*10;
lb(1:n+2) = 1e-9;      ub(1:n+2) = 1;
%---
fun  = @(q) least_squares_error(q, I_data, n, t_data);
opts = optimoptions('lsqnonlin', 'FiniteDifferenceStepSize', 1e-4, 'FunctionTolerance', 1e-8, 'Display', 'off');        
%---
tic
[q_opt, resnorm] = lsqnonlin(fun, log(v0), log(lb), log(ub), opts);
el_time = toc;
fprintf('--->> Parameter estimation time for the baseline model (n = %d): %.4f seconds\n\n', n, el_time);
%---
scale    = mean(I_data);
%---
v_opt = exp(q_opt);
e_min = sqrt(resnorm)*scale/100;                 % back in your original units
%---
end
%==========================================================================
function [e] = least_squares_error(q, I_data, n, t_data)
%---
v   = exp(q);   
%---
x_0 = v(1:n+2);
p   = v(n+3:end);
%---
v = 0;
I_v = model_integration(p, v, x_0, t_data);
%---
scale    = mean(I_data);
%---
e = (I_v - I_data)/scale;                
%---
e = 100*e;
%---
end
%==========================================================================