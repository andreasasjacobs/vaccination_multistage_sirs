function [Interval] = parameter_intervals (p_opt)
%---
Interval = zeros(2,2);
%---
[v_min, v_max] = parameter_interval_1(p_opt{1});
Interval(1,:) = [v_min, v_max];
%---
[v_min, v_max] = parameter_interval_2 (p_opt{2});
Interval(2,:) = [v_min, v_max];
%---
end
%==========================================================================
function [v_min, v_max] = parameter_interval_1 (p)
    %---
    n = 1;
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
    R_0 = beta*lambda/(mu*y(1));
    %---
    v_min = (alpha+mu)*(R_0 - 1);
    v_max = 2*mu*theta(1)/(2*mu + delta(1));
    %---    
end
%==========================================================================
function [v_min, v_max] = parameter_interval_2 (p)
    %---
    n = 2;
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
    R_0 = beta*lambda/(mu*y(1));
    %---
    syms v positive
    %---
    alpha_min = (delta(1)*gamma(1)*(delta(2) + 2*mu) + (gamma(1) + theta(1))*((delta(2) + 2*mu)*(gamma(1) + 2*mu) + 2*mu*theta(2))) / (delta(1)*theta(1));
    %---
    a = delta(1)*delta(2) + delta(2)*gamma(1) + 2*delta(1)*mu + 2*delta(2)*mu + 2*gamma(1)*mu + delta(1)*theta(2) + 2*mu*theta(2) + 4*mu^2;
    %---
    b = alpha*theta(1) + delta(2)*theta(1) + delta(1)*v + gamma(1)*theta(2) + gamma(1)*v + 2*mu*theta(1) + 2*mu*v + theta(1)*theta(2) + theta(1)*v;
    %---
    c = delta(2)^2*theta(1) + 4*mu^2*theta(1) + alpha*delta(2)*theta(1) + delta(2)*gamma(1)*theta(2) + 2*alpha*mu*theta(1) ...
        + 4*delta(2)*mu*theta(1) + 2*gamma(1)*mu*theta(2) + delta(2)*theta(1)*theta(2) + 2*mu*theta(1)*theta(2);
    %---
    C_3 = ((delta(2)*theta(1) - delta(1)*theta(2) + 2*mu*theta(1) - 2*mu*theta(2))*v + c)/(theta(2)*b);
    C_4 = a/b;
    C_6 = (alpha + delta(2) + 2*mu + v)*a/(theta(2)*b);
    %---
    sol = solve(v - 2*mu*(1 + C_3)/(C_4 + C_6) <= 0, v, 'ReturnConditions', true);
    I = cond2interval(sol);
    %---
    v_min = zeros(3,1);
    v_min(1) = double(I.lo);
    v_min(2) = (alpha+mu)*(R_0 - 1);
    v_min(3) = (alpha_min - alpha)*delta(1)*theta(1)/(a + delta(1)*(gamma(1) + 2*mu + theta(1) + delta(1)));
    v_min = max(v_min);
    %---
    v_max = zeros(2,1);
    v_max(1) = double(I.hi); 
    v_max(2) = c/(theta(2)*(2*mu+delta(1)) - theta(1)*(2*mu + delta(2)));
    v_max = min(v_max);
    %---
end
%==========================================================================
function I = cond2interval(cond, x)
if isstruct(cond)
    x = cond.parameters;
    cond = cond.conditions;
end

I = struct('lo', {}, 'hi', {}, 'loClosed', {}, 'hiClosed', {}, 'other', {}, 'str', {});
lb = '(['; rb = ')]';

branches = splitTop(cond, '|');               % a union: one interval per branch
for b = 1:numel(branches)
    r = struct('lo', sym(-Inf), 'hi', sym(Inf), 'loClosed', false, ...
               'hiClosed', false, 'other', sym([]), 'str', '');
    parts = splitTop(branches{b}, '&');       % the pieces of one interval
    for k = 1:numel(parts)
        p = parts{k};
        [L, R, closed, isIneq] = sides(p);
        if isIneq && isequal(L, x)            % x < R  or  x <= R
            r.hi = R;  r.hiClosed = closed;
        elseif isIneq && isequal(R, x)        % L < x  or  L <= x
            r.lo = L;  r.loClosed = closed;
        elseif isempty(r.other)
            r.other = p;
        else
            r.other = r.other & p;
        end
    end
    r.str = sprintf('%c%s, %s%c', lb(r.loClosed + 1), char(r.lo), ...
                    char(r.hi), rb(r.hiClosed + 1));
    if ~isempty(r.other)
        r.str = [r.str '  if  ' char(r.other)];
    end
    I(end + 1) = r;
end
end
%--------------------------------------------------------------------------
function parts = splitTop(c, op)
parts = {c};
if ~contains(char(c), op)
    return
end
ch = children(c);
if ~iscell(ch)                                
    ch = num2cell(ch);
end
try
    joined = ch{1};
    for k = 2:numel(ch)
        if op == '&'
            joined = joined & ch{k};
        else
            joined = joined | ch{k};
        end
    end
    if isequal(joined, c)                     
        parts = ch;
    end
catch
end
end
%--------------------------------------------------------------------------
function [L, R, closed, ok] = sides(p)
L = []; R = []; closed = false; ok = false;
try
    L = lhs(p);
    R = rhs(p);
    closed = isequal(p, L <= R);
    ok = closed || isequal(p, L < R);
catch
end
end
%==========================================================================