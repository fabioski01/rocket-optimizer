function [x,f,info] = optimizeRocket(x0,n_st,n_e)
% OPTIMIZEROCKET Lightest rocket that reaches the target orbit.
%   x = [phi, th, L, kick_time, kick_angle], with phi, th and L ordered
%   [last stage ... 1st stage]. n_st and n_e are fixed.
%
% The rocket and its trajectory depend on each other: the constraints need the
% trajectory, and the best trajectory depends on the rocket. Instead of
% optimizing the trajectory again inside every evaluation of the constraints,
% the kick time and angle are design variables too, and the final altitude and
% flight path angle are equality constraints. One optimizer then solves both.
%
% Uses fmincon in MATLAB (Optimization Toolbox) and sqp in Octave.

o = ones(1,n_st);
lb = [2*o,   0.003*o, 7*o,   5, deg2rad(0.1)];
ub = [5*o,   0.02*o,  40*o, 30, deg2rad(30)];

% Scale every variable to the range 0 to 1
to_x = @(z) lb + z(:).'.*(ub-lb);
x0 = min(max(x0,lb),ub);
x0(end) = startingKick(x0,n_st,n_e,lb(end),ub(end));
z0 = ((x0-lb)./(ub-lb)).';

f_scale = 1e4;
fobj = @(z) mass(to_x(z),n_st,n_e)/f_scale;
con = @(z) stackedConstraints(to_x(z),n_st,n_e);
n = length(z0); n_h = 2;

if exist('OCTAVE_VERSION','builtin')
    % sqp can stall where the active constraints change, so restart it from the
    % point it reached until that no longer helps
    merit = @(z) fobj(z) + 10*violation(con(z),n_h);
    z = z0; best = Inf;
    for k = 1:12
        [z_new,~,info] = sqp(z, {fobj, @(z) gradient_fd(fobj,z)}, ...
            {@(z) equality(con(z),n_h),    @(z) equality(jacobian_fd(con,z),n_h)}, ...
            {@(z) -inequality(con(z),n_h), @(z) -inequality(jacobian_fd(con,z),n_h)}, ...
            zeros(n,1), ones(n,1), 60, 1e-8);
        value = merit(z_new);
        if value > best - 1e-5, break, end
        z = z_new; best = value;
    end
else
    options = optimoptions('fmincon','Algorithm','sqp','Display','iter', ...
        'FiniteDifferenceType','central','FiniteDifferenceStepSize',1e-5, ...
        'MaxFunctionEvaluations',1e5,'ConstraintTolerance',1e-6);
    nonlcon = @(z) deal(inequality(con(z),n_h), equality(con(z),n_h));
    [z,~,info] = fmincon(fobj,z0,[],[],[],[],zeros(n,1),ones(n,1),nonlcon,options);
end

x = to_x(z);
f = mass(x,n_st,n_e);

end

function kick = startingKick(x,n_st,n_e,lo,hi)
% Kick angle for which the starting rocket ends in roughly horizontal flight.
% Larger kicks make it fall back to the ground, where gradients are of no use.
kicks = logspace(log10(lo),log10(hi),40);
kick = lo;
for k = kicks
    x(end) = k;
    [~,h] = constraintsAt(x,n_st,n_e);
    if h(2) < 0, break, end
    kick = k;
end
end

function v = violation(c,n_h)
v = sum(abs(equality(c,n_h))) + sum(max(inequality(c,n_h),0));
end

function [g,h] = constraintsAt(x,n_st,n_e)
[phi,th,L,kick_time,kick_angle] = unpack(x,n_st);
[g,h] = constraints(phi,th,L,n_st,n_e,kick_time,kick_angle);
end

function f = mass(x,n_st,n_e)
[phi,th,L] = unpack(x,n_st);
f = structural_mass(phi,th,L,n_st,n_e);
end

function c = stackedConstraints(x,n_st,n_e)
[g,h] = constraintsAt(x,n_st,n_e);
c = [h(:); g(:)];
end

function c = equality(c,n_h)
c = c(1:n_h,:);
end

function c = inequality(c,n_h)
c = c(n_h+1:end,:);
end

function G = gradient_fd(f,z)
G = jacobian_fd(f,z).';
end

function J = jacobian_fd(f,z)
% Central finite differences
step = 1e-5;
for k = length(z):-1:1
    dz = zeros(size(z)); dz(k) = step;
    J(:,k) = (f(z+dz)-f(z-dz))/(2*step);
end
end
