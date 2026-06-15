clc;
clear;
%close all;

%% Parameters
g = 9.81;
m1 = 1;          % mass of each rod
m2 = 1;
MCart = 5;
l = 5;          % length of each rod
c1 = 0.8;
c2 = 0.8;
F = 0;

tspan = [0 100];

%% Initial conditions
x_0 = 0;
xdot_0 = 0;
theta1_0 = (pi/2) + 0.05;     % rad
theta1dot_0 = 0;    % rad/s

x0 = [x_0;
      xdot_0;
      theta1_0;
      theta1dot_0;];

%% Solve ODE
[t, x] = ode45(@(t,x) doubleRodDynamics(t,x,m1,m2,MCart,l,g,c1,c2,F), tspan, x0);

x1 = x(:,1);
x1dot = x(:,2);
theta1 = x(:,3);
theta1dot = x(:,4);

%%optional

x1ddot = zeros(length(t),1);
theta1ddot = zeros(length(t),1);

for i = 1:length(t)
    dx = doubleRodDynamics(t(i), x(i,:)', m1, m2, MCart, l, g, c1, c2, F);
    x1ddot(i) = dx(2);
    theta1ddot(i) = dx(4);
end


%% Dynamics function
function dxdt = doubleRodDynamics(~, x, m1,m2,MCart,l,g,c1,c2,F)
    
    x1 = x(1);
    x1dot = x(2);
    theta1 = x(3);
    theta1dot = x(4);
    %{
    Kp = 180; 
    Kd = 50; 
    Kp_x = 2; 
    Kd_x = 1.5; 
    Ki = 60;
    e = (pi/2) - theta1;
    edot = -(theta1dot);
    ex = x1;
    exdot = x1dot;
    zdot = e;
    F = Kp*e + Kp_x * ex + Ki*z + Kd*edot + Kd_x * exdot;
%}
    F = 0;

    % Mass matrix from Lagrange equations
    M = [MCart + m1 + m2,  (-1/2)*m1*l*sin(theta1) - m2*l*sin(theta1);
        (-1/2)*m1*l*sin(theta1) - m2*l*sin(theta1),  (1/3)*m1*l^2+m2*l^2];
    % Right-hand side
    rhs = [F + (1/2)*m1*l*cos(theta1)*theta1dot^2 + m2*l*cos(theta1)*theta1dot^2 - c2*x1dot;
        -c1*theta1dot - (1/2)*m1*l*g*cos(theta1)-m2*l*g*cos(theta1)];
    % Solve for angular accelerations
    qdd = M \ rhs;
    x1ddot = qdd(1);
    theta1ddot = qdd(2);
   

    % State derivative
    dxdt = [x1dot;
        x1ddot;
        theta1dot;
        theta1ddot;];
end




%% Now I Know My Data is X.  
data = x;

syms q1 q2 q3 q4

q = [q1; q2; q3; q4];
M_new = [MCart + m1 + m2,  (-1/2)*m1*l*sin(q3) - m2*l*sin(q3);
        (-1/2)*m1*l*sin(q3) - m2*l*sin(q3),  (1/3)*m1*l^2+m2*l^2];
rhs_new = [F + (1/2)*m1*l*cos(q3)*q4^2 + m2*l*cos(q3)*q4^2 - c2*q2;
        -c1*q4 - (1/2)*m1*l*g*cos(q3)-m2*l*g*cos(q3);];
% Setting the state
qdd_new = M_new \ rhs_new;



% Setting the dictionary
%%[t, x] = ode45(@(t,x) doubleRodDynamics(t,x,m1,m2,MCart,l,g,c1,c2,F), tspan, x0);
length_dict = length(createdict(q1,q2,q3,q4));
% Symbol matrices
dict_sym = createdict(q1,q2,q3,q4);
f_sym = createf(q1,q2,q3,q4,qdd_new);
gamma_sym = creategamma(q1,q2,q3,q4,qdd_new);
% Functions 
dict_fun = matlabFunction(dict_sym, 'Vars', {q1,q2,q3,q4});
gamma_fun = matlabFunction(gamma_sym, 'Vars', {q1,q2,q3,q4});
N = size(x,1);
function dict = createdict(q1,q2,q3,q4)

d = 27*sin(q3)^2 - 112;

dict = [
    % state
    1;
    q1;
    q2;
    q3;
    q4;
    % trig
    sin(q3);
    cos(q3);
    sin(q3)^2;
    cos(q3)^2;
    sin(q3)*cos(q3);
    % velocity terms
    q2^2;
    q4^2;
    q2*q4;
    % mixed terms
    q2*sin(q3);
    q2*cos(q3);
    q4*sin(q3);
    q4*cos(q3);
    q4^2*sin(q3);
    q4^2*cos(q3);
    q4^2*sin(q3)*cos(q3);
    % denominator
    1/d;
    sin(q3)/d;
    cos(q3)/d;
    q2/d;
    q4/d;
    q2*sin(q3)/d;
    q4*sin(q3)/d;
    q4^2*cos(q3)/d;
    q4^2*sin(q3)*cos(q3)/d;
    cos(q3)*sin(q3)/d;
    q4^3;
    q4^3*sin(q3);
    q4^3*cos(q3);    
    q2*q4*sin(q3);  
    q2*q4*cos(q3);    
    q2*q4^2;

    % higher velocity interactions  - starting here it blows up earlier
%{
    q4^4;
    q2^2*q4;
    q2*q4^3;
    q2^2*q4^2;    
    % trig-velocity interactions
    q4^3*sin(q3)*cos(q3);
    q2*q4^2*sin(q3);
    q2*q4^2*cos(q3);    
    % denominator-coupled
    q4^3/d;
    q4^3*cos(q3)/d;
    q4^3*sin(q3)/d;    
    q2*q4/d;
    q2*q4*sin(q3)/d;
    q2*q4*cos(q3)/d;

%}
];

end

function f = createf(q1,q2,q3,q4,qdd_new)
    f = [q2; qdd_new(1);q4;qdd_new(2)];
end

function gamma = creategamma(q1,q2,q3,q4,qdd_new)
    dict = createdict(q1,q2,q3,q4);
    f = createf(q1,q2,q3,q4,qdd_new);
    jac = jacobian(dict, [q1,q2,q3,q4]);
    gamma = simplify(jac * f);
end

lift_matrix = zeros(length_dict,N);
gamma_matrix = zeros(length_dict,N);

for i = 1:N
    lift_matrix(:,i) = dict_fun(x(i,1), x(i,2), x(i,3), x(i,4));
    gamma_matrix(:,i) = gamma_fun(x(i,1), x(i,2), x(i,3), x(i,4));
end

Ak = gamma_matrix * pinv(lift_matrix);

[W, lambda] = eig(Ak.');
D = diag(lambda);
phi_sym = createphi(q1,q2,q3,q4,W);
phi_fun = matlabFunction(phi_sym, 'Vars', {q1,q2,q3,q4});


function phi = createphi(q1,q2,q3,q4,W)
    dict = createdict(q1,q2,q3,q4);

    n = size(W,2);
    phi = sym(zeros(n,1));

    for i = 1:n
        phi(i) = W(:,i).' * dict;
    end
end

phi_matrix = zeros(length_dict, N);
for i = 1:N
    phi_matrix(:,i) = phi_fun(x(i,1), x(i,2), x(i,3), x(i,4));
end

X_phys = x(:,1:4).';
modes = X_phys * pinv(phi_matrix);
X_rec = modes * phi_matrix;


%% Prediction: 

% Initial lifted state
z0 = lift_matrix(:,1);
% Initial Koopman eigenfunction values
phi0 = W.' * z0;
% Modal prediction
X_pred = zeros(4,length(t));
for k = 1:length(t)
    phi_t = exp(D*t(k)) .* phi0;
    X_pred(:,k) = real(modes * phi_t);
end


%% Plot 
idx = t <= 20;
figure
subplot(2,2,1)
plot(t(idx),X_phys(1,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred(1,idx),'r--','LineWidth',1.5)
title('q_1')
legend('True','Koopman')

subplot(2,2,2)
plot(t(idx),X_phys(2,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred(2,idx),'r--','LineWidth',1.5)
title('q_2')

subplot(2,2,3)
plot(t(idx),X_phys(3,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred(3,idx),'r--','LineWidth',1.5)
title('q_3')

subplot(2,2,4)
plot(t(idx),X_phys(4,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred(4,idx),'r--','LineWidth',1.5)
title('q_4')

norm(gamma_matrix - Ak*lift_matrix,'fro') / norm(gamma_matrix,'fro')

figure
plot(real(lambda),imag(lambda),'x','MarkerSize',10)
grid on
xlabel('Real')
ylabel('Imag')








%% Truncated Koopman modal prediction

eigvals = D;
z0 = lift_matrix(:,1); % initial lifted quantities
phi0 = W.' * z0;  %initial eigenfunction 

% Mode importance = mode size times initial activation
mode_norm = vecnorm(modes).';  % get modes and normalize
importance = mode_norm .* abs(phi0); % associate an importance value with each normalized mode (how big modes are)

% Sort modes by importance
[importance_s, idx_sort] = sort(importance, 'descend');  % sort the normalized modes

eigvals_s = eigvals(idx_sort); % eigvals_s is now eigenvalues in sorted order
modes_s = modes(:,idx_sort); % modes is now modes in sorted order
phi0_s = phi0(idx_sort); % eigenfunctions are now eigenfunctions in sorted order

% Stability / quality filters
max_real_allowed = 0.05;      % max real part of eigenvalues
importance_cutoff = 0.01;     % also disregard functions with modes that are too small 

keep = real(eigvals_s) < max_real_allowed & ...
       importance_s > importance_cutoff*max(importance_s); %% COOL KEEP FUNCTION - returns 1's (trues) for indexes that work

% Optional: cap number of modes
rmax = 20;

idx_keep = find(keep);
idx_keep = idx_keep(1:min(rmax,length(idx_keep)));

eigvals_r = eigvals_s(idx_keep);
modes_r = modes_s(:,idx_keep);
phi0_r = phi0_s(idx_keep);

fprintf('Keeping %d modes out of %d\n', length(eigvals_r), length(eigvals));

%% Predict with truncated modes

X_pred_trunc = zeros(4,length(t));

for k = 1:length(t)
    phi_t = exp(eigvals_r*t(k)) .* phi0_r;
    X_pred_trunc(:,k) = real(modes_r * phi_t);
end




figure

subplot(2,2,1)
plot(t(idx),X_phys(1,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred_trunc(1,idx),'r--','LineWidth',1.5)
title('q_1')
legend('True','Truncated Koopman')

subplot(2,2,2)
plot(t(idx),X_phys(2,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred_trunc(2,idx),'r--','LineWidth',1.5)
title('q_2')

subplot(2,2,3)
plot(t(idx),X_phys(3,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred_trunc(3,idx),'r--','LineWidth',1.5)
title('q_3')

subplot(2,2,4)
plot(t(idx),X_phys(4,idx),'b','LineWidth',1.5)
hold on
plot(t(idx),X_pred_trunc(4,idx),'r--','LineWidth',1.5)
title('q_4')