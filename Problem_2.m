load('data/data_problem2.mat')
load('data/data_problem1.mat','u_sim')


%---------------------------------------------------
% Part a) Informativity for identification
%---------------------------------------------------

n = size(x_off_1, 1);
m = size(u_off_1, 1);
N_1 = size(u_off_1, 2)-1;
N_2 = size(u_off_2, 2)-1;
N_3 = size(u_off_3, 2)-1;

H_u_1 = H(1, u_off_1(:, 1:N_1));      
H_x_1 = H(1, x_off_1(:, 1:N_1));   
H_xp_1 = H(1, x_off_1(:, 2:N_1+1));

H_u_2 = H(1, u_off_2(:, 1:N_2));      
H_x_2 = H(1, x_off_2(:, 1:N_2));   
H_xp_2 = H(1, x_off_2(:, 2:N_2+1));

H_u_3 = H(1, u_off_3(:, 1:N_3));      
H_x_3 = H(1, x_off_3(:, 1:N_3));   
H_xp_3 = H(1, x_off_3(:, 2:N_3+1));

[A_1, B_1] = Informativity_identification(H_u_1, H_x_1, H_xp_1, n, m);
[A_2, B_2] = Informativity_identification(H_u_2, H_x_2, H_xp_2, n, m);
[A_3, B_3] = Informativity_identification(H_u_3, H_x_3, H_xp_3, n, m);

%---------------------------------------------------
% Part b) Informativity for controllability and stabilizability
%---------------------------------------------------

disp(newline);
Informativity_controlability(H_x_1, H_xp_1, n);
Informativity_controlability(H_x_2, H_xp_2, n);
Informativity_controlability(H_x_3, H_xp_3, n);

disp(newline);
Informativity_stabilizability(H_x_1, H_xp_1, n);
Informativity_stabilizability(H_x_2, H_xp_2, n);
Informativity_stabilizability(H_x_3, H_xp_3, n);


%---------------------------------------------------
% Part c) LMI-based procedure
%---------------------------------------------------

K_stab = Stabilizing_gain(H_u_3, H_x_3, H_xp_3);


%---------------------------------------------------
% Part d) Closed-loop system simulation LMI
%---------------------------------------------------

T = 1/6;             
T_steps = 21; 
t_x = 0:T:(T_steps-1)*T;
t_u = 0:T:(T_steps-2)*T;
x0 = [15; 0; 0; 0; 0]; 

[x_cl_stab, u_cl_stab] = Simulation_cl_sys(n, m, x0, K_stab, T_steps);
Simulation_glucose_level(x_cl_stab, t_x);
Simulation_control_inputs(u_cl_stab, t_u);


%---------------------------------------------------
% Part e) LMI-based procedure for noisy data
%---------------------------------------------------

H_x_3_noisy = H(1, x_off_3_noisy(:, 1:N_3));   
H_xp_3_noisy = H(1, x_off_3_noisy(:, 2:N_3+1));
K_stab_n = Stabilizing_gain(H_u_3, H_x_3_noisy, H_xp_3_noisy);


%---------------------------------------------------
% Part f) Closed-loop system simulation LMI for noisy data
%---------------------------------------------------

[x_cl_stab_n, u_cl_stab_n] = Simulation_cl_sys(n, m, x0, K_stab_n, T_steps);
Simulation_glucose_level(x_cl_stab_n, t_x);
Simulation_control_inputs(u_cl_stab_n, t_u);


%---------------------------------------------------
% Part g) LQR-based procedure
%---------------------------------------------------

Q = 2*eye(n, n);
R = 500*eye(m, m);
K_lqr = LQR_gain(H_u_3, H_x_3, H_xp_3, Q, R);


%---------------------------------------------------
% Part h) Closed-loop system simulation LQR 
%---------------------------------------------------

T_steps = 144; 
t_x = 0:T:(T_steps-1)*T;
t_u = 0:T:(T_steps-2)*T;

[x_cl_lqr, u_cl_lqr] = Simulation_cl_sys(n, m, x0, K_lqr, T_steps);
Simulation_glucose_level(x_cl_lqr, t_x);
Simulation_control_inputs(u_cl_lqr, t_u);


%---------------------------------------------------
% Part i) LQR-model-based procedure
%---------------------------------------------------

K_lqr_mb = -lqr(A_3, B_3, Q, R);
[x_cl_lqr_mb, u_cl_lqr_mb] = Simulation_cl_sys(n, m, x0, K_lqr_mb, T_steps);

figure();
hold on;
plot(t_x, x_cl_lqr(1,:));
plot(t_x, x_cl_lqr_mb(1,:));
grid on;
ylabel('Blood glucose level');
xlabel('Time [h]');
title('Closed-loop system blood glucose level');
legend('Data-based LQR', 'Model-based LQR_{mb}')


%---------------------------------------------------
% Part j) LQR-based procedure for noisy data
%---------------------------------------------------

K_lqr_n = LQR_gain(H_u_3, H_x_3_noisy, H_xp_3_noisy, Q, R);


%---------------------------------------------------
% Part k) Closed-loop system simulation LQR for noisy data
%---------------------------------------------------

[x_cl_lqr_n, u_cl_lqr_n] = Simulation_cl_sys(n, m, x0, K_lqr_n, T_steps);
Simulation_glucose_level(x_cl_lqr_n, t_x);
Simulation_control_inputs(u_cl_lqr_n, t_u);


%---------------------------------------------------
% Part m) Closed-loop system simulation u_sim
%---------------------------------------------------

K_stab_2 = K_stab;
K_stab_2(2,:) = 0;
u_sim = [u_sim(2,:), u_sim(2,:)];
[x_cl_sim, u_cl_sim] = Simulation_cl_sys_single_input(n, m, x0, u_sim, K_stab_2, T_steps);
Simulation_glucose_level(x_cl_sim, t_x);
Simulation_control_inputs(u_cl_sim, t_u);
disp(K_stab_2);


%---------------------------------------------------
% Functions for Part a)
%---------------------------------------------------

function [A, B] = Informativity_identification(H_u, H_x, H_xp, n, m)
    if rank([H_x ; H_u]) == n+m
        disp('Informative for system identication');
        M = H_xp*pinv([H_x ; H_u]);
        A = M(:, 1:n);
        B = M(:, n+1:end);
    else
        disp('Not informative for system identication');
        A = [];
        B = [];
    end
end

function Hankel = H(L, sequence)
  m = size(sequence, 1);
  N = size(sequence, 2);
  Hankel = zeros(L*m, N-L+1);  

  for i = 1:N-L+1
    for j = 0:L-1
      Hankel(j*m+1:j*m+m, i) = sequence(:, i+j);
    end
  end
end


%---------------------------------------------------
% Functions for Part b)
%---------------------------------------------------

function Informativity_controlability(H_x, H_xp, n)
    if rank(H_xp) < n
        disp('Not informative for controllability');
        return;
    else
        sigma = eig(H_x*pinv(H_xp));
        for i = 1:n
            lambda = 1/sigma(i);
            if rank(H_xp-lambda*H_x) ~= n
               disp('Not informative for controllability');
               return;
            end
        end
        disp('Informative for controllability');
    end
end

function Informativity_stabilizability(H_x, H_xp, n)
    if rank(H_xp-H_x) < n
        disp('Not informative for stabilizability');
        return;
    else
        sigma = eig(H_x*pinv(H_xp-H_x));
        for i = 1:n
            lambda = 1/sigma(i)+1;
            if rank(H_xp-lambda*H_x) ~= n
               disp('Not informative for system stabilizability');
               return;
            end
        end
        disp('Informative for stabilizability');
    end
end


%---------------------------------------------------
% Functions for Part c)
%---------------------------------------------------

function K = Stabilizing_gain(H_u, H_x, H_xp)
    sdpopt = sdpsettings('solver', 'sedumi',' verbose', 1);
    sdpopt.sedumi.numtol = 1e-6;
    sdpopt.sedumi.eps = 1e-9;
    N = size(H_x, 2);
    n = size(H_x, 1);
    
    theta = sdpvar(N, n);
    X = sdpvar(n, n, 'symmetric');
    F  = [H_x*theta == X];
    F  = [F, [X H_xp*theta ; theta'*H_xp' X] >= 1e-6];
    optimize(F, [], sdpopt);
    
    theta_lmi = value(theta);
    X_lmi = value(X);
    K = H_u*theta_lmi/X_lmi;
end


%---------------------------------------------------
% Functions for Part d)
%---------------------------------------------------

function [x, u] = Simulation_cl_sys(n, m, x0, K, T_steps)
    x = zeros(n, T_steps);
    u = zeros(m, T_steps-1);
    x(:,1) = x0;

    for k = 1:T_steps-1
        u(:,k) = K*x(:,k);
        x(:,k+1) = system_dynamics(x(:,k), u(:,k));
    end
end

function Simulation_glucose_level(x, t)
    figure();
    plot(t, x(1,:));
    grid on;
    ylabel('Blood glucose level');
    xlabel('Time [h]');
    title('Closed-loop system blood glucose level');
end

function Simulation_control_inputs(u, t)
    figure();
    hold on;
    plot(t, u(1,:)); 
    plot(t, u(2,:));
    grid on;
    ylabel('Control input');
    xlabel('Time [h]');
    legend('Insulin injection','Intake of carbohydrates');
    title('Closed-loop system control inputs');
end


%---------------------------------------------------
% Functions for Part g)
%---------------------------------------------------

function K = LQR_gain(H_u, H_x, H_xp, Q, R)
    sdpopt = sdpsettings('solver', 'sedumi',' verbose', 1);
    sdpopt.sedumi.numtol = 1e-4;
    sdpopt.sedumi.eps = 1e-6;
    N = size(H_x, 2);
    n = size(H_x, 1);
    m = size(H_u, 1);

    theta = sdpvar(N, n);
    X = sdpvar(n, n, 'symmetric');
    F  = [H_x*theta == X];
    F = [F, H_u*theta == zeros(m, n)];
    F = [F, Q*H_xp*theta == zeros(n, n)];
    F  = [F, [X H_xp*theta ; theta'*H_xp' X] >= 1e-9];
    solution = optimize(F, [], sdpopt);
   
    if solution.problem
        disp('Not informative for LQR');
    else
        P = sdpvar(n, n, 'symmetric');
        F = [P >= 0];
        F = [F, H_x'*P*H_x-H_xp'*P*H_xp-H_x'*Q*H_x-H_u'*R*H_u <= 0];
        optimize(F, -trace(P), sdpopt);

        P_s = value(P);
        X_dagger = sdpvar(N, n);
        F = [H_x*X_dagger == eye(n, n)];
        F = [F, (H_x'*P_s*H_x-H_xp'*P_s*H_xp-H_x'*Q*H_x-H_u'*R*H_u)*X_dagger == zeros(N, n)];
        sdpopt.sedumi.numtol = 1e-4; 
        sdpopt.sedumi.eps = 1e-4;
        optimize(F, [], sdpopt);

        X_lmi = value(X_dagger);
        K = H_u*X_lmi;
    end 
end


%---------------------------------------------------
% Functions for Part m)
%---------------------------------------------------

function [x, u] = Simulation_cl_sys_single_input(n, m, x0, u_sim, K, T_steps)
    x = zeros(n, T_steps);
    u = zeros(m, T_steps-1);
    x(:,1) = x0;

    for k = 1:T_steps-1
        u(1,k) = K(1,:)*x(:,k);
        u(2,k) = u_sim(k);
        x(:,k+1) = system_dynamics(x(:,k), u(:,k));
    end
end
