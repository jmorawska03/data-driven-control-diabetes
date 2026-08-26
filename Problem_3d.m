load('data/Problem_3a_data.mat','K', 'n')


%---------------------------------------------------
% Defined data
%---------------------------------------------------

g = 9.81;
l = 10;
m = 1;
f_function =  @(x_1) -g/l*sin(x_1);
g_function = 1;
f_hat =  @(x_1) -g/l*sin(x_1) + 30*cos(x_1);
g_hat = 1;
l_kernel = 1;
kernel = @(x_i,x_j) exp((-0.5/l_kernel^2)*(x_i - x_j)'*(x_i - x_j));
pair_number = 10;

T = 0.01;
N = 2000;
t = 0:T:(N-1)*T;

mi = 1.5;
x_r = zeros(n, N);
x_r(:,1) = [1.5 ; 0];
x_r_dot = [0 ; 0];
x = zeros(n, N);
x(:,1) = [1; 0];
u = zeros(m, N);    
v = zeros(m, N);  
v_a = 0;
Z = [];
Y = [];


%---------------------------------------------------
% Simulation
%---------------------------------------------------

for k = 1:N-1
    x_1_r_dot = x_r(n, k);
    x_2_r_dot = mi*(1- x_r(m, k)^2)*x_r(n, k)- x_r(m, k);
    x_r(:, k+1) = x_r(:, k) + T*[x_1_r_dot; x_2_r_dot];

    e = x_r(:,k) - x(:,k);
    v_f = x_2_r_dot;
    v_p = K*e;
    v(k) = v_f + v_p - v_a;
    u(k) = (1/g_hat)*(v(k) - f_hat(x(m,k)));

    x_1_dot = x(n, k);
    x_2_dot = f_function(x(m, k))+g_function*u(k);
    x(:, k+1) = x(:, k)+T*[x_1_dot; x_2_dot];

    delta = x_2_dot-v(k);
    z = [x(:,k); u(k)];
    Z = [Z z];
    Y = [Y delta];
    if size(Z, n) > pair_number
        Z = Z(:, end-pair_number+1:end);
        Y = Y(end-pair_number+1:end);
    end

    if size(Z, n) > 1
        K_matrix = zeros(size(Z, n));
        for i = 1:size(Z, n)
            for j = 1:size(Z, n)
                K_matrix(i,j) = kernel(Z(:, i), Z(:, j));
            end
        end
        k_z = zeros(size(Z, n), 1);
        for i = 1:size(Z, n)
            k_z(i) = kernel(Z(:, i), z);
        end
        va = k_z'*(K_matrix\Y');
    else
        va = 0;
    end
end


%---------------------------------------------------
% Figure 
%--------------------------------------------------

figure();
hold on;
plot(t, x(1, :)); 
plot(t, x(2, :));
plot(t, x_r(1, :), '--', 'LineWidth', 1.5); 
plot(t, x_r(2, :), '--', 'LineWidth', 1.5);
grid on;
ylabel('State');
xlabel('Time [s]');
title('States of controller GP-MRAC');
legend('x_1(t)','x_2(t)', 'x_1_r(t)', 'x_2_r(t)');

figure();
plot(t, u(1, :)); 
grid on;
ylabel('Input');
xlabel('Time [s]');
title('Input of controller GP-MRAC');
