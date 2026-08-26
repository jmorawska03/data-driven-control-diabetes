load('data/Problem_3a_data.mat','K', 'n')


%---------------------------------------------------
% Defined data
%---------------------------------------------------

g = 9.81;
l = 10;
m = 1;
f_function =  @(x_1) -g/l*sin(x_1);
g_function = 1;

T = 0.01;
N = 2000;
t = 0:T:(N-1)*T;

mi = 1.5;
x_r = zeros(n, N);
x_r(:,1) = [1.5 ; 0];
x = zeros(n, N);
x(:,1) = [1; 0];
u = zeros(m, N);    
v = zeros(m, N);     


%---------------------------------------------------
% Simulation
%---------------------------------------------------

for k = 1:N-1
    x_1_r_dot = x_r(n, k);
    x_2_r_dot = mi*(1- x_r(m, k)^2)*x_r(n, k)- x_r(m, k);
    x_r(:, k+1) = x_r(:, k) + T*[x_1_r_dot; x_2_r_dot];
    
    e = x_r(:, k)-x(:, k);
    v_f = x_2_r_dot;
    v_p = K*e;
    v_a = 0;
    v(k) = v_f + v_p - v_a;
    u(k) = (1/g_function)*(v(k)-f_function(x(m, k)));

    x_1_dot = x(n, k);
    x_2_dot = f_function(x(m, k))+g_function*u(k);
    x(:, k+1) = x(:, k)+T*[x_1_dot; x_2_dot];
end


%---------------------------------------------------
% Figure 
%---------------------------------------------------

figure();
hold on;
plot(t, x(1, :)); 
plot(t, x(2, :));
plot(t, x_r(1, :), '--', 'LineWidth', 1.5); 
plot(t, x_r(2, :), '--', 'LineWidth', 1.5);
grid on;
ylabel('State');
xlabel('Time [s]');
title('States of controller MRAC');
legend('x_1(t)','x_2(t)', 'x_1_r(t)', 'x_2_r(t)');

figure();
plot(t, u(1, :)); 
grid on;
ylabel('Input');
xlabel('Time [s]');
title('Input of controller MRAC');
