%---------------------------------------------------
% Computing k1 and k2
%---------------------------------------------------

syms k1 k2 lambda;
A = [0 1 ; -k1 -k2];
n = 2;
polynomial = expand(det(lambda*eye(n, n)-A));
polynomial_eigenvalues = expand((lambda+6)^2);
equation = coeffs(polynomial-polynomial_eigenvalues, lambda) == 0;
solution = solve(equation, [k1 k2]);
k1 = double(solution.k1);
k2 = double(solution.k2);
K = [k1 k2];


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

x_r = [0 ; 0];
x_r_dot = [0 ; 0];
x = zeros(n, N);
x(:,1) = [1; 0];
u = zeros(m, N);    
v = zeros(m, N);     


%---------------------------------------------------
% Simulation
%---------------------------------------------------

for k = 1:N-1
    e = x_r-x(:, k);
    v_f = x_r_dot(n);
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
grid on;
ylabel('State');
xlabel('Time [s]');
title('States of controller MRAC');
legend('x1(t)','x2(t)');

figure();
plot(t, u(1, :)); 
grid on;
ylabel('Input');
xlabel('Time [s]');
title('Input of controller MRAC');
save('Problem_3a_data.mat','K', 'n')