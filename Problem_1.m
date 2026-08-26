
load('data/data_problem1.mat')
%---------------------------------------------------
% Part a) Ploting inputs and veryfing type of signal
%---------------------------------------------------

N = size(u_off_1, 2);
T = 10;
t = 0:T:(N-1)*T;
figure();

subplot(3, 1, 1)
hold on;
plot(t, u_off_1(1, :)); 
plot(t, u_off_1(2, :));
grid on;
ylabel('u_{off1}');
title('Measured control input signal');
legend('Insulin injection','Intake of carbohydrates');

subplot(3, 1, 2)
hold on;
plot(t, u_off_2(1, :)); 
plot(t, u_off_2(2, :));
grid on;
ylabel('u_{off2}');
legend('Insulin injection','Intake of carbohydrates');

subplot(3, 1, 3)
hold on;
plot(t, u_off_3(1, :)); 
plot(t, u_off_3(2, :));
grid on;
ylabel('u_{off3}')
xlabel('Time [min]')
legend('Insulin injection','Intake of carbohydrates');


%---------------------------------------------------
% Part b) Checking persistence of excitation
%---------------------------------------------------

L = 72;
n = 5;
u_1_PE = Persistence_excitation(u_off_1, L, n, size(u_off_1, 1));
u_2_PE = Persistence_excitation(u_off_2, L, n, size(u_off_2, 1));
u_3_PE = Persistence_excitation(u_off_3, L, n, size(u_off_3, 1));


%---------------------------------------------------
% Part c) Trajectory simulation of the system
%---------------------------------------------------

nu = n;
L = nu + L;
y_bar = Simulation(u_3_PE, u_off_3, y_off_3, u_sim, L, nu, size(u_off_3, 1));
t_sim = (0:T:(size(y_bar, 2)-1)*T)/60;

figure();
hold on;
plot(t_sim, y_bar);
plot(t_sim, y_sim, '--', 'linewidth', 1.5);
grid on;
ylabel('Glucose level');
xlabel('Time [h]');
title('Glucose trajectory simulation');
legend('y_{bar}', 'y_{sim}');


%---------------------------------------------------
% Functions for Part b)
%---------------------------------------------------

function excitation = Persistence_excitation(u_t, L, n, m)
    if rank(H(L+n, u_t)) < m*(L+n)
        disp('The control input is not persistently exciting of order L + n');
        excitation = false;
    else 
        disp('The control input is persistently exciting of order L + n');
        excitation = true;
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
% Functions for Part c)
%---------------------------------------------------

function y_bar = Simulation(PE, u_t, y_t, u_sim, L, nu, m) 
    if PE == false
        disp('Data must be persistently exciting of order L + n');
    else
        H_u_L = H(L, u_t);
        H_y_L = H(L, y_t);
        H_y_nu = H_y_L(1:nu, :);
        y_bar_nu = zeros(nu, 1);
        u_bar = [zeros(nu*m, 1) ; u_sim(:)];
        alpha = [H_u_L ; H_y_nu]\[u_bar ; y_bar_nu];
        y_bar = H_y_L*alpha;
        y_bar = y_bar(nu+1:end);
        y_bar = y_bar';
    end
end
