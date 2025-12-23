clear;
clc;
close all;

tic
T_up= 423;
T_bottom = 323;
T_right = 473;
h = 250; T_infinity = 573; K = 5;
a = 5*10^(-6);

N_y = 81; N_x = 81;
L = 80e-3; delta_x = L/(N_x-1); delta_y = L/(N_y-1);
delta_t = 0.1;
F_x = a*delta_t/(2*delta_x^2);
F_y = a*delta_t/(2*delta_y^2);
g_1 = (2*delta_x*h)/K;

T_current = ones(N_y,N_x)*300;
T_current(1,:)= T_up;
T_current(N_y,:)=T_bottom;
T_current(:,N_x)=T_right;
row_coeff_mat = make_row_coeff_mat(N_y,g_1,F_x,F_y);

total_iterations = 0;
tolerance = 1e-6;
error  = 10;

time = 0;
last_print_time = 0;

% ----------------- Live plotting setup -----------------(I have used the AI Tool for Live plotting; It was not asked in the project but I am doing it for my own learing of various plots.)
plot_interval = 9.99;           
time_history = [];             
error_history = [];

fig = figure('Name','Error vs Time','NumberTitle','off');
hLine = animatedline('LineWidth',1.5);
ax = gca;
xlabel('Time (s)');
ylabel(ax, 'Error (Frobenius norm of temperature change)');
title('Live: error vs time');
grid on;
% ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

while(error>tolerance)
    T_old = T_current;
    residual  = 10;
    while(residual>tolerance)
        total_iterations=total_iterations+1;
        T_updated_curr = T_current;

        for(i=2:N_y-1)
            x = solve_row(T_updated_curr,T_old,i,F_x,F_y,row_coeff_mat,g_1,T_infinity);
            T_updated_curr(i,1:N_x-1) = x(:)';
        end

        residual = norm(T_updated_curr-T_current,'fro');
        T_current = T_updated_curr;
    end

    error = norm(T_old - T_current, 'fro');

    %update the time_history and error_histry array
    time_history(end+1) = time;       
    error_history(end+1) = error;     

    % print and update plot at the chosen interval
    if (time - last_print_time) >= plot_interval
        fprintf('time = %.5f s, error = %.3e\n', time, error);
        last_print_time = time;

        % update the live graph. 
        addpoints(hLine, time, error);
        ax.XLimMode = 'auto';
        ax.YLimMode = 'auto';
        drawnow limitrate;
    end

    time = time + delta_t;
end

CPU_RUN_TIME = toc;
steady_state_time = time;
fprintf('-------CPU RUN TIME = %.2f s-----\n', CPU_RUN_TIME);
fprintf('-------The plate will reach at steady state after t = %.2f s-----\n for 10^(-6) as tolerance', steady_state_time);
fprintf('-------Total Iterations required to reach steady state = %.2f -------\n', total_iterations);
%%


x_coords = linspace(0, L, N_x); % Creates n points from 0 to L
y_coords = linspace(L, 0, N_y); % Creates n points from L down to 0 for correct mapping with the T_matrix as in T_matrix (x,1) is the point at x,L in real.

[X, Y] = meshgrid(x_coords, y_coords);

figure; 
contourf(X*1000, Y*1000, T_current, 20, 'LineStyle', 'none'); 

title('2D Steady State Temperature Distribution,Grid 81x81');
xlabel('X-axis (mm)');
ylabel('Y-axis (mm)');
colorbar; 
axis equal; 

fprintf(['Run The next section of code to get the mid lines temperature ' ...
    'variation at 6 different time stamps' ...
    ' between start and end time\n']);
%%
fprintf('\n');
fprintf('The Code has started to caputure the temperature field at six different time stamps between start(excluded) and end(excluded) time\n');
n_snapshots = 6; % excludes t=0 and t_steady
t_list = linspace(0, steady_state_time, n_snapshots+2);
t_list = t_list(2:end-1);
t_idx = 1; % start with first snapshot index
snapshot_T = cell(1, n_snapshots); % to store fields

% --- Reiterate for time evolution capture ---
T_current = ones(N_y,N_x)*300;
T_current(1,:)= T_up;
T_current(N_y,:)= T_bottom;
T_current(:,N_x)= T_right;

time = 0;
error = 10;

while(error>tolerance)

    T_old = T_current;
    time = time + delta_t;
    residual  = 10;
    while(residual>tolerance)
        T_updated_curr = T_current;
        for(i=2:N_y-1)
            x = solve_row(T_updated_curr,T_old,i,F_x,F_y,row_coeff_mat,g_1,T_infinity);
            T_updated_curr(i,1:N_x-1) = x(:)';
        end
        residual = norm(T_updated_curr-T_current,'fro');
        %fprintf('time = %.2f s, residual = %.3e\n', time, residual);
        T_current = T_updated_curr;
    end
    error = norm(T_old-T_current,'fro');

    if abs(time - t_list(t_idx)) < delta_t
        snapshot_T{t_idx} = T_current;
        fprintf('-----------------------------------------------');
        fprintf('Saved snapshot at t = %.2f s\n', time);
        t_idx = t_idx + 1;
        if (t_idx > n_snapshots)
            break; % all snapshots captured
        end
    end
end
fprintf(['Run The next section of code to plot the Center lines temperature ' ...
    'variation at 6 different time stamps' ...
    ' between start and end time\n'], time);
%%


% Plot temperature along centerlines ---
x_coords = linspace(0, L, N_x);
y_coords = linspace(L,0, N_y);
center_x = round(N_x/2);
center_y = round(N_y/2);

lineStyles = {'-','--',':','-.'};  % to cycle through styles
nStyles = length(lineStyles);
% Plot 1: x = 40 mm (vertical line)
figure;
hold on;

%(I have use AI tool in using lineStyles for better visulization %
for i = 1:length(snapshot_T)
    plot(y_coords*1000, snapshot_T{i}(:,center_x), ...
         'LineStyle', lineStyles{mod(i-1,nStyles)+1}, ...
         'LineWidth', 1.5, ...
         'DisplayName', ['t = ' num2str(t_list(i),'%.2f') ' s']);
end

ylim([300 450]);
xlabel('y (mm)');
ylabel('Temperature (K)');
title('Temperature along x = 40 mm (Vertical Centerline)');
legend show;
grid on;

% Plot 2: y = 40 mm (horizontal line)
figure;
hold on;
for i = 1:length(snapshot_T)
    plot(x_coords*1000, snapshot_T{i}(center_y,:), ...
        'LineStyle', lineStyles{mod(i-1,nStyles)+1}, ...
         'LineWidth', 1.5, ...
        'DisplayName',['t = ' num2str(t_list(i),'%.2f') ' s']);
end
xlabel('x (mm)');
ylabel('Temperature (K)');
title('Temperature along y = 40 mm (Horizontal Centerline)');
legend show;
grid on;


%%

function [x] = solve_row(T_updated_curr,T_old,i,F_x,F_y,row_coeff_mat,g_1,T_infinity)
    b = row_sweep_col_b(T_updated_curr,T_old,i,F_x,F_y,g_1,T_infinity);
    x = TDMA_solver(row_coeff_mat,b);
end

function [mat] = make_row_coeff_mat(N_x,g_1,F_x,F_y)
    mat = zeros(N_x-1,N_x-1);
    mat(1,1) = 1 + 2*F_x + 2*F_y + F_x*g_1; mat(1,2)= -2 * F_x;
    left = 1; middle = 2; right =3; 
    for(j=2:N_x-1)
        if(middle<N_x-1)
            mat(j,left)=-F_x;
            mat(j,middle)=1 + 2*F_x + 2*F_y;
            mat(j,right)=-F_x;
        else
            mat(j,left)=-F_x;
            mat(j,middle)=1 + 2*F_x + 2*F_y;
        end
        left = left+1; middle = middle+1; right = right+1;
    end
end

function[b]=row_sweep_col_b(T_updated_curr,T_old,i,F_x,F_y,g_1,T_infinity)
    N_x=size(T_updated_curr,2);
    b = zeros(N_x-1,1);
    for(j = 1:N_x-1)
        if(j==1)
            b(j,1) = F_y*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j) + T_old(i-1,j)-2*T_old(i,j)+T_old(i+1,j) ) + F_x*( 2*T_old(i,j+1)+(-2-g_1)*T_old(i,j)+2*g_1*T_infinity ) + T_old(i,j);
        elseif(j<N_x-1)
            b(j,1) = F_y*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j) + T_old(i-1,j)-2*T_old(i,j)+T_old(i+1,j) ) + F_x*(T_old(i,j-1)-2*T_old(i,j)+T_old(i,j+1))+T_old(i,j);
        else
            b(j,1) = F_y*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j) + T_old(i-1,j)-2*T_old(i,j)+T_old(i+1,j) ) + F_x*(T_old(i,j-1)-2*T_old(i,j)+T_old(i,j+1)+T_updated_curr(i,j+1))+T_old(i,j);
        end
    end
end

function [x] = TDMA_solver(A,b)
    n = size(A,1);
    for(i = 2:n)
        factor = A(i,i-1)/A(i-1,i-1);
        A(i,i) = A(i,i) - A(i-1,i) * factor;
        b(i) = b(i) - b(i-1)*factor;
        A(i,i-1) = 0;
    end
  
    x = zeros(n,1);
    x(n) = b(n)/A(n,n); 
    for(i = n-1:-1:1)
        x(i) =(b(i) - A(i,i+1)*x(i+1) )/A(i,i);
    end
end
