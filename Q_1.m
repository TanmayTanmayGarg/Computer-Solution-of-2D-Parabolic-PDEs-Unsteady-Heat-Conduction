clear;      
clc;        
close all;

tic;
T_up= 423;
T_bottom = 323;
T_right = 473;
h = 250; T_infinity = 573; K = 5;
a = 5*10^(-6);

N_y = 81; N_x = 81;
L = 80e-3; delta_x = L/(N_x-1); delta_y = L/(N_y-1);
delta_t = 0.049; 
p_1 = a*delta_t/(delta_x^2);
g_1 = (2*delta_x*h)/K;

T_current = ones(N_y,N_x)*300;
T_current(1,:)= T_up;
T_current(N_y,:)=T_bottom;
T_current(:,N_x)=T_right;

total_iterations=0;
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
    total_iterations = total_iterations+1;
    T_old = T_current;
    for(r = 2:N_y-1)
        for(c = 1:N_x-1)
            if(c == 1)
                T_current(r,1) = p_1*(T_old(r-1,1)+T_old(r+1,1)+2*T_old(r,2)) + T_old(r,1)*(-4*p_1-g_1*p_1+1) + T_infinity*g_1*p_1;
            else
                T_current(r,c) = p_1*(T_old(r-1,c)+T_old(r+1,c)+T_old(r,c+1)+T_old(r,c-1)) + T_old(r,c)*(-4*p_1+1);
            end
        end
    end
    error = norm(T_old-T_current,'fro');
    %update the time_history and error_histry array
    time_history(end+1) = time;       
    error_history(end+1) = error;     

    % print and update plot live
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

CPU_RUN_TIME =toc;
steady_state_time = time;
fprintf('-------CPU RUN TIME = %.2f s-----\n', CPU_RUN_TIME);
fprintf('-------The plate will reach at steady state after t = %.2f s-----\n', steady_state_time);
fprintf('-------Total Iterations required to reach steady state = %.2f -------\n', total_iterations);
%%


x_coords = linspace(0, L, N_x); 
y_coords = linspace(L, 0, N_y);

[X, Y] = meshgrid(x_coords, y_coords);

figure;
contourf(X*1000, Y*1000, T_current, 20, 'LineStyle', 'none');

title('2D Temperature Distribution,Grid 81x81');
xlabel('X-axis (mm)');
ylabel('Y-axis (mm)');
colorbar;
axis equal; 
%%

n_snapshots = 6; 
t_list = linspace(0, steady_state_time, n_snapshots+2);
t_list = t_list(2:end-1);
t_idx = 1; 
snapshot_T = cell(1, n_snapshots); 

% --- Reinitialize for time evolution capture ---
T_current = ones(N_y,N_x)*300;
T_current(1,:)= T_up;
T_current(N_y,:)= T_bottom;
T_current(:,N_x)= T_right;

time = 0;
error = 10;

while(error>tolerance)
    
    T_old = T_current;
    time = time + delta_t;

    for r = 2:N_y-1
        for c = 1:N_x-1
            if (c == 1)
                T_current(r,1) = p_1*(T_old(r-1,1)+T_old(r+1,1)+2*T_old(r,2)) +T_old(r,1)*(-4*p_1-g_1*p_1+1) + T_infinity*g_1*p_1;
            else
                T_current(r,c) = p_1*(T_old(r-1,c)+T_old(r+1,c)+T_old(r,c+1)+T_old(r,c-1)) + T_old(r,c)*(-4*p_1+1);
            end
        end
    end
    error = norm(T_old-T_current,'fro');

    if abs(time - t_list(t_idx)) < delta_t
        snapshot_T{t_idx} = T_current;
        fprintf('Saved snapshot at t = %.2f s\n', time);
        t_idx = t_idx + 1;
        if (t_idx > n_snapshots)
            break; % all snapshots captured
        end
    end
end

%%
%(I have use AI tool in using lineStyles for the figure only in this below code) %
% Plot temperature along centerlines ---
x_coords = linspace(0, L, N_x);
y_coords = linspace(L, 0, N_y);
center_x = round(N_x/2);
center_y = round(N_y/2);

lineStyles = {'-','--',':','-.'};  % to cycle through styles
nStyles = length(lineStyles);

% Plot 1: x = 40 mm (vertical line)
figure;
hold on;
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
