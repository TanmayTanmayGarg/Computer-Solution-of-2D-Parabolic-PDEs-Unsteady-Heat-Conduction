clear;      
clc;        
close all;

tic;
T_up= 423;
T_bottom = 323;
T_right = 473;
h = 250; T_infinity = 573; K = 5;
a = 5*10^(-6);

n = 81; m = 81;
L = 80e-3; delta_x = L/(m-1); delta_y = L/(n-1);
delta_t = 0.08; 
p_1 = a*delta_t/(delta_x^2);
g_1 = (2*delta_x*h)/K;

n = 81; m = 81; %n = number of points in y direction(no. of row), 
T_current = ones(n,m)*300;
T_current(1,:)= T_up;
T_current(n,:)=T_bottom;
T_current(:,m)=T_right;

tolerance = 1e-6;
error  = 10;
total_iterations = 0;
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
        total_iterations = total_iterations+1;
        T_updated_curr = T_current;
        for(i=2:n-1)
            for(j=1:m-1)
                if(j == 1)
                    T_updated_curr(i,1) = (p_1*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j)+2*T_updated_curr(i,2)+g_1*T_infinity) + T_old(i,1) )/(p_1*g_1+4*p_1+1);
                    T_updated_curr(i,1) = T_updated_curr(i,1) + p_1*(T_old(i-1,1)+T_old(i+1,1)+2*T_old(i,2)) + T_old(i,1)*(-4*p_1-g_1*p_1+1) + T_infinity*g_1*p_1;
                    T_updated_curr(i,1) = T_updated_curr(i,1)/2;
                    
                else
                    T_updated_curr(i,j) =(p_1*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j)+T_updated_curr(i,j-1)+T_updated_curr(i,j+1)) + T_old(i,j) )/(4*p_1+1);
                    T_updated_curr(i,j) =T_updated_curr(i,j) + p_1*(T_old(i-1,j)+T_old(i+1,j)+T_old(i,j+1)+T_old(i,j-1)) + T_old(i,j)*(-4*p_1+1);
                    T_updated_curr(i,j) = T_updated_curr(i,j)/2;
                end 
            end
        end
        residual = norm(T_updated_curr-T_current,'fro');
        %fprintf('time = %.2f s, residual = %.3e\n', time, residual);
        T_current = T_updated_curr;
    end
    error = norm(T_old-T_current,'fro');
    time_history(end+1) = time;       
    error_history(end+1) = error;    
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
fprintf('-------CPU RUN TIME = %.2f s-----\n', CPU_RUN_TIME);
fprintf('-------The plate will reach at steady state after t = %.2f s-----\n', time);
fprintf('-------Total Iterations required to reach steady state = %.2f -------\n', total_iterations);
%%

x_coords = linspace(0, L, m); 
y_coords = linspace(L, 0, n); 

[X, Y] = meshgrid(x_coords, y_coords);

figure; 
contourf(X*1000, Y*1000, T_current, 20, 'LineStyle', 'none'); % 20 contour levels

% Add labels and a color bar for clarity
title('2D Temperature Distribution(ADI),Grid 21x41');
xlabel('X-axis (mm)');
ylabel('Y-axis (mm)');
colorbar; % Shows the temperature scale
axis equal; 
%%

n_snapshots = 6; % includes t=0 and t_steady
t_list = linspace(0, time, n_snapshots+2);
t_list = t_list(2:end-1); %already have data at t = 0, t = t_steady
t_idx = 1;

snapshot_T = cell(1, n_snapshots); 
T_current = ones(n,m)*300;
T_current(1,:)= T_up;
T_current(n,:)= T_bottom;
T_current(:,m)= T_right;

time = 0;
error = 10;
time_break =0;

while(error>tolerance)

    T_old = T_current;
    time = time + delta_t;
    residual  = 10;
    while(residual>tolerance)
        T_updated_curr = T_current;
        for(i=2:n-1)
            for(j=1:m-1)
                if(j == 1)
                    T_updated_curr(i,1) = (p_1*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j)+2*T_updated_curr(i,2)+g_1*T_infinity) + T_old(i,1) )/(p_1*g_1+4*p_1+1);
                    T_updated_curr(i,1) = T_updated_curr(i,1) + p_1*(T_old(i-1,1)+T_old(i+1,1)+2*T_old(i,2)) + T_old(i,1)*(-4*p_1-g_1*p_1+1) + T_infinity*g_1*p_1;
                    T_updated_curr(i,1) = T_updated_curr(i,1)/2;
                    
                else
                    T_updated_curr(i,j) =(p_1*(T_updated_curr(i-1,j)+T_updated_curr(i+1,j)+T_updated_curr(i,j-1)+T_updated_curr(i,j+1)) + T_old(i,j) )/(4*p_1+1);
                    T_updated_curr(i,j) =T_updated_curr(i,j) + p_1*(T_old(i-1,j)+T_old(i+1,j)+T_old(i,j+1)+T_old(i,j-1)) + T_old(i,j)*(-4*p_1+1);
                    T_updated_curr(i,j) = T_updated_curr(i,j)/2;
                end 
            end
        end
        residual = norm(T_updated_curr-T_current);
        fprintf('time = %.2f s, residual = %.3e\n', time, residual);
        T_current = T_updated_curr;
    end
    error = norm(T_old-T_current);
    fprintf('-----------------------------------------------');
    fprintf('time = %.2f s, error = %.3e\n', time, error);

    if abs(time - t_list(t_idx)) < delta_t
        snapshot_T{t_idx} = T_current;
        fprintf('Saved snapshot at t = %.2f s\n', time);
        t_idx = t_idx + 1;
        if (t_idx > n_snapshots)
            time_break=time;
            break; 
        end
    end
end
%%


% Plot temperature along centerlines ---
x_coords = linspace(0, L, m);
y_coords = linspace(0, L, n);
center_x = round(m/2);
center_y = round(n/2);

lineStyles = {'-','--',':','-.'};  % to cycle through styles
nStyles = length(lineStyles);
% Plot 1: x = 40 mm (vertical line)
figure;
hold on;

%(I have use AI tool in using lineStyles for the figure only) %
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
