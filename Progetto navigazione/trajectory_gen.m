%% Create Waypoints
Waypoint_generation;

%% options
AutoOrientation = 0;        % 0 to specify orientation in waypoints, 1 for autoOrientation
use_filtered_acc = 1;       % using true (0) or filtered acceleration (1)

%% trajectory generation

% Generate trajectory in geodetic system using waypoints
if AutoOrientation == 1
    trajectory = geoTrajectory(waypoints_geod(:,2:4), ...
    'TimeOfArrival',waypoints_geod(:,1), 'AutoPitch', true, 'AutoBank', true,'SampleRate',1/ST);
else
    trajectory = geoTrajectory(waypoints_geod(:,2:4), ...
    TimeOfArrival = waypoints_geod(:,1), ...
    Orientation = quaternion(waypoints_geod(:,5:7),"eulerd","ZYX","frame"), ...
    SampleRate = 1/ST);
end

% waypointInfo returns a table of specified constraints.
tInfo = waypointInfo(trajectory);
t_end = tInfo.TimeOfArrival(end);


%% trajectory samples extraction
trajectory.reset();
time = 0:ST:(tInfo.TimeOfArrival(end)-ST);                                      % time vector
time=time'; 
quat = zeros(tInfo.TimeOfArrival(end)*trajectory.SampleRate,1,"quaternion");    % orintation quaternion
vel_n = zeros(tInfo.TimeOfArrival(end)*trajectory.SampleRate,3);                % velocity in navigation frame [m/s, m/s, m/s]
acc_n = zeros(tInfo.TimeOfArrival(end)*trajectory.SampleRate,3);                % acceleration in navigation frame [m/s^2, m/s^2, m/s^2]
pos_geod = zeros(tInfo.TimeOfArrival(end)*trajectory.SampleRate,3);             % position in geodetic system -> lat lon alt [deg, deg, m]
omega_n = zeros(tInfo.TimeOfArrival(end)*trajectory.SampleRate,3);              % angular rate -> x_axiz y_axis z_axis [rad/s, rad/s, rad/s]

count = 1;
while ~isDone(trajectory)
   [pos_geod(count,:),quat(count),vel_n(count,:),acc_n(count,:),omega_n(count,:)] = trajectory();
   count = count + 1;
end


%% plot result

% position wrt time
figure;
subplot(3,1,1);
hold on;
grid on;
plot(time, pos_geod(:,1), "r" );
plot(tInfo.TimeOfArrival(:,1), tInfo.Waypoints(:,1),'k*');
title("Latitude (and waypoints)")
xlabel("Time [s]")
ylabel("[°]")
subplot(3,1,2)
hold on;
grid on;
plot(time, pos_geod(:,2), "g" );
plot(tInfo.TimeOfArrival(:,1), tInfo.Waypoints(:,2),'k*');
title("Longitude (and waypoints)")
xlabel("Time [s]")
ylabel("[°]")
subplot(3,1,3)
hold on;
grid on;
plot(time, pos_geod(:,3), "b" );
plot(tInfo.TimeOfArrival(:,1), tInfo.Waypoints(:,3),'k*');
title("Altitude (and waypoints)")
xlabel("Time [s]")
ylabel("[m]")
hold off


% velocity
figure;
plot(time, vel_n(:,1), "r" );
hold on; grid on;
plot(time, vel_n(:,2), "g" );
plot(time, vel_n(:,3), "b" );
title("Velocity")
xlabel("Time")
ylabel("[m/s]")
legend("Vel_n","Vel_e","Vel_d")
hold off

% acceleration
figure;
plot(time, acc_n(:,1), "r" );
hold on; grid on;
plot(time, acc_n(:,2), "g" );
plot(time, acc_n(:,3), "b" );
title("Acceleration in Navigation Frame")
xlabel("Time")
ylabel("[m/s^2]")
legend("acc_n","acc_e","acc_d")
hold off

% angular velocity
figure;
plot(time, omega_n(:,1), "r" );
hold on; grid on;
plot(time, omega_n(:,2), "g" );
plot(time, omega_n(:,3), "b" );
title("Angular Velocity in Navigation Frame")
xlabel("Time")
ylabel("[rad/s]")
legend("\omega_n","\omega_e","\omega_d")
hold off

% Orientation (quaternion)
figure;
quat_c = compact(quat); % conversion from quaternion type to vector form
plot(time, quat_c(:,1), "r" );
hold on; grid on;
plot(time, quat_c(:,2), "g" );
plot(time, quat_c(:,3), "b" );
plot(time, quat_c(:,4), "m" );
title("Attitude (Quaternion)")
xlabel("Time")
legend("q_0","q_x","q_y","q_z")
hold off


%% create ideal inertial measurements

omega_b = omega_n;
acc = omega_n;

for idx=1:length(time)
    q_in = quat(idx,:);    
    rm = rotmat(q_in,'frame');                              % rotation matrix from navigation to body
    omega_b(idx,:) = (rm*omega_n(idx,:)')';                 % rotate omega to body frame
    eul_out = quat2eul(q_in,'ZYX'); 
    eul_out = eul_out([3 2 1]);                             % adjust order of angles returned by rotm2eul
    rpy(idx,:) = eul_out;                                   % euler angles (only to plot arrows)
    acc(idx,:) = navi2body(quat_c(idx,:),acc_n(idx,:));      
end

% plot angular velocity in body frame
figure;
plot(time, omega_b(:,1), "r" );
hold on; grid on;
plot(time, omega_b(:,2), "g" );
plot(time, omega_b(:,3), "b" );
title("Angular Velocity in Body frame")
xlabel("Time [s]")
ylabel("[rad/s]")
legend("\omega_x","\omega_y","\omega_z")
hold off

% plot acceleration in body frame
figure;
plot(time, acc(:,1), "r" );
hold on; grid on;
plot(time, acc(:,2), "g" );
plot(time, acc(:,3), "b" );
title("Acceleration in Body frame")
xlabel("Time")
ylabel("[m/s^2]")
legend("acc_x","acc_y","acc_z")
hold off


%% verify that acceleration and velocity are consistent with position

pos0_ECEF = rot_geod2ecef(pos_geod(1,:));                         % conversion from GEOD to ECEF of the initial position

pos0_NED = Rot_ecef2ned(pos0_ECEF,ECEF0,NED0_lat,NED0_lon);       % conversion from ECEF to NED of the initial position

% integrate navigation velocity 
pos_n_vi = cumsum(vel_n).*ST+pos0_NED;
pos_n_ai = cumsum(cumsum(acc_n).*ST+vel_n(1,:)).*ST+pos0_NED;

pos_n_vi_t = cumtrapz(vel_n).*ST+pos0_NED;
pos_n_ai_t = cumtrapz(cumtrapz(acc_n).*ST+vel_n(1,:)).*ST+pos0_NED;

pos_geod_vi = zeros(length(pos_n_vi),3); 
pos_geod_ai = zeros(length(pos_n_vi),3);
pos_geod_vi_t = zeros(length(pos_n_vi),3);
pos_geod_ai_t = zeros(length(pos_n_vi),3);

for i = 1 : length(pos_n_ai_t) 

    % Conversion from NED to ECEF
    pos_ecef_vi = Rot_ned2ecef(pos_n_vi(i,:), ECEF0, NED0_lat, NED0_lon);
    pos_ecef_ai = Rot_ned2ecef(pos_n_ai(i,:), ECEF0, NED0_lat, NED0_lon);
    pos_ecef_vi_t = Rot_ned2ecef(pos_n_vi_t(i,:), ECEF0, NED0_lat, NED0_lon);
    pos_ecef_ai_t = Rot_ned2ecef(pos_n_ai_t(i,:), ECEF0, NED0_lat, NED0_lon);
     
    % Conversion from ECEF to GEOD
    pos_geod_vi(i,:) = Rot_ecef2geod(pos_ecef_vi);
    pos_geod_ai(i,:) = Rot_ecef2geod(pos_ecef_ai);
    pos_geod_vi_t(i,:) = Rot_ecef2geod(pos_ecef_vi_t);
    pos_geod_ai_t(i,:) = Rot_ecef2geod(pos_ecef_ai_t);

end


% Position wrt time
figure;
% Latitude wrt Time
subplot(3,1,1); hold on; grid on;
plot(time, pos_geod(:,1), 'r', 'DisplayName', 'pos\_geod')
plot(time, pos_geod_vi(:,1), 'b', 'DisplayName', 'pos\_geod\_vi')
plot(time, pos_geod_ai(:,1), 'g', 'DisplayName', 'pos\_geod\_ai')
plot(time, pos_geod_vi_t(:,1), 'k:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_vi\_t')
plot(time, pos_geod_ai_t(:,1), 'm:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_ai\_t')
title("Latitude")
xlabel("Time [s]")
ylabel("[°]")
legend('show')
hold off;

% Longitude wrt Time
subplot(3,1,2); hold on; grid on;
plot(time, pos_geod(:,2), 'r', 'DisplayName', 'pos\_geod')
plot(time, pos_geod_vi(:,2), 'b', 'DisplayName', 'pos\_geod\_vi')
plot(time, pos_geod_ai(:,2), 'g', 'DisplayName', 'pos\_geod\_ai')
plot(time, pos_geod_vi_t(:,2), 'k:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_vi\_t')
plot(time, pos_geod_ai_t(:,2), 'm:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_ai\_t')
title("Longitude")
xlabel("Time [s]")
ylabel("[°]")
legend('show')
hold off;

% Altitude wrt Time
subplot(3,1,3); hold on; grid on;
plot(time, pos_geod(:,3), 'r', 'DisplayName', 'pos\_geod')
plot(time, pos_geod_vi(:,3), 'b', 'DisplayName', 'pos\_geod\_vi')
plot(time, pos_geod_ai(:,3), 'g', 'DisplayName', 'pos\_geod\_ai')
plot(time, pos_geod_vi_t(:,3), 'k:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_vi\_t')
plot(time, pos_geod_ai_t(:,3), 'm:', 'LineWidth', 1.5, 'DisplayName', 'pos\_geod\_ai\_t')
title("Altitude")
xlabel("Time [s]")
ylabel("[m]")
legend('show')
hold off;


% Position error wrt time
figure;

% Errori di Latitude
subplot(3,1,1); hold on; grid on;
plot(time, pos_geod_vi(:,1) - pos_geod(:,1), 'b', 'DisplayName', 'Latitude Error - vi')
plot(time, pos_geod_ai(:,1) - pos_geod(:,1), 'g', 'DisplayName', 'Latitude Error - ai')
plot(time, pos_geod_vi_t(:,1) - pos_geod(:,1), 'k', 'DisplayName', 'Latitude Error - vi_t')
plot(time, pos_geod_ai_t(:,1) - pos_geod(:,1), 'm', 'DisplayName', 'Latitude Error - ai_t')
title("Latitude Error")
xlabel("Time [s]")
ylabel("Latitude Error [°]")
legend('show')

% Errori di Longitude
subplot(3,1,2); hold on; grid on;
plot(time, pos_geod_vi(:,2) - pos_geod(:,2), 'b', 'DisplayName', 'Longitude Error - vi')
plot(time, pos_geod_ai(:,2) - pos_geod(:,2), 'g', 'DisplayName', 'Longitude Error - ai')
plot(time, pos_geod_vi_t(:,2) - pos_geod(:,2), 'k', 'DisplayName', 'Longitude Error - vi_t')
plot(time, pos_geod_ai_t(:,2) - pos_geod(:,2), 'm', 'DisplayName', 'Longitude Error - ai_t')
title("Longitude Error")
xlabel("Time [s]")
ylabel("Longitude Error [°]")
legend('show')

% Errori di Altitude
subplot(3,1,3); hold on; grid on;
plot(time, pos_geod_vi(:,3) - pos_geod(:,3), 'b', 'DisplayName', 'Altitude Error - vi')
plot(time, pos_geod_ai(:,3) - pos_geod(:,3), 'g', 'DisplayName', 'Altitude Error - ai')
plot(time, pos_geod_vi_t(:,3) - pos_geod(:,3), 'k', 'DisplayName', 'Altitude Error - vi_t')
plot(time, pos_geod_ai_t(:,3) - pos_geod(:,3), 'm', 'DisplayName', 'Altitude Error - ai_t')
title("Altitude Error")
xlabel("Time [s]")
ylabel("Altitude Error [m]")
legend('show')

%% verify that angular velocity is consistent with quaternion orientation             
                
% Calculate attitude variation in quaternion form
quat_i = quat_c;
for idx=2:length(time)
    d_angle = omega_b(idx,:) .* ST;
    d_quaternion = eul2quat([d_angle(3), d_angle(2), d_angle(1)]);
    quat_i(idx,:) = q_multi(quat_i(idx - 1,:), d_quaternion);
end


quat_crt = quat_c;
quat_i_conv = quat_i;
for idxx=1:length(time)
    k = quat_c(idxx,:);
    quat_crt(idxx,:) = conv_quat(quat_c(idxx,:));
    quat_i_conv(idxx,:) = conv_quat(quat_i(idxx,:));
end

figure;
hold on;
plot(time, quat_crt(:,1), 'b', 'DisplayName', 'qw real')
plot(time, quat_crt(:,2), 'g', 'DisplayName', 'qx real')
plot(time, quat_crt(:,3), 'k', 'DisplayName', 'qy real')
plot(time, quat_crt(:,4), 'm', 'DisplayName', 'qz real')
hold on;
plot(time, quat_i_conv(:,1), 'r', 'DisplayName', 'qw int')
plot(time, quat_i_conv(:,2), 'c', 'DisplayName', 'qx int')
plot(time, quat_i_conv(:,3), 'y', 'DisplayName', 'qy int')
plot(time, quat_i_conv(:,4), 'DisplayName', 'qz_int')
title("quaternions over Time")
xlabel("Time [s]")
legend('show')
hold off; grid on;

figure; 
quat_err = quat_crt - quat_i_conv;
hold on;
plot(time, quat_err(:,1), 'b', 'DisplayName', 'qw error')
plot(time, quat_err(:,2), 'g', 'DisplayName', 'qx error')
plot(time, quat_err(:,3), 'k', 'DisplayName', 'qy error')
plot(time, quat_err(:,4), 'm', 'DisplayName', 'qz error')
title("quaternion ERROR")
legend('show')
xlabel("Time [s]")
hold off; grid on;

%% smooth accelerations and recompute everything

%define a second order low pass filter 
if traj_sel==1
    lp_tc = 0.5;
elseif traj_sel==2
    lp_tc = 0.5;
else
    lp_tc = 2;
end

lpfilt = tf(1,conv([1/lp_tc 1],[1/lp_tc 1]));
lpfilt_td = c2d(lpfilt,ST);

%filter acceleration in navigation frame
acc_n_filt = filter(lpfilt_td.Numerator{1}, lpfilt_td.Denominator{1},acc_n);

%acceleration
figure;
plot(time, acc_n(:,1), "r" );
hold on; grid on;
plot(time, acc_n(:,2), "g" );
plot(time, acc_n(:,3), "b" );
plot(time, acc_n_filt(:,1), "r:" , 'linewidth',2);
plot(time, acc_n_filt(:,2), "g:" , 'linewidth',2);
plot(time, acc_n_filt(:,3), "b:" , 'linewidth',2);
title("Acceleration in Navigation Frame")
xlabel("Time")
ylabel("[m/s^2]")
legend("a_n","a_e","a_d","a_n filt","a_e filt","a_d filt")
hold off

%recompute velocity and position (starting from 0 velocity)
vel_n_filt = cumtrapz(acc_n_filt).*ST+vel_n(1,:);
pos_n_filt = cumtrapz(vel_n_filt).*ST+pos0_NED;

pos_geod_filt = zeros(length(pos_n_filt),3);
for i = 1 : length(pos_n_ai_t)
    
    pos_ecef_filt = Rot_ned2ecef(pos_n_filt(i,:), pos0_ECEF, NED0_lat, NED0_lon);
    
    pos_geod_filt(i,:) = Rot_ecef2geod(pos_ecef_filt);

end

%plot new trajectory 
figure;
% Latitude Component
subplot(3,1,1); hold on; grid on;
plot(time, pos_geod(:,1), 'r', 'DisplayName', 'Latitude')
plot(time, pos_geod_filt(:,1), 'b:', 'LineWidth', 1, 'DisplayName', 'Latitude filtrata')
title("Latitude Over Time (filtered and not)")
xlabel("Time [s]")
ylabel("Latitude [°]")
legend('show')
% Longitude Component
subplot(3,1,2); hold on; grid on;
plot(time, pos_geod(:,2), 'r', 'DisplayName', 'Longitude')
plot(time, pos_geod_filt(:,2), 'b:', 'LineWidth', 1, 'DisplayName', 'Longitude filtrata')
title("Longitude Over Time (filtered and not)")
xlabel("Time (seconds)")
ylabel("Longitude [°]")
legend('show')
% Altitude Component
subplot(3,1,3); hold on; grid on;
plot(time, pos_geod(:,3), 'r', 'DisplayName', 'Altitude')
plot(time, pos_geod_filt(:,3), 'b:', 'LineWidth', 1, 'DisplayName', 'Altitude filtrata')
title("Altitude Over Time (filtered and not)")
xlabel("Time [s]")
ylabel("Altitude [m]")
legend('show')

grid on;

figure;
plot(time,vel_n(:,1),'r', ...
     time,vel_n(:,2),'r', ...
     time,vel_n(:,3),'r');
hold on;
plot(time,vel_n_filt(:,1),'b', ...
     time,vel_n_filt(:,2),'b', ...
     time,vel_n_filt(:,3),'b', 'linewidth',2);
hold off
title("Velocity Over Time")
legend("v_n","v_e","v_d","v_n filt","v_e filt","v_d filt")
xlabel("Time (seconds)")
grid on

%recompute acc in body frame
acc_filt_b = acc;
for idx=1:length(time)
    q_in = quat_c(idx,:);
    acc_filt_b(idx,:) = navi2body(q_in,acc_n_filt(idx,:)); 
end

% Compare filtered acceleration in Body frame 
figure;
plot(time,acc(:,1),'r', ...
     time,acc(:,2),'r', ...
     time,acc(:,3),'r');
hold on;
plot(time,acc_filt_b(:,1),'b', ...
     time,acc_filt_b(:,2),'b', ...
     time,acc_filt_b(:,3),'b', 'linewidth',2);
hold off
title("Acceleration Over Time in Body Frame (filtered and not)")
legend("a_n","a_e","a_d","a_n filt","a_e filt","a_d filt")
xlabel("Time [s]")
ylabel("[m/s]")
grid on

%% replace raw acc with filtered acc (and pos and vel)



if use_filtered_acc
    acc = acc_filt_b;  
    acc_n = acc_n_filt; 

    vel_n = vel_n_filt;

    pos_geod = pos_geod_filt;  
    pos_ned = pos_n_filt; 
end

% position with quiver

% Calculation of max and min values of coordinates in order to scale the axis
max_lat = max(pos_ned(:,1));
min_lat = min(pos_ned(:,1));
max_lon = max(pos_ned(:,2));
min_lon = min(pos_ned(:,2));
max_alt = max(pos_ned(:,3));
min_alt = min(pos_ned(:,3));

 % Axis scale
lat_range = max_lat - min_lat;
lon_range = max_lon - min_lon;
alt_range = max_alt - min_alt;

quiver_scale_factor = min([lat_range, lon_range, alt_range])/max([lat_range, lon_range, alt_range])*10;
scale_lat = 1; 
scale_lon = 1; 
scale_alt = 1;

figure;
hold on;
grid on;

plot3(pos_ned(:,1), pos_ned(:,2), pos_ned(:,3), 'b');

plot3(tInfo.Waypoints(:,1), tInfo.Waypoints(:,2), tInfo.Waypoints(:,3), 'k*', 'MarkerSize', 10);

% Arrow components
x_axis_ned_x = cos(rpy(:,2)) .* cos(rpy(:,3));
x_axis_ned_y = cos(rpy(:,2)) .* sin(rpy(:,3));
x_axis_ned_z = -sin(rpy(:,2));
x_axis_ned = [x_axis_ned_x, x_axis_ned_y, x_axis_ned_z];

undersample = 1000;
quiver3(pos_ned(1:undersample:end,1), pos_ned(1:undersample:end,2), pos_ned(1:undersample:end,3), ...
    x_axis_ned(1:undersample:end,1), ...
    x_axis_ned(1:undersample:end,2), ...
    x_axis_ned(1:undersample:end,3));

xlabel('North [m]');
ylabel('East [m]');
zlabel('Down [m]');
title('Trajectory with Navigation Vectors in NED Coordinates');
view(3);
legend('Trajectory','Navigation Vectors');
hold off;

% position with axis

figure;
hold on;
grid on;

plot3(pos_ned(:,1), pos_ned(:,2), pos_ned(:,3), 'b');

phi = rpy(:,1); 
theta = rpy(:,2); 
psi = rpy(:,3);

y_axis_ned_x = -cos(phi) .* sin(psi) + cos(psi) .* sin(phi) .* sin(theta);
y_axis_ned_y = cos(phi) .* cos(psi) + sin(psi) .* sin(phi) .* sin(theta);
y_axis_ned_z = sin(phi) .* cos(theta);
y_axis_ned = [y_axis_ned_x, y_axis_ned_y, y_axis_ned_z];

z_axis_ned_x = sin(phi) .* sin(psi) + cos(psi) .* cos(phi) .* sin(theta);
z_axis_ned_y = -sin(phi) .* cos(psi) + sin(psi) .* cos(phi) .* sin(theta);
z_axis_ned_z = cos(phi) .* cos(theta);
z_axis_ned = [z_axis_ned_x, z_axis_ned_y, z_axis_ned_z];

quiver3(pos_ned(1:undersample:end,1), pos_ned(1:undersample:end,2), pos_ned(1:undersample:end,3), ...
    x_axis_ned(1:undersample:end,1), ...
    x_axis_ned(1:undersample:end,2), ...
    x_axis_ned(1:undersample:end,3), ...
    1/3);

quiver3(pos_ned(1:undersample:end,1), pos_ned(1:undersample:end,2), pos_ned(1:undersample:end,3), ...
    y_axis_ned(1:undersample:end,1), ...
    y_axis_ned(1:undersample:end,2), ...
    y_axis_ned(1:undersample:end,3), ...
    1/3);

quiver3(pos_ned(1:undersample:end,1), pos_ned(1:undersample:end,2), pos_ned(1:undersample:end,3), ...
    z_axis_ned(1:undersample:end,1), ...
    z_axis_ned(1:undersample:end,2), ...
    z_axis_ned(1:undersample:end,3), ...
    1/10);

title('Trajectory with Navigation Axes in NED Coordinates');
xlabel('Longitude [°]');
ylabel('Latitude [°]');
zlabel('Altitude [m]');
view(3);
legend({'Trajectory', 'X Axis', 'Y Axis', 'Z Axis'});
hold off;
